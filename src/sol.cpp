// C++ port of src/ls_closure_optimized.py: same ECMP unit-flow tables, same
// iterated local search (hot arcs -> hot demands -> direct + single waypoint,
// then two-waypoint, then the closure path; budget check; random kicks).
//
// Differences that do not change the algorithm:
// - unit flows come from a per-source DAG propagation instead of sparse matrix
//   powers, and failure groups rerun dijkstra instead of repairing distances.
//   Both give the same tables up to float rounding.
// - ties (equal loads, equal costs) are broken by index, and the random
//   stream is mt19937_64, so runs differ from Python's after the first tie.
//
// Build: c++ -O3 -march=native -std=c++17 -pthread src/sol.cpp -o sol
// Run:   ./sol [-t seconds] [-s seed] [-j threads] [-d datadir] [-o outdir] setA/setA-01 ...

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <numeric>
#include <queue>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

using namespace std;

static const double INF = numeric_limits<double>::infinity();
static const double EPS = 1e-9;
static const int HOT = 30, PER_ARC = 50, TOP = 64, PAIR_FIRST = 4, KICK = 5;
static const int MAX_PATH_LENGTH = 4;
static const double ALL_ROWS = 0.75;
static int THREADS = max(1u, thread::hardware_concurrency());

using Clock = chrono::steady_clock;
static double since(Clock::time_point t) {
  return chrono::duration<double>(Clock::now() - t).count();
}

// ---------------------------------------------------------------- json

struct J {
  char type = 'n';  // n null, d number, s string, a array, o object, b bool
  double num = 0;
  string str;
  vector<J> arr;
  vector<pair<string, J>> obj;
  const J& operator[](const string& k) const {
    for (auto& kv : obj)
      if (kv.first == k) return kv.second;
    throw runtime_error("json: missing key " + k);
  }
  const J& operator[](size_t i) const { return arr.at(i); }
  size_t size() const { return arr.size(); }
  int i() const { return (int)num; }
};

struct Parser {
  const char* p;
  const char* end;
  void ws() {
    while (p < end && isspace((unsigned char)*p)) ++p;
  }
  [[noreturn]] void fail() { throw runtime_error("json: parse error"); }
  string str() {
    if (*p++ != '"') fail();
    string s;
    while (p < end && *p != '"') {
      if (*p == '\\') {
        ++p;
        if (*p == 'u') {  // ids and names here are ascii
          p += 5;
          s += '?';
          continue;
        }
        char c = *p++;
        s += c == 'n' ? '\n' : c == 't' ? '\t' : c;
        continue;
      }
      s += *p++;
    }
    if (p >= end) fail();
    ++p;
    return s;
  }
  J value() {
    ws();
    if (p >= end) fail();
    J j;
    if (*p == '{') {
      ++p;
      j.type = 'o';
      ws();
      if (*p == '}') return ++p, j;
      for (;;) {
        ws();
        string k = str();
        ws();
        if (*p++ != ':') fail();
        j.obj.emplace_back(std::move(k), value());
        ws();
        if (*p == ',') { ++p; continue; }
        if (*p++ == '}') return j;
        fail();
      }
    }
    if (*p == '[') {
      ++p;
      j.type = 'a';
      ws();
      if (*p == ']') return ++p, j;
      for (;;) {
        j.arr.push_back(value());
        ws();
        if (*p == ',') { ++p; continue; }
        if (*p++ == ']') return j;
        fail();
      }
    }
    if (*p == '"') {
      j.type = 's';
      j.str = str();
      return j;
    }
    if (!strncmp(p, "true", 4)) { p += 4; j.type = 'b'; j.num = 1; return j; }
    if (!strncmp(p, "false", 5)) { p += 5; j.type = 'b'; return j; }
    if (!strncmp(p, "null", 4)) { p += 4; return j; }
    char* e;
    j.num = strtod(p, &e);
    if (e == p) fail();
    p = e;
    j.type = 'd';
    return j;
  }
};

static J read_json(const string& path) {
  ifstream f(path, ios::binary);
  if (!f) throw runtime_error("cannot open " + path);
  stringstream ss;
  ss << f.rdbuf();
  string s = ss.str();
  Parser ps{s.c_str(), s.c_str() + s.size()};
  return ps.value();
}

// ---------------------------------------------------------------- instance

struct Instance {
  int n = 0, A = 0, D = 0, T = 0;
  vector<int> fr, to, id;
  vector<double> met, cap;
  vector<int> src, dst;
  vector<double> vol;  // vol[d * T + t]
  int max_segments = 0;
  vector<long long> budget;     // per slot, LLONG_MAX when none
  vector<vector<int>> down;     // link indices down per slot
};

static Instance load(const string& base) {
  Instance I;
  J net = read_json(base + "-net.json");
  J tm = read_json(base + "-tm.json");
  J sc = read_json(base + "-scenario.json");
  I.n = (int)net["nodes"].size();
  vector<char> seen(I.n, 0);
  for (auto& node : net["nodes"].arr) {
    int x = node["id"].i();
    if (x < 0 || x >= I.n || seen[x]) throw runtime_error("node ids must be 0..n-1");
    seen[x] = 1;
  }
  vector<pair<int, int>> index;  // link id -> arc
  for (auto& l : net["links"].arr) {
    I.fr.push_back(l["from"].i());
    I.to.push_back(l["to"].i());
    I.met.push_back(l["metric"].num);
    I.cap.push_back(l["capacity"].num);
    I.id.push_back(l["id"].i());
    index.push_back({l["id"].i(), (int)I.id.size() - 1});
  }
  sort(index.begin(), index.end());
  I.A = (int)I.fr.size();
  auto& dem = tm["demands"].arr;
  I.D = (int)dem.size();
  I.T = (int)dem[0]["v"].size();
  I.vol.resize((size_t)I.D * I.T);
  for (int d = 0; d < I.D; d++) {
    I.src.push_back(dem[d]["s"].i());
    I.dst.push_back(dem[d]["t"].i());
    for (int t = 0; t < I.T; t++) I.vol[(size_t)d * I.T + t] = dem[d]["v"][t].num;
  }
  I.max_segments = sc["max_segments"].i();
  I.budget.assign(I.T, LLONG_MAX);
  for (auto& b : sc["budget"].arr) I.budget[b["t"].i()] = (long long)b["value"].num;
  I.down.assign(I.T, {});
  for (auto& step : sc["interventions"].arr) {
    int t = step["t"].i();
    for (auto& l : step["links"].arr) {
      auto it = lower_bound(index.begin(), index.end(), make_pair(l.i(), INT_MIN));
      if (it == index.end() || it->first != l.i()) throw runtime_error("unknown link id");
      I.down[t].push_back(it->second);
    }
  }
  for (auto& v : I.down) {
    sort(v.begin(), v.end());
    v.erase(unique(v.begin(), v.end()), v.end());
  }
  return I;
}

template <class F>
static void parallel(int jobs, F f) {
  atomic<int> next{0};
  vector<thread> th;
  int k = min(THREADS, max(jobs, 1));
  for (int w = 0; w < k; w++)
    th.emplace_back([&, w] {
      for (int j; (j = next++) < jobs;) f(j, w);
    });
  for (auto& x : th) x.join();
}

// ---------------------------------------------------------------- unit flows

struct Graph {
  int n, A;
  const Instance* I;
  vector<int> out_ptr, out_arc, in_ptr, in_arc;
  explicit Graph(const Instance& inst) : n(inst.n), A(inst.A), I(&inst) {
    out_ptr.assign(n + 1, 0);
    in_ptr.assign(n + 1, 0);
    for (int e = 0; e < A; e++) out_ptr[I->fr[e] + 1]++, in_ptr[I->to[e] + 1]++;
    for (int x = 0; x < n; x++) out_ptr[x + 1] += out_ptr[x], in_ptr[x + 1] += in_ptr[x];
    out_arc.resize(A);
    in_arc.resize(A);
    vector<int> a(out_ptr.begin(), out_ptr.end() - 1), b(in_ptr.begin(), in_ptr.end() - 1);
    for (int e = 0; e < A; e++) out_arc[a[I->fr[e]]++] = e, in_arc[b[I->to[e]]++] = e;
  }
};

// per-thread scratch for one destination's shortest-path DAG
struct Work {
  vector<double> dist, at;
  vector<char> on;
  vector<int> deg, pos, indeg, stamp, stk, nodes, queue;
  vector<pair<int, double>> ent;
  int tick = 0;
  void init(int n, int A) {
    dist.assign(n, INF);
    at.assign(n, 0);
    on.assign(A, 0);
    deg.assign(n, 0);
    pos.assign(n, 0);
    indeg.assign(n, 0);
    stamp.assign(n, 0);
  }
};

// distances to v over alive arcs, and on[e] = alive arc on a shortest path to v
static void shortest_dag(const Graph& G, int v, const char* alive, Work& w) {
  const Instance& I = *G.I;
  int n = G.n;
  fill(w.dist.begin(), w.dist.end(), INF);
  w.dist[v] = 0;
  priority_queue<pair<double, int>, vector<pair<double, int>>, greater<>> pq;
  pq.push({0.0, v});
  while (!pq.empty()) {
    auto [d, x] = pq.top();
    pq.pop();
    if (d > w.dist[x]) continue;
    for (int i = G.in_ptr[x]; i < G.in_ptr[x + 1]; i++) {
      int e = G.in_arc[i];
      if (!alive[e]) continue;
      double nd = d + I.met[e];
      int y = I.fr[e];
      if (nd < w.dist[y]) w.dist[y] = nd, pq.push({nd, y});
    }
  }
  fill(w.deg.begin(), w.deg.end(), 0);
  fill(w.indeg.begin(), w.indeg.end(), 0);
  for (int e = 0; e < G.A; e++) {
    double a = w.dist[I.fr[e]], b = w.dist[I.to[e]];
    // same tolerance as _on: far below the smallest metric
    bool on = alive[e] && isfinite(a) && isfinite(b) &&
              fabs(a - I.met[e] - b) <= 1e-12 * max(1.0, a);
    w.on[e] = on;
    if (on) w.deg[I.fr[e]]++, w.indeg[I.to[e]]++;
  }
  // topological order of the DAG (Kahn), so ties in dist cannot break it
  w.queue.clear();
  for (int x = 0; x < n; x++)
    if (isfinite(w.dist[x]) && w.indeg[x] == 0) w.queue.push_back(x);
  for (size_t h = 0; h < w.queue.size(); h++) {
    int x = w.queue[h];
    w.pos[x] = (int)h;
    for (int i = G.out_ptr[x]; i < G.out_ptr[x + 1]; i++) {
      int e = G.out_arc[i];
      if (w.on[e] && --w.indeg[I.to[e]] == 0) w.queue.push_back(I.to[e]);
    }
  }
}

// ECMP unit flow from u to the DAG's destination, as (arc, flow / capacity) by arc
static void ecmp(const Graph& G, int u, Work& w) {
  const Instance& I = *G.I;
  w.ent.clear();
  ++w.tick;
  w.stk.assign(1, u);
  w.stamp[u] = w.tick;
  w.nodes.clear();
  while (!w.stk.empty()) {
    int x = w.stk.back();
    w.stk.pop_back();
    w.nodes.push_back(x);
    w.at[x] = 0;
    for (int i = G.out_ptr[x]; i < G.out_ptr[x + 1]; i++) {
      int e = G.out_arc[i];
      int y = I.to[e];
      if (w.on[e] && w.stamp[y] != w.tick) w.stamp[y] = w.tick, w.stk.push_back(y);
    }
  }
  sort(w.nodes.begin(), w.nodes.end(), [&](int a, int b) { return w.pos[a] < w.pos[b]; });
  w.at[u] = 1.0;
  for (int x : w.nodes) {
    if (!w.deg[x]) continue;
    // ECMP splits evenly over the next hops toward the destination
    double share = w.at[x] / w.deg[x];
    for (int i = G.out_ptr[x]; i < G.out_ptr[x + 1]; i++) {
      int e = G.out_arc[i];
      if (!w.on[e]) continue;
      w.ent.push_back({e, share / I.cap[e]});
      w.at[I.to[e]] += share;
    }
  }
  sort(w.ent.begin(), w.ent.end());
}

struct DestBuf {
  vector<int> us;
  vector<uint32_t> len;
  vector<int32_t> c;
  vector<double> v;
  void add(const vector<pair<int, double>>& ent, int u) {
    us.push_back(u);
    len.push_back((uint32_t)ent.size());
    for (auto& [e, x] : ent) c.push_back(e), v.push_back(x);
  }
};

// Unit flow tables of each failure group. Entries of pair u -> v in group g
// are cols/vals[lo[i] : lo[i] + ln[i]], i = idx(g, u, v). Groups share the base
// table except for destinations that have a pair whose flow crossed a downed arc.
struct Flows {
  int n = 0;
  size_t nn = 0;
  vector<int32_t> cols;
  vector<double> vals;
  vector<uint32_t> lo;
  vector<uint16_t> ln;
  vector<int32_t> blk;  // blk[g * n + v]: override block, or -1 for the base row
  size_t idx(int g, int u, int v) const {
    int b = blk[(size_t)g * n + v];
    return b < 0 ? (size_t)v * n + u : nn + (size_t)b * n + u;
  }
  bool reach(int g, int u, int v) const { return u == v || ln[idx(g, u, v)] > 0; }
  double cost(size_t i, const double* price) const {
    double s = 0;
    const uint32_t l = lo[i];
    for (uint32_t k = l, e = l + ln[i]; k < e; k++) s += vals[k] * price[cols[k]];
    return s;
  }
  // adds unit flow x scale of pair i into acc, recording first touches
  void add(size_t i, double scale, double* acc, vector<int>& touched) const {
    for (uint32_t k = lo[i], e = lo[i] + ln[i]; k < e; k++) {
      int c = cols[k];
      if (acc[c] == 0) touched.push_back(c);
      acc[c] += vals[k] * scale;
    }
  }
};

static Flows build_flows(const Instance& I, const vector<vector<int>>& groups, bool all_rows) {
  int n = I.n, A = I.A, G = (int)groups.size();
  Graph gr(I);
  vector<int> srcs(I.src), snks(I.dst);
  sort(srcs.begin(), srcs.end());
  srcs.erase(unique(srcs.begin(), srcs.end()), srcs.end());
  sort(snks.begin(), snks.end());
  snks.erase(unique(snks.begin(), snks.end()), snks.end());
  double share = ((double)srcs.size() * n + (double)n * snks.size() -
                  (double)srcs.size() * snks.size()) / ((double)n * n);
  vector<char> full(n, all_rows || share >= ALL_ROWS);
  for (int v : snks) full[v] = 1;
  vector<int> every(n);
  iota(every.begin(), every.end(), 0);

  vector<vector<char>> alive(G, vector<char>(A, 1));
  for (int g = 0; g < G; g++)
    for (int e : groups[g]) alive[g][e] = 0;

  vector<Work> work(THREADS);
  for (auto& w : work) w.init(n, A);
  vector<uint8_t> on0((size_t)n * A);
  vector<DestBuf> base(n);
  parallel(n, [&](int v, int t) {
    Work& w = work[t];
    shortest_dag(gr, v, alive[0].data(), w);
    copy(w.on.begin(), w.on.end(), on0.begin() + (size_t)v * A);
    for (int u : full[v] ? every : srcs)
      if (u != v && isfinite(w.dist[u])) ecmp(gr, u, w), base[v].add(w.ent, u);
  });

  // a pair changes only if its no-failure flow crosses a downed arc
  vector<DestBuf> over((size_t)max(G - 1, 0) * n);
  parallel((G - 1) * n, [&](int job, int t) {
    int g = job / n + 1, v = job % n;
    const char* al = alive[g].data();
    bool hit = false;
    for (int e : groups[g]) hit |= on0[(size_t)v * A + e] != 0;
    if (!hit) return;
    const DestBuf& b = base[v];
    vector<int> changed;
    size_t off = 0;
    for (size_t i = 0; i < b.us.size(); off += b.len[i++])
      for (size_t k = off; k < off + b.len[i]; k++)
        if (!al[b.c[k]]) {
          changed.push_back(b.us[i]);
          break;
        }
    if (changed.empty()) return;
    Work& w = work[t];
    shortest_dag(gr, v, al, w);
    DestBuf& o = over[job];
    for (int u : changed) {
      if (isfinite(w.dist[u])) ecmp(gr, u, w);
      else w.ent.clear();
      o.add(w.ent, u);
    }
  });

  Flows F;
  F.n = n;
  F.nn = (size_t)n * n;
  size_t total = 0, blocks = 0;
  for (auto& b : base) total += b.c.size();
  for (auto& o : over) total += o.c.size(), blocks += !o.us.empty();
  if (total >= UINT32_MAX) throw runtime_error("too many flow entries for 32-bit offsets");
  if (A > UINT16_MAX) throw runtime_error("too many arcs for 16-bit lengths");
  F.cols.resize(total);
  F.vals.resize(total);
  F.lo.assign(F.nn + blocks * n, 0);
  F.ln.assign(F.nn + blocks * n, 0);
  F.blk.assign((size_t)G * n, -1);
  size_t at = 0;
  auto put = [&](DestBuf& b, size_t row) {
    copy(b.c.begin(), b.c.end(), F.cols.begin() + at);
    copy(b.v.begin(), b.v.end(), F.vals.begin() + at);
    for (size_t i = 0; i < b.us.size(); i++) {
      F.lo[row + b.us[i]] = (uint32_t)at;
      F.ln[row + b.us[i]] = (uint16_t)b.len[i];
      at += b.len[i];
    }
    b = DestBuf();
  };
  for (int v = 0; v < n; v++) put(base[v], (size_t)v * n);
  int nb = 0;
  for (int g = 1; g < G; g++)
    for (int v = 0; v < n; v++) {
      DestBuf& o = over[(size_t)(g - 1) * n + v];
      if (o.us.empty()) continue;
      size_t row = F.nn + (size_t)nb * n;
      copy(F.lo.begin() + (size_t)v * n, F.lo.begin() + (size_t)v * n + n, F.lo.begin() + row);
      copy(F.ln.begin() + (size_t)v * n, F.ln.begin() + (size_t)v * n + n, F.ln.begin() + row);
      F.blk[(size_t)g * n + v] = nb++;
      put(o, row);
    }
  return F;
}

// ---------------------------------------------------------------- search

using Via = vector<int>;

static inline double pow16(double x) {
  x *= x; x *= x; x *= x; return x * x;
}
static inline double price_of(double x) { return x > 0 ? 16 * pow16(x) / x : 0.0; }

// the checker's budget cost: segments in one route but not the other
static int change(const Via& a, const Via& b, int s, int t) {
  auto segs = [&](const Via& w) {
    vector<pair<int, int>> p;
    int prev = s;
    for (int x : w) p.push_back({prev, x}), prev = x;
    p.push_back({prev, t});
    sort(p.begin(), p.end());
    p.erase(unique(p.begin(), p.end()), p.end());
    return p;
  };
  auto p = segs(a), q = segs(b);
  vector<pair<int, int>> both;
  set_intersection(p.begin(), p.end(), q.begin(), q.end(), back_inserter(both));
  return (int)(p.size() + q.size() - 2 * both.size());
}

struct Ent {
  int t, a;
  double v;
};

struct Move {
  double G, S;
  vector<Via> routes;
  vector<int> ts;
  vector<pair<int, long long>> cost;
  vector<Ent> ent;
};

struct Search {
  const Instance& I;
  int n, A, D, T, hops, K;
  vector<int> grp;
  Flows F;
  double setup = 0;

  vector<double> util, mass, price, top_v, scratch;
  vector<int> top_i;
  // per-thread merge scratch: dense arc accumulator and the arcs it touched
  vector<vector<double>> accs;
  vector<vector<int>> touch;
  vector<vector<pair<int, double>>> mergebuf;
  vector<vector<Ent>> cur;
  vector<long long> hot_ptr;
  vector<int> hot_d;
  vector<double> hot_v;
  vector<uint8_t> stale;
  vector<vector<pair<int, double>>> moved_in;
  vector<vector<Via>> routes;
  vector<long long> spent;
  mt19937_64 rng;
  Clock::time_point started;
  double time_limit;

  double vol(int d, int t) const { return I.vol[(size_t)d * T + t]; }

  Search(const Instance& inst, double tl, uint64_t seed)
      : I(inst), n(inst.n), A(inst.A), D(inst.D), T(inst.T), rng(seed), time_limit(tl) {
    hops = min(I.max_segments, MAX_PATH_LENGTH);
    K = min(TOP, A);
    auto t0 = Clock::now();
    vector<vector<int>> groups{{}};
    grp.assign(T, 0);
    for (int t = 0; t < T; t++) {
      if (I.down[t].empty()) continue;
      auto it = find(groups.begin(), groups.end(), I.down[t]);
      grp[t] = (int)(it - groups.begin());
      if (it == groups.end()) groups.push_back(I.down[t]);
    }
    F = build_flows(I, groups, hops > 2);

    // every demand starts on its direct route
    util.assign((size_t)T * A, 0);
    cur.assign(D, {});
    vector<long long> cnt((size_t)T * A + 1, 0);
    for (int d = 0; d < D; d++)
      for (int t = 0; t < T; t++) {
        if (!F.reach(grp[t], I.src[d], I.dst[d]))
          throw runtime_error("demand " + to_string(d) + " does not route at slot " + to_string(t));
        size_t i = F.idx(grp[t], I.src[d], I.dst[d]);
        for (uint32_t k = F.lo[i]; k < F.lo[i] + F.ln[i]; k++) {
          double v = F.vals[k] * vol(d, t);
          if (v <= 0) continue;
          cur[d].push_back({t, F.cols[k], v});
          util[(size_t)t * A + F.cols[k]] += v;
          cnt[(size_t)t * A + F.cols[k] + 1]++;
        }
      }
    // arc index: demands on (t, a) are hot_d/hot_v[hot_ptr[k] : hot_ptr[k+1]],
    // except stale ones (moved since), whose current load is in moved_in
    for (size_t k = 0; k < (size_t)T * A; k++) cnt[k + 1] += cnt[k];
    hot_ptr = cnt;
    hot_d.resize(cnt.back());
    hot_v.resize(cnt.back());
    vector<long long> fill_at(cnt.begin(), cnt.end() - 1);
    for (int d = 0; d < D; d++)
      for (auto& e : cur[d]) {
        long long p = fill_at[(size_t)e.t * A + e.a]++;
        hot_d[p] = d, hot_v[p] = e.v;
      }
    stale.assign((size_t)T * D, 0);
    moved_in.assign((size_t)T * A, {});
    mass.assign(T, 0);
    price.assign((size_t)T * A, 0);
    top_i.assign((size_t)T * K, 0);
    top_v.assign((size_t)T * K, 0);
    scratch.assign((size_t)T * A, 0);
    accs.assign(THREADS, vector<double>(A, 0));
    touch.assign(THREADS, {});
    mergebuf.assign(THREADS, {});
    for (int t = 0; t < T; t++) {
      for (int a = 0; a < A; a++) price[(size_t)t * A + a] = price_of(util[(size_t)t * A + a]);
      refresh_slot(t);
    }
    routes.assign(D, vector<Via>(T));
    spent.assign(T, 0);
    setup = since(t0);
  }

  void refresh_slot(int t) {
    const double* u = &util[(size_t)t * A];
    double m = 0;
    for (int a = 0; a < A; a++) m += pow16(u[a]);
    mass[t] = m;
    static thread_local vector<int> ids;
    ids.resize(A);
    iota(ids.begin(), ids.end(), 0);
    auto cmp = [&](int x, int y) { return u[x] != u[y] ? u[x] > u[y] : x < y; };
    partial_sort(ids.begin(), ids.begin() + K, ids.end(), cmp);
    for (int k = 0; k < K; k++) top_i[(size_t)t * K + k] = ids[k], top_v[(size_t)t * K + k] = u[ids[k]];
  }

  // caches of slots ts, where only arcs `changed` moved
  void refresh(const vector<int>& ts, const vector<int>& changed) {
    for (int t : ts) {
      for (int a : changed) price[(size_t)t * A + a] = price_of(util[(size_t)t * A + a]);
      refresh_slot(t);
    }
  }

  // merged unit entries of route s -> via -> e in group g, into worker w's scratch
  void gather(int d, const Via& via, int g, double scale, int w) {
    int prev = I.src[d];
    for (size_t i = 0; i <= via.size(); i++) {
      int nxt = i < via.size() ? via[i] : I.dst[d];
      F.add(F.idx(g, prev, nxt), scale, accs[w].data(), touch[w]);
      prev = nxt;
    }
  }
  bool routes_ok(int d, const Via& via, int g) const {
    int prev = I.src[d];
    for (size_t i = 0; i <= via.size(); i++) {
      int nxt = i < via.size() ? via[i] : I.dst[d];
      if (!F.reach(g, prev, nxt)) return false;
      prev = nxt;
    }
    return true;
  }

  // (slot, arc, value) of d on via in slot t, appended to out
  void route_slot(int d, const Via& via, int t, vector<Ent>& out) {
    auto& acc = accs[0];
    auto& touched = touch[0];
    touched.clear();
    gather(d, via, grp[t], vol(d, t), 0);
    sort(touched.begin(), touched.end());
    for (int c : touched) {
      if (acc[c] > 0) out.push_back({t, c, acc[c]});
      acc[c] = 0;
    }
  }
  vector<Ent> route(int d, const Via& via, vector<char>& ok) {
    vector<Ent> out;
    ok.assign(T, 0);
    for (int t = 0; t < T; t++) {
      ok[t] = routes_ok(d, via, grp[t]);
      route_slot(d, via, t, out);
    }
    return out;
  }

  void apply(int d, Move& mv) {
    vector<char> on(T, 0);
    for (int t : mv.ts) on[t] = 1;
    vector<int> changed;
    vector<Ent> next;
    for (auto& e : cur[d]) {
      if (!on[e.t]) {
        next.push_back(e);
        continue;
      }
      size_t k = (size_t)e.t * A + e.a;
      util[k] -= e.v;
      changed.push_back(e.a);
      if (stale[(size_t)e.t * D + d]) {
        auto& m = moved_in[k];
        for (size_t i = 0; i < m.size(); i++)
          if (m[i].first == d) {
            m[i] = m.back();
            m.pop_back();
            break;
          }
      }
    }
    for (int t : mv.ts) stale[(size_t)t * D + d] = 1;
    for (auto& e : mv.ent) {
      if (!on[e.t]) continue;
      size_t k = (size_t)e.t * A + e.a;
      util[k] += e.v;
      moved_in[k].push_back({d, e.v});
      changed.push_back(e.a);
      next.push_back(e);
    }
    stable_sort(next.begin(), next.end(), [](const Ent& a, const Ent& b) { return a.t < b.t; });
    cur[d] = std::move(next);
    sort(changed.begin(), changed.end());
    changed.erase(unique(changed.begin(), changed.end()), changed.end());
    refresh(mv.ts, changed);
    routes[d] = mv.routes;
    for (auto& [t, c] : mv.cost) spent[t] = c;
  }

  // hottest HOT (slot, arc) as t * A + a, hottest first
  vector<long long> hot_arcs() const {
    vector<pair<double, long long>> all;
    all.reserve((size_t)T * K);
    for (int t = 0; t < T; t++)
      for (int k = 0; k < K; k++)
        all.push_back({-top_v[(size_t)t * K + k], (long long)t * A + top_i[(size_t)t * K + k]});
    size_t h = min<size_t>(HOT, all.size());
    partial_sort(all.begin(), all.begin() + h, all.end());
    vector<long long> out;
    for (size_t i = 0; i < h; i++) out.push_back(all[i].second);
    return out;
  }

  // up to PER_ARC demands on arc a at slot t, largest load first
  vector<int> hot_demands(int t, int a) const {
    size_t k = (size_t)t * A + a;
    vector<pair<double, int>> c;
    for (long long p = hot_ptr[k]; p < hot_ptr[k + 1]; p++)
      if (!stale[(size_t)t * D + hot_d[p]]) c.push_back({-hot_v[p], hot_d[p]});
    for (auto& [d, v] : moved_in[k]) c.push_back({-v, d});
    size_t h = min<size_t>(PER_ARC, c.size());
    partial_sort(c.begin(), c.begin() + h, c.end());
    vector<int> out;
    for (size_t i = 0; i < h; i++) out.push_back(c[i].second);
    return out;
  }

  // best feasible move of d onto any of cands, for one slot or all slots at once
  bool evaluate_many(int d, const vector<Via>& cands, Move& best) {
    int C = (int)cands.size(), W = T + 1;
    const auto& old = cur[d];
    vector<double> bmax(T, -INF), oldgain(T, 0);
    for (auto& e : old) {
      size_t k = (size_t)e.t * A + e.a;
      scratch[k] = e.v;
      oldgain[e.t] += pow16(util[k]) - pow16(util[k] - e.v);
    }
    // max load with d removed: the first cached hot arc d does not use,
    // or the arcs d uses, minus d
    for (int t = 0; t < T; t++) {
      bool has = false;
      for (int k = 0; k < K && !has; k++)
        if (scratch[(size_t)t * A + top_i[(size_t)t * K + k]] == 0)
          bmax[t] = top_v[(size_t)t * K + k], has = true;
      if (!has && K < A)
        for (int a = 0; a < A; a++)
          bmax[t] = max(bmax[t], util[(size_t)t * A + a] - scratch[(size_t)t * A + a]);
    }
    for (auto& e : old) {
      size_t k = (size_t)e.t * A + e.a;
      bmax[e.t] = max(bmax[e.t], util[k] - e.v);
    }
    vector<double> G((size_t)C * W), S((size_t)C * W);
    vector<char> ok((size_t)C * W);
    // candidates are independent: score them on all threads when it pays
    const int CH = 16;
    auto score = [&](int job, int w) {
      auto& acc = accs[w];
      auto& touched = touch[w];
      auto& merged = mergebuf[w];
      // slots whose segments read the same table rows share one merged list
      vector<array<size_t, 8>> keys;
      vector<pair<size_t, size_t>> span;
      vector<char> fines;
      for (int k = job * CH; k < min(C, job * CH + CH); k++) {
        const Via& via = cands[k];
        int nseg = (int)via.size() + 1;
        if (nseg > 8) throw runtime_error("route with more than 8 segments");
        merged.clear(), keys.clear(), span.clear(), fines.clear();
        double gall = -INF, sall = 0;
        bool okall = true;
        for (int t = 0; t < T; t++) {
          int g = grp[t];
          array<size_t, 8> key{};
          bool fine = true;
          int prev = I.src[d];
          for (int i = 0; i < nseg; i++) {
            int nxt = i < nseg - 1 ? via[i] : I.dst[d];
            key[i] = F.idx(g, prev, nxt);
            fine &= prev == nxt || F.ln[key[i]] > 0;
            prev = nxt;
          }
          size_t j = 0;
          while (j < keys.size() && keys[j] != key) j++;
          if (j == keys.size()) {
            size_t b = merged.size();
            if (nseg == 1) {
              for (uint32_t q = F.lo[key[0]]; q < F.lo[key[0]] + F.ln[key[0]]; q++)
                merged.push_back({F.cols[q], F.vals[q]});
            } else {
              // segments of one route can share arcs
              touched.clear();
              for (int i = 0; i < nseg; i++) F.add(key[i], 1.0, acc.data(), touched);
              for (int c : touched) merged.push_back({c, acc[c]}), acc[c] = 0;
            }
            keys.push_back(key), span.push_back({b, merged.size()}), fines.push_back(fine);
          }
          double vt = vol(d, t);
          double gm = bmax[t], sm = mass[t] - oldgain[t];
          const double* ut = &util[(size_t)t * A];
          const double* st = &scratch[(size_t)t * A];
          for (size_t q = span[j].first; q < span[j].second; q++) {
            double v = merged[q].second * vt;
            if (v <= 0) continue;
            int c = merged[q].first;
            double bn = ut[c] - st[c], nw = bn + v;
            gm = max(gm, nw);
            sm += pow16(nw) - pow16(bn);
          }
          G[(size_t)k * W + t] = gm;
          S[(size_t)k * W + t] = sm;
          ok[(size_t)k * W + t] = fines[j];
          gall = max(gall, gm);
          sall += sm;
          okall &= fines[j] != 0;
        }
        G[(size_t)k * W + T] = gall;
        S[(size_t)k * W + T] = sall;
        ok[(size_t)k * W + T] = okall;
      }
    };
    int jobs = (C + CH - 1) / CH;
    if ((long)C * T >= 4096 && THREADS > 1) parallel(jobs, score);
    else for (int j = 0; j < jobs; j++) score(j, 0);
    for (auto& e : old) scratch[(size_t)e.t * A + e.a] = 0;

    vector<double> peak(T);
    double g0 = -INF, s0 = 0;
    for (int t = 0; t < T; t++) peak[t] = top_v[(size_t)t * K], g0 = max(g0, peak[t]), s0 += mass[t];
    vector<double> other(T, -INF);
    if (T > 1) {
      int i = (int)(max_element(peak.begin(), peak.end()) - peak.begin());
      double rest = -INF;
      for (int t = 0; t < T; t++)
        if (t != i) rest = max(rest, peak[t]);
      for (int t = 0; t < T; t++) other[t] = t == i ? rest : peak[i];
    }
    vector<int> good;
    for (int k = 0; k < C; k++)
      for (int c = 0; c < W; c++) {
        size_t f = (size_t)k * W + c;
        if (c < T) G[f] = max(G[f], other[c]), S[f] += s0 - mass[c];
        if (ok[f] && (G[f] < g0 - EPS || (G[f] <= g0 + EPS && S[f] < s0 * (1 - EPS))))
          good.push_back((int)f);
      }
    sort(good.begin(), good.end(), [&](int a, int b) {
      return G[a] != G[b] ? G[a] < G[b] : S[a] != S[b] ? S[a] < S[b] : a < b;
    });
    const auto& prev = routes[d];
    int s = I.src[d], e = I.dst[d];
    // best score first; the first one inside the budget wins
    for (int f : good) {
      int kk = f / W, col = f % W;
      vector<int> ts;
      if (col < T) ts = {col};
      else for (int t = 0; t < T; t++) ts.push_back(t);
      vector<Via> nr = prev;
      for (int t : ts) nr[t] = cands[kk];
      vector<pair<int, long long>> cost;
      bool fits = true;
      auto near = [&](int t) {
        if (t < 1 || t >= T) return;
        long long c = spent[t] - change(prev[t - 1], prev[t], s, e) + change(nr[t - 1], nr[t], s, e);
        cost.push_back({t, c});
        if (c > I.budget[t]) fits = false;
      };
      if (col < T) near(col), near(col + 1);
      else for (int t = 1; t < T; t++) near(t);
      if (!fits) continue;
      vector<char> okr;
      best = Move{G[f], S[f], std::move(nr), std::move(ts), std::move(cost), route(d, cands[kk], okr)};
      return true;
    }
    return false;
  }

  // priced cost of s -> w and w -> dest for every w, and of s -> w -> dest
  void two_hop(int g, const double* pr, int s, int dest, vector<double>& out, vector<double>& into,
               vector<double>& two) const {
    out.resize(n), into.resize(n), two.resize(n);
    for (int w = 0; w < n; w++) {
      out[w] = F.reach(g, s, w) ? F.cost(F.idx(g, s, w), pr) : INF;
      into[w] = F.reach(g, w, dest) ? F.cost(F.idx(g, w, dest), pr) : INF;
      two[w] = out[w] + into[w];
    }
    two[s] = two[dest] = INF;
  }

  vector<double> cmat;
  // waypoints of a cheapest s-dest path of at most hops closure edges (hops > 2)
  Via closure_via(int g, const double* pr, int s, int dest) {
    cmat.resize((size_t)n * n);
    parallel((n + 63) / 64, [&](int job, int) {
      for (int u = job * 64; u < min(n, job * 64 + 64); u++)
        for (int v = 0; v < n; v++) {
          double c = INF;
          // s is only the start and dest is only the end, same as a waypoint list
          if (u != v && v != s && u != dest && F.reach(g, u, v)) c = F.cost(F.idx(g, u, v), pr);
          cmat[(size_t)u * n + v] = c;
        }
    });
    vector<vector<double>> dist(hops + 1, vector<double>(n, INF));
    vector<vector<int>> prv(hops + 1, vector<int>(n, -1));
    dist[0][s] = 0;
    for (int k = 1; k <= hops; k++) {
      vector<double> at = dist[k - 1];
      at[dest] = INF;
      auto& dk = dist[k];
      auto& pk = prv[k];
      for (int u = 0; u < n; u++) {
        if (!isfinite(at[u])) continue;
        const double* row = &cmat[(size_t)u * n];
        for (int v = 0; v < n; v++) {
          double c = at[u] + row[v];
          if (c < dk[v]) dk[v] = c, pk[v] = u;
        }
      }
    }
    double best = INF;
    for (int k = 1; k <= hops; k++) best = min(best, dist[k][dest]);
    if (!isfinite(best)) return {};
    int k = 1;
    while (!(isfinite(dist[k][dest]) && dist[k][dest] <= best + 1e-9)) k++;  // fewer hops wins a tie
    vector<int> nodes{dest};
    int v = dest;
    for (int step = k; step > 0; step--) {
      v = prv[step][v];
      if (v < 0 || find(nodes.begin(), nodes.end(), v) != nodes.end()) return {};
      nodes.push_back(v);
    }
    reverse(nodes.begin(), nodes.end());
    if (nodes[0] != s || (int)nodes.size() != k + 1) return {};
    return Via(nodes.begin() + 1, nodes.end() - 1);
  }

  vector<double> pr, out_, into_, two_, ab_;
  // best improving move of d: direct + every single waypoint, then two-waypoint
  // routes from the PAIR_FIRST best first waypoints, then the closure path.
  // prices are taken at slot t with d's own load removed.
  bool best_move(int d, int t, Move& mv) {
    pr.assign(price.begin() + (size_t)t * A, price.begin() + (size_t)(t + 1) * A);
    for (auto& e : cur[d])
      if (e.t == t) pr[e.a] = price_of(util[(size_t)t * A + e.a] - e.v);
    int s = I.src[d], e = I.dst[d], g = grp[t];
    if (hops < 2) return evaluate_many(d, {Via{}}, mv);
    two_hop(g, pr.data(), s, e, out_, into_, two_);
    vector<int> order;
    for (int w = 0; w < n; w++)
      if (isfinite(two_[w])) order.push_back(w);
    stable_sort(order.begin(), order.end(), [&](int a, int b) { return two_[a] < two_[b]; });
    vector<Via> cands{Via{}};
    for (int w : order) cands.push_back({w});
    if (evaluate_many(d, cands, mv)) return true;
    if (hops < 3) return false;
    vector<Via> pairs;
    for (int i = 0; i < min<int>(PAIR_FIRST, (int)order.size()); i++) {
      int a = order[i];
      for (int b = 0; b < n; b++) {
        if (b == s || b == e || b == a || !F.reach(g, a, b)) continue;
        double c = out_[a] + F.cost(F.idx(g, a, b), pr.data()) + into_[b];
        if (isfinite(c)) pairs.push_back({a, b});
      }
    }
    if (!pairs.empty() && evaluate_many(d, pairs, mv)) return true;
    return evaluate_many(d, {closure_via(g, pr.data(), s, e)}, mv);
  }

  // put d on via in slots ts whatever the score; false (and no change) when
  // via does not route or breaks the budget
  bool force(int d, const Via& via, const vector<int>& ts, bool within_budget) {
    vector<char> ok;
    vector<Ent> ent = route(d, via, ok);
    for (int t : ts)
      if (!ok[t]) return false;
    const auto& old = routes[d];
    vector<Via> nr = old;
    for (int t : ts) nr[t] = via;
    int s = I.src[d], e = I.dst[d];
    vector<pair<int, long long>> cost;
    for (int t = 1; t < T; t++) {
      long long c = spent[t] - change(old[t - 1], old[t], s, e) + change(nr[t - 1], nr[t], s, e);
      if (within_budget && c > I.budget[t]) return false;
      cost.push_back({t, c});
    }
    Move mv{0, 0, std::move(nr), ts, std::move(cost), std::move(ent)};
    apply(d, mv);
    return true;
  }

  // every demand back onto its saved routes; steps may pass over the budget,
  // the end state is the saved one, which fits
  void restore(const vector<vector<Via>>& saved) {
    for (int d = 0; d < D; d++) {
      if (routes[d] == saved[d]) continue;
      vector<pair<Via, vector<int>>> by_via;
      for (int t = 0; t < T; t++) {
        if (routes[d][t] == saved[d][t]) continue;
        auto it = find_if(by_via.begin(), by_via.end(), [&](auto& p) { return p.first == saved[d][t]; });
        if (it == by_via.end()) by_via.push_back({saved[d][t], {t}});
        else it->second.push_back(t);
      }
      for (auto& [via, ts] : by_via)
        if (!force(d, via, ts, false)) throw runtime_error("restore failed");
    }
  }

  // every (slot, arc) load, worst first: the order the challenge ranks
  vector<double> key() const {
    vector<double> k(util);
    sort(k.begin(), k.end(), greater<>());
    return k;
  }
  static bool lex_less(const vector<double>& a, const vector<double>& b) {
    for (size_t i = 0; i < a.size(); i++)
      if (fabs(a[i] - b[i]) > EPS) return a[i] < b[i];
    return false;
  }

  size_t randbelow(size_t m) { return (size_t)(rng() % m); }

  // send `size` random demands of the 3 hottest arcs to a random single
  // waypoint in every slot, worse or not
  void kick(int size) {
    vector<int> pool;
    auto hot = hot_arcs();
    for (size_t i = 0; i < min<size_t>(3, hot.size()); i++)
      for (int d : hot_demands((int)(hot[i] / A), (int)(hot[i] % A))) pool.push_back(d);
    sort(pool.begin(), pool.end());
    pool.erase(unique(pool.begin(), pool.end()), pool.end());
    if (pool.empty() || hops < 2) return;
    int m = min<int>(size, (int)pool.size());
    for (int i = 0; i < m; i++) swap(pool[i], pool[i + randbelow(pool.size() - i)]);
    vector<int> all(T);
    iota(all.begin(), all.end(), 0);
    vector<int> perm(n);
    for (int i = 0; i < m; i++) {
      int d = pool[i];
      iota(perm.begin(), perm.end(), 0);
      for (int j = 0; j < min(8, n); j++) swap(perm[j], perm[j + randbelow(n - j)]);
      for (int j = 0; j < min(8, n); j++) {
        int w = perm[j];
        if (w != I.src[d] && w != I.dst[d] && force(d, {w}, all, true)) break;
      }
    }
  }

  bool out_of_time() const { return since(started) >= time_limit; }

  // improving moves until none is left or time runs out
  int descend() {
    int moves = 0;
    // don't-look bits per demand, retried once before stopping
    vector<char> skip(D, 0);
    bool cleared = false;
    while (!out_of_time()) {
      bool moved = false;
      for (long long f : hot_arcs()) {
        int t = (int)(f / A), a = (int)(f % A);
        for (int d : hot_demands(t, a)) {
          if (out_of_time()) break;
          if (skip[d]) continue;
          Move mv;
          if (!best_move(d, t, mv)) {
            skip[d] = 1;
            continue;
          }
          apply(d, mv);
          moves++;
          moved = true;
          break;
        }
        if (moved || out_of_time()) break;
      }
      if (moved) {
        cleared = false;
        continue;
      }
      if (cleared) break;
      fill(skip.begin(), skip.end(), 0);
      cleared = true;
    }
    return moves;
  }

  vector<double> slot_max() const {
    vector<double> m(T, -INF);
    for (int t = 0; t < T; t++)
      for (int a = 0; a < A; a++) m[t] = max(m[t], util[(size_t)t * A + a]);
    return m;
  }

  // iterated local search: descend, keep the best local optimum by the full
  // worst-first load vector, restart from it after a random kick
  void run(bool log) {
    started = Clock::now();
    vector<double> first(T);
    for (int t = 0; t < T; t++) first[t] = top_v[(size_t)t * K];
    long moves = descend();
    auto best_key = key();
    auto best_routes = routes;
    long rounds = 0, wins = 0;
    while (!out_of_time()) {
      restore(best_routes);
      kick(1 + (int)randbelow(KICK));
      moves += descend();
      rounds++;
      auto now = key();
      if (lex_less(now, best_key)) best_key = std::move(now), best_routes = routes, wins++;
    }
    restore(best_routes);
    if (log) {
      auto last = slot_max();
      printf("  %ld moves, %ld kicks (%ld improved), mlu [", moves, rounds, wins);
      for (int t = 0; t < T; t++) printf("%s%.4f", t ? ", " : "", first[t]);
      printf("] -> [");
      for (int t = 0; t < T; t++) printf("%s%.4f", t ? ", " : "", last[t]);
      printf("], spent {");
      for (int t = 1; t < T; t++) printf("%s%d: %lld", t > 1 ? ", " : "", t, spent[t]);
      printf("}, setup %.1fs, search %.1fs\n", setup, since(started));
      fflush(stdout);
    }
  }

  // loads and budget rebuilt from the routes alone must match the search state
  void self_check() {
    vector<double> u((size_t)T * A, 0);
    vector<Ent> ent;
    for (int d = 0; d < D; d++)
      for (int t = 0; t < T; t++) {
        if (!routes_ok(d, routes[d][t], grp[t])) throw runtime_error("self-check: route does not route");
        ent.clear();
        route_slot(d, routes[d][t], t, ent);
        for (auto& e : ent) u[(size_t)e.t * A + e.a] += e.v;
      }
    for (size_t k = 0; k < u.size(); k++)
      if (fabs(u[k] - util[k]) > 1e-6 * max(1.0, fabs(u[k]))) throw runtime_error("self-check: loads drifted");
    for (int t = 1; t < T; t++) {
      long long c = 0;
      for (int d = 0; d < D; d++) c += change(routes[d][t - 1], routes[d][t], I.src[d], I.dst[d]);
      if (c != spent[t] || c > I.budget[t]) throw runtime_error("self-check: budget");
    }
  }
};

static void write(const vector<vector<Via>>& routes, const filesystem::path& path) {
  filesystem::create_directories(path.parent_path());
  ofstream f(path);
  f << "{\n  \"srpaths\": [";
  bool firstrow = true;
  for (size_t d = 0; d < routes.size(); d++)
    for (size_t t = 0; t < routes[d].size(); t++) {
      f << (firstrow ? "\n" : ",\n") << "    {\n      \"d\": " << d << ",\n      \"t\": " << t
        << ",\n      \"w\": ";
      firstrow = false;
      auto& w = routes[d][t];
      if (w.empty()) f << "[]";
      else {
        f << "[";
        for (size_t i = 0; i < w.size(); i++) f << (i ? ",\n" : "\n") << "        " << w[i];
        f << "\n      ]";
      }
      f << "\n    }";
    }
  f << "\n  ]\n}\n";
}

int main(int argc, char** argv) {
  double time_limit = 120;
  uint64_t seed = 0;
  string data = "data", outdir = "out/sol_cpp";
  vector<string> names;
  for (int i = 1; i < argc; i++) {
    string a = argv[i];
    auto next = [&]() -> string {
      if (i + 1 >= argc) throw runtime_error("missing value for " + a);
      return argv[++i];
    };
    if (a == "-t") time_limit = stod(next());
    else if (a == "-s") seed = stoull(next());
    else if (a == "-j") THREADS = max(1, stoi(next()));
    else if (a == "-d") data = next();
    else if (a == "-o") outdir = next();
    else names.push_back(a);
  }
  if (names.empty()) {
    fprintf(stderr, "usage: %s [-t seconds] [-s seed] [-j threads] [-d datadir] [-o outdir] setA/setA-01 ...\n", argv[0]);
    return 2;
  }
  for (auto& name : names) {
    printf("%s\n", name.c_str());
    fflush(stdout);
    Instance I = load(data + "/" + name);
    Search S(I, time_limit, seed);
    S.run(true);
    S.self_check();
    write(S.routes, filesystem::path(outdir) / (filesystem::path(name).filename().string() + "-srpaths.json"));
  }
  return 0;
}
