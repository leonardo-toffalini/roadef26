// Copied from src/sol.cpp: json reader, instance loader, ECMP unit-flow tables, budget cost, writer.
#pragma once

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

using Via = vector<int>;
// the checker's budget cost: segments in one route but not the other
static int change(const Via& a, const Via& b, int s, int t) {
  if (a == b) return 0;
  // thread_local buffers: this runs for every candidate move, heap churn dominated it
  thread_local vector<pair<int, int>> p, q;
  auto segs = [&](const Via& w, vector<pair<int, int>>& o) {
    o.clear();
    int prev = s;
    for (int x : w) o.push_back({prev, x}), prev = x;
    o.push_back({prev, t});
    sort(o.begin(), o.end());
    o.erase(unique(o.begin(), o.end()), o.end());
  };
  segs(a, p), segs(b, q);
  size_t both = 0;
  for (size_t i = 0, j = 0; i < p.size() && j < q.size();)
    if (p[i] < q[j]) i++;
    else if (q[j] < p[i]) j++;
    else both++, i++, j++;
  return (int)(p.size() + q.size() - 2 * both);
}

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
