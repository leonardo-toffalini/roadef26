// Exact lexicographic local search for T-ASR (ROADEF 2026).
//
// The objective is the vector of all (slot, arc) utilizations sorted worst-first,
// compared lexicographically, values truncated to 6 decimals as the scoring does
// (ties on the truncated vector are broken by the exact one). A move changes a
// few entries only, and for equal-size multisets the lex order of
// sorted(U + X) vs sorted(U + Y) is the lex order of sorted(X) vs sorted(Y),
// so a move is scored on the entries it touches.
//
// Search: walk entries worst-first; for each, try to re-route the demands that
// load it, applied in all slots (budget free) or in its slot only (budget
// checked). Candidates: direct, every single waypoint, pairs built on the 4 best
// singles; when that fails for every demand of the entry, routes of up to S
// segments from a k-best hop-bounded shortest path in the closure graph (see generate()). Apply the
// best lex-improving move of the first demand that has one, then start over.
// When no single move helps an entry among the first -m, a MIP (CPLEX) re-routes
// many demands at once (see mip()). At a local optimum, kick (a few demands on
// hot entries get random routes; every -U-th kick, the first included, instead unsplits all demands to free
// the budget), descend again, and keep the lex-best solution
// seen (iterated local search; -L enables late acceptance of worse optima).
// Entries at their cut-arc lower bound, or proved stuck by the MIP with their load unchanged,
// are settled: descent depth, MIP depth and kicks count from the first unsettled entry (the
// frontier).
//
// Build: C=~/Applications/CPLEX_Studio222/cplex; c++ -O3 -march=native -std=c++17 -pthread lex/lex.cpp \
//          -I$C/include -L$C/lib/arm64_osx/static_pic -lcplex -framework Accelerate -o lex/lex
// Run:   lex/lex [-j threads] [-t sec] [-i init.json] [-o out.json] [-b best.csv] [-k kick] [-g gen-demands] [-G gen-depth] [-U reset-every] [-F first-descent-share] [-m mip-depth] [-M mip-sec] [-L late-acceptance] [-s seed] data/setX/setX-01

#include "common.h"

#include <ilcplex/cplex.h>

#include <condition_variable>
#include <mutex>

// values within 1e-9 above a 6-decimal grid point count as just below it: the
// checker computes such sums as e.g. 0.153723999999 where ours drift to 0.1537240000001
// Persistent worker pool: run(n, f) calls f(job, worker) for job in [0, n) on
// all workers (the caller is worker 0) and returns when every job is done.
// Not reentrant: jobs must not call run().
struct Pool {
  vector<thread> th;
  mutex m;
  condition_variable wake, idle;
  function<void(int, int)> job;
  int jobs = 0, active = 0;
  atomic<int> next{0};
  long round = 0;
  bool stop = false;
  explicit Pool(int k) {
    for (int w = 1; w < k; w++)
      th.emplace_back([this, w] {
        long seen = 0;
        for (;;) {
          unique_lock<mutex> l(m);
          wake.wait(l, [&] { return stop || round != seen; });
          if (stop) return;
          seen = round;
          l.unlock();
          work(w);
          l.lock();
          if (--active == 0) idle.notify_one();
        }
      });
  }
  void work(int w) {
    for (int j; (j = next++) < jobs;) job(j, w);
  }
  void run(int n, function<void(int, int)> f) {
    if (n <= 0) return;
    if (th.empty() || n == 1) {
      for (int j = 0; j < n; j++) f(j, 0);
      return;
    }
    {
      lock_guard<mutex> l(m);
      job = std::move(f), jobs = n, next = 0, active = (int)th.size(), round++;
    }
    wake.notify_all();
    work(0);
    unique_lock<mutex> l(m);
    idle.wait(l, [&] { return active == 0; });
  }
  ~Pool() {
    {
      lock_guard<mutex> l(m);
      stop = true;
    }
    wake.notify_all();
    for (auto& t : th) t.join();
  }
};

static double trunc6(double x) { return floor(x * 1e6 - 1e-3) / 1e6; }

// <0 if a is lex-better (smaller) than b; both sorted worst-first
static int lexcmp(const vector<double>& a, const vector<double>& b) {
  size_t n = min(a.size(), b.size());
  for (size_t i = 0; i < n; i++) {
    double x = trunc6(a[i]), y = trunc6(b[i]);
    if (x != y) return x < y ? -1 : 1;
  }
  for (size_t i = 0; i < n; i++)
    if (fabs(a[i] - b[i]) > 1e-13) return a[i] < b[i] ? -1 : 1;
  return 0;
}

// lexcmp of a and b sorted worst-first, sorting only as far as needed: the truncated
// pass is usually decided in the first entries (setX-01: mostly 16..63 of ~500), so pop
// those off heaps and fully sort only when it is not. Same result as sorting both;
// a and b are clobbered.
static int lexcmp_unsorted(vector<double>& a, vector<double>& b) {
  size_t n = a.size(), lazy = min<size_t>(n, 64);
  if (n == b.size()) {
    make_heap(a.begin(), a.end()), make_heap(b.begin(), b.end());
    for (size_t i = 0; i < lazy; i++) {
      pop_heap(a.begin(), a.end() - i), pop_heap(b.begin(), b.end() - i);
      double x = trunc6(a[n - 1 - i]), y = trunc6(b[n - 1 - i]);
      if (x != y) return x < y ? -1 : 1;
    }
    // the popped maxima sit at the end in ascending order: sort the rest ascending, flip
    sort(a.begin(), a.end() - lazy), sort(b.begin(), b.end() - lazy);
    reverse(a.begin(), a.end()), reverse(b.begin(), b.end());
  } else {
    sort(a.rbegin(), a.rend()), sort(b.rbegin(), b.rend());
  }
  return lexcmp(a, b);
}

struct Lex {
  const Instance& I;
  int n, A, D, T;
  vector<int> grp;
  Flows F;
  vector<vector<Via>> routes;           // routes[d][t]
  vector<double> util;                  // util[t * A + a]
  vector<vector<pair<int, double>>> on; // on[t * A + a]: (demand, contribution)
  vector<long long> spent;              // budget used at transition t-1 -> t
  Pool pool{THREADS};
  // Scratch buffers are thread_local: candidates are evaluated on several threads
  // (eval_all), reading the solution state; moves are applied on the main thread.

  double vol(int d, int t) const { return I.vol[(size_t)d * T + t]; }

  Lex(const Instance& inst) : I(inst), n(inst.n), A(inst.A), D(inst.D), T(inst.T) {
    vector<vector<int>> groups{{}};
    grp.assign(T, 0);
    for (int t = 0; t < T; t++) {
      if (I.down[t].empty()) continue;
      auto it = find(groups.begin(), groups.end(), I.down[t]);
      grp[t] = (int)(it - groups.begin());
      if (it == groups.end()) groups.push_back(I.down[t]);
    }
    F = build_flows(I, groups, true);
    routes.assign(D, vector<Via>(T));
    util.assign((size_t)T * A, 0);
    on.assign((size_t)T * A, {});
    spent.assign(T, 0);
    lower_bounds();
  }

  // Cut-arc lower bounds: LB[t * A + a] is the load that arc a carries in slot t on every
  // routing, from the demands whose every s -> t path in that slot's topology crosses a
  // (each such route crosses it at least once). Found per source as the arc nodes on the
  // dominator chain of t in the arc-subdivided graph (Cooper-Harvey-Kennedy).
  // An entry at its bound cannot go down: the search skips it (setX-03: the first 61).
  vector<double> LB;
  vector<double> proven;  // util of an entry when the MIP last proved it stuck, -1 if none
  void lower_bounds() {
    LB.assign((size_t)T * A, 0);
    proven.assign((size_t)T * A, -1);
    vector<vector<int>> by_src(n), out(n), in(n);
    for (int d = 0; d < D; d++) by_src[I.src[d]].push_back(d);
    for (int a = 0; a < A; a++) out[I.fr[a]].push_back(a), in[I.to[a]].push_back(a);
    int V = n + A, G = *max_element(grp.begin(), grp.end()) + 1;
    vector<vector<double>> acc(THREADS, vector<double>((size_t)T * A, 0));
    for (int g = 0; g < G; g++) {
      vector<int> ts;
      for (int t = 0; t < T; t++)
        if (grp[t] == g) ts.push_back(t);
      if (ts.empty()) continue;
      vector<char> up(A, 1);
      for (int a : I.down[ts[0]]) up[a] = 0;
      pool.run(n, [&](int s, int w) {
        if (by_src[s].empty()) return;
        thread_local vector<int> po, idom, order;
        thread_local vector<pair<int, int>> stk;
        po.assign(V, -1), idom.assign(V, -1), order.clear();
        // DFS postorder; successors: node v -> arc node n + a (arc a up, out of v) -> head of a
        vector<char> seen(V, 0);
        seen[s] = 1, stk.assign(1, {s, 0});
        while (!stk.empty()) {
          auto& [x, i] = stk.back();
          int y = -1;
          if (x >= n) y = i++ == 0 ? I.to[x - n] : -1;
          else {
            while (i < (int)out[x].size() && !up[out[x][i]]) i++;
            if (i < (int)out[x].size()) y = n + out[x][i++];
          }
          if (y < 0) {
            po[x] = (int)order.size(), order.push_back(x), stk.pop_back();
          } else if (!seen[y]) {
            seen[y] = 1, stk.push_back({y, 0});
          }
        }
        auto meet = [&](int a, int b) {
          while (a != b) {
            while (po[a] < po[b]) a = idom[a];
            while (po[b] < po[a]) b = idom[b];
          }
          return a;
        };
        idom[s] = s;
        for (bool changed = true; changed;) {
          changed = false;
          for (int j = (int)order.size() - 2; j >= 0; j--) {  // reverse postorder, s excluded
            int x = order[j], nw = -1;
            auto pred = [&](int q) {
              if (po[q] >= 0 && idom[q] >= 0) nw = nw < 0 ? q : meet(q, nw);
            };
            if (x >= n) pred(I.fr[x - n]);
            else
              for (int a : in[x])
                if (up[a]) pred(n + a);
            if (nw >= 0 && idom[x] != nw) idom[x] = nw, changed = true;
          }
        }
        auto& L = acc[w];
        for (int d : by_src[s])
          for (int x = I.dst[d]; po[x] >= 0 && x != s;) {
            x = idom[x];
            if (x >= n)
              for (int t : ts) L[(size_t)t * A + (x - n)] += vol(d, t) / I.cap[x - n];
          }
      });
    }
    for (auto& L : acc)
      for (size_t k = 0; k < L.size(); k++) LB[k] += L[k];
  }

  // shortcut: an entry the MIP proved stuck stays skipped while its own load is unchanged,
  // although moves elsewhere (budget, neighbours) may have opened a move; reset kicks clear it.
  // tolerance: set_all() rebuilds loads from zero, which moves their last bits and would drop every proof
  bool settled(size_t k) const { return util[k] <= LB[k] + 1e-9 || fabs(proven[k] - util[k]) <= 1e-12; }
  // the frontier: first entry, worst-first, that is not settled
  int frontier(const vector<size_t>& ord) const {
    int p = 0;
    while (p < (int)ord.size() && util[ord[p]] > 0 && settled(ord[p])) p++;
    return p;
  }

  bool valid(const Via& r, int d, int t) const {
    int g = grp[t], prev = I.src[d];
    for (int w : r) {
      if (!F.reach(g, prev, w)) return false;
      prev = w;
    }
    return F.reach(g, prev, I.dst[d]);
  }

  // (arc, utilization) that route r of demand d adds in slot t, sorted by arc
  // A merge of the segments' unit flows (each sorted by arc, an arc once), summed in
  // segment order from 0: the same sums as accumulating segment by segment, no sort.
  void contrib(const Via& r, int d, int t, vector<pair<int, double>>& out) const {
    thread_local vector<pair<uint32_t, uint32_t>> segs;  // [next, end) per segment
    segs.clear();
    int g = grp[t], prev = I.src[d];
    double v = vol(d, t);
    auto seg = [&](int x, int y) {
      if (x == y) return;
      size_t i = F.idx(g, x, y);
      segs.push_back({F.lo[i], F.lo[i] + F.ln[i]});
    };
    for (int w : r) seg(prev, w), prev = w;
    seg(prev, I.dst[d]);
    out.clear();
    const int32_t* col = F.cols.data();
    const double* val = F.vals.data();
    auto emit = [&](int a, double s) {
      if (s != 0) out.push_back({a, s});
    };
    if (segs.size() == 1) {  // direct route
      for (uint32_t k = segs[0].first; k < segs[0].second; k++) emit(col[k], 0.0 + val[k] * v);
    } else if (segs.size() == 2) {  // one waypoint
      uint32_t i = segs[0].first, ie = segs[0].second, j = segs[1].first, je = segs[1].second;
      while (i < ie || j < je) {
        if (j == je || (i < ie && col[i] < col[j])) emit(col[i], 0.0 + val[i] * v), i++;
        else if (i == ie || col[j] < col[i]) emit(col[j], 0.0 + val[j] * v), j++;
        else {
          double s = 0.0 + val[i] * v;
          s += val[j] * v;
          emit(col[i], s), i++, j++;
        }
      }
    } else {
      for (;;) {
        int a = INT_MAX;
        for (auto [k, e] : segs)
          if (k < e) a = min(a, (int)col[k]);
        if (a == INT_MAX) break;
        double s = 0;
        for (auto& [k, e] : segs)
          if (k < e && col[k] == a) s += val[k++] * v;
        emit(a, s);
      }
    }
  }

  // utilization of route r on arc a in slot t (cheap pre-filter)
  double on_arc(const Via& r, int d, int t, int a) const {
    int g = grp[t], prev = I.src[d];
    double s = 0;
    auto seg = [&](int x, int y) {
      if (x == y) return;
      size_t i = F.idx(g, x, y);
      auto b = F.cols.begin() + F.lo[i], e = b + F.ln[i];
      auto it = lower_bound(b, e, a);
      if (it != e && *it == a) s += F.vals[it - F.cols.begin()];
    };
    for (int w : r) seg(prev, w), prev = w;
    seg(prev, I.dst[d]);
    return s * vol(d, t);
  }

  void place(int d, int t, int sign) {
    thread_local vector<pair<int, double>> c;
    contrib(routes[d][t], d, t, c);
    for (auto [a, x] : c) {
      size_t k = (size_t)t * A + a;
      util[k] += sign * x;
      auto& L = on[k];
      if (sign > 0) L.push_back({d, x});
      else
        for (size_t i = 0; i < L.size(); i++)
          if (L[i].first == d) { L[i] = L.back(); L.pop_back(); break; }
    }
  }

  void set_all(const vector<vector<Via>>& init) {
    fill(util.begin(), util.end(), 0.0);
    for (auto& L : on) L.clear();
    for (int d = 0; d < D; d++)
      for (int t = 0; t < T; t++) {
        routes[d][t] = init.empty() ? Via{} : init[d][t];
        if (!valid(routes[d][t], d, t)) throw runtime_error("invalid initial route");
        place(d, t, +1);
      }
    for (int t = 1; t < T; t++) {
      spent[t] = 0;
      for (int d = 0; d < D; d++) spent[t] += change(routes[d][t - 1], routes[d][t], I.src[d], I.dst[d]);
      if (spent[t] > I.budget[t]) throw runtime_error("initial solution breaks the budget");
    }
  }

  // A candidate: demand d gets route r in slots ts. delta = (entry, new util) sorted by entry.
  struct Cand {
    int d = -1;
    Via r;
    vector<int> ts;
    vector<pair<size_t, double>> delta;
  };

  void build_delta(Cand& c) const {
    // per slot: the current route's contribution, kept while (d, route) repeats, as it
    // does over all candidates of one demand (contrib depends on d, t and the route only)
    struct Old {
      int d = -1;
      Via r;
      vector<pair<int, double>> c;
    };
    thread_local vector<Old> olds;
    thread_local vector<pair<int, double>> nw;
    if ((int)olds.size() != T) olds.assign(T, {});
    c.delta.clear();
    for (int t : c.ts) {
      Old& O = olds[t];
      if (O.d != c.d || O.r != routes[c.d][t]) O.d = c.d, O.r = routes[c.d][t], contrib(O.r, c.d, t, O.c);
      const auto& o = O.c;
      contrib(c.r, c.d, t, nw);
      size_t i = 0, j = 0;
      while (i < o.size() || j < nw.size()) {
        int a;
        double x = 0;
        if (j == nw.size() || (i < o.size() && o[i].first < nw[j].first)) a = o[i].first, x = -o[i++].second;
        else if (i == o.size() || nw[j].first < o[i].first) a = nw[j].first, x = nw[j++].second;
        else a = o[i].first, x = nw[j].second - o[i].second, i++, j++;
        size_t k = (size_t)t * A + a;
        c.delta.push_back({k, max(0.0, util[k] + x)});
      }
    }
    if (!is_sorted(c.delta.begin(), c.delta.end())) sort(c.delta.begin(), c.delta.end());  // sorted when ts is
  }

  // <0 if applying x gives a lex-smaller vector than applying y (y may be the empty move)
  int compare(const Cand& x, const Cand* y) const {
    const auto& X = x.delta;
    static const vector<pair<size_t, double>> none;
    const auto& Y = y ? y->delta : none;
    auto merge = [&](auto f) {  // f(value under x, value under y) per touched entry
      size_t i = 0, j = 0;
      while (i < X.size() || j < Y.size()) {
        if (j == Y.size() || (i < X.size() && X[i].first < Y[j].first)) f(X[i].second, util[X[i].first]), i++;
        else if (i == X.size() || Y[j].first < X[i].first) f(util[Y[j].first], Y[j].second), j++;
        else f(X[i].second, Y[j].second), i++, j++;
      }
    };
    // the maxima alone (lexcmp's first step) decide 95% of the calls on setA-10, few on setX-01
    double ma = -INF, mb = -INF;
    merge([&](double p, double q) { ma = max(ma, p), mb = max(mb, q); });
    if (trunc6(ma) != trunc6(mb)) return trunc6(ma) < trunc6(mb) ? -1 : 1;
    thread_local vector<double> a, b;
    a.clear(), b.clear();
    merge([&](double p, double q) { a.push_back(p), b.push_back(q); });
    return lexcmp_unsorted(a, b);
  }

  // (transition, change in budget use) of applying c, nonzero ones only
  void budget_delta(const Cand& c, vector<pair<int, long long>>& out) const {
    out.clear();
    thread_local vector<char> in;
    in.assign(T, 0);
    for (int t : c.ts) in[t] = 1;
    int s = I.src[c.d], e = I.dst[c.d];
    for (int t = 1; t < T; t++) {
      if (!in[t] && !in[t - 1]) continue;
      const Via& a = in[t - 1] ? c.r : routes[c.d][t - 1];
      const Via& b = in[t] ? c.r : routes[c.d][t];
      long long dc = change(a, b, s, e) - change(routes[c.d][t - 1], routes[c.d][t], s, e);
      if (dc) out.push_back({t, dc});
    }
  }

  // cost: (transition, new budget use) of applying c
  bool budget_ok(const Cand& c, vector<pair<int, long long>>& cost) const {
    budget_delta(c, cost);
    for (auto& [t, v] : cost)
      if ((v += spent[t]) > I.budget[t]) return false;
    return true;
  }

  void apply(const Cand& c) {
    vector<pair<int, long long>> cost;
    if (!budget_ok(c, cost)) throw runtime_error("apply: budget");
    for (int t : c.ts) place(c.d, t, -1), routes[c.d][t] = c.r, place(c.d, t, +1);
    for (auto [t, v] : cost) spent[t] = v;
  }

  // Route generator. In the closure of slot t0 (one edge per segment x -> y), an
  // edge's length is a vector: its unit load on the anchor arc a0, then on the
  // next M-1 hottest arcs of the slot, then sum_a 16 b_a^15 phi(a) to order the
  // rest. Lengths add along a route and compare lexicographically, so a
  // hop-bounded k-best Bellman-Ford lists routes of up to S segments by how
  // little they load the hot arcs. Edges that would lift any arc to >= the
  // anchor's value are left out: such routes cannot be lex-improving.
  static const int M = 6, C = M + 1, KL = 3, KR = 8;
  struct Lab {
    double len[C];
    int hops, node, parent;  // parent: index in the previous layer, -1 at s
  };
  static bool shorter(const Lab& x, const Lab& y) {
    for (int c = 0; c < C; c++)
      if (fabs(x.len[c] - y.len[c]) > 1e-15 * max(1.0, fabs(x.len[c]))) return x.len[c] < y.len[c];
    return x.hops < y.hops;
  }
  int late = 10;           // late-acceptance history length, in kicks (1 = plain ILS)
  int gen_demands = 3;  // the generator tries only the entry's largest contributors
  int gen_depth = 30;   // ... and only on the first gen_depth entries
  double first_share = 0.35;  // the first descent gets at most this share of the time, so kicks run in short runs
  // the last lns_share of the time: MIPs at the top entry above its bound, each on a random
  // demand set, since a proof that the entry is stuck holds only for the demands it looked at
  double lns_share = 0.3;
  bool lns = false;
  mt19937_64 lrng;
  long long lns_calls = 0, lns_hits = 0;
  int reset_every = 5;  // every reset_every-th kick (from the first) unsplits every demand instead (0 = never)
  atomic<long long> gen_calls{0}, gen_hits{0};  // generator runs, and runs that found a move
  // generator buffers; generate() runs on the main thread and splits its loops over the pool
  vector<double> E;     // E[(x * n + y) * C + c]
  vector<char> usable;  // segment exists and is not banned
  vector<double> price, thr;
  vector<int> comp;

  vector<Via> generate(int d, int t0, int a0) {
    int g = grp[t0], s = I.src[d], e = I.dst[d];
    double v = vol(d, t0);
    const double* u = &util[(size_t)t0 * A];
    double u0 = u[a0];
    thread_local vector<pair<int, double>> own;
    contrib(routes[d][t0], d, t0, own);
    price.assign(A, 0), thr.assign(A, INF), comp.assign(A, -1);
    vector<double> b(u, u + A);
    for (auto [a, x] : own) b[a] = max(0.0, b[a] - x);
    for (int a = 0; a < A; a++) {
      double x = b[a];
      price[a] = x > 0 ? 16 * pow(x, 15) : 0;
      if (v > 0) thr[a] = (u0 - x) / v;  // phi(a) >= thr[a] lifts arc a to >= u0
    }
    // components: anchor first, then the hottest other arcs of the slot below it
    vector<int> hot;
    for (int a = 0; a < A; a++)
      if (a != a0 && u[a] < u0) hot.push_back(a);
    int take = min<int>(M - 1, hot.size());
    partial_sort(hot.begin(), hot.begin() + take, hot.end(), [&](int x, int y) { return u[x] > u[y]; });
    comp[a0] = 0;
    for (int i = 0; i < take; i++) comp[hot[i]] = i + 1;
    // no full clear (n^2 C doubles per call): every entry read is zeroed in its job first
    E.resize((size_t)n * n * C);
    usable.resize((size_t)n * n);
    pool.run(n, [&](int x, int) {  // one source row per job
      for (int y = 0; y < n; y++) {
        size_t p = (size_t)x * n + y;
        usable[p] = 0;
        if (x == y || y == s || x == e || !F.reach(g, x, y)) continue;
        size_t i = F.idx(g, x, y);
        double* L = &E[p * C];
        fill(L, L + C, 0.0);
        bool ok = true;
        for (uint32_t k = F.lo[i], end = k + F.ln[i]; k < end && ok; k++) {
          int a = F.cols[k];
          double f = F.vals[k];
          if (f >= thr[a] - 1e-15) ok = false;
          L[M] += f * price[a];
          if (comp[a] >= 0) L[comp[a]] += f;
        }
        usable[p] = ok;
      }
    });
    // layer h holds up to KL labels per node: routes s -> ... -> node with h segments
    int S = I.max_segments;
    vector<vector<Lab>> layer(S + 1, vector<Lab>((size_t)n * KL));
    vector<vector<int>> cnt(S + 1, vector<int>(n, 0));
    auto push = [&](int h, const Lab& l) {
      int y = l.node, c = cnt[h][y];
      Lab* slot = &layer[h][(size_t)y * KL];
      if (c == KL && !shorter(l, slot[KL - 1])) return;
      int k = c < KL ? c++ : KL - 1;
      while (k > 0 && shorter(l, slot[k - 1])) slot[k] = slot[k - 1], k--;
      slot[k] = l;
      cnt[h][y] = c;
    };
    for (int y = 0; y < n; y++)
      if (usable[(size_t)s * n + y]) {
        Lab l;
        copy(&E[((size_t)s * n + y) * C], &E[((size_t)s * n + y) * C] + C, l.len);
        l.hops = 1, l.node = y, l.parent = -1;
        push(1, l);
      }
    // one destination node per job, so each job writes only its own labels; the
    // x, k order matches a sequential sweep, so ties break the same way
    vector<int> tails;  // nodes with labels in layer h, ascending
    for (int h = 1; h < S; h++) {
      tails.clear();
      for (int x = 0; x < n; x++)
        if (cnt[h][x] && x != e) tails.push_back(x);  // the destination only ends a route
      pool.run(n, [&](int y, int) {
        for (int x : tails) {
          size_t p = (size_t)x * n + y;
          if (!usable[p]) continue;
          for (int k = 0; k < cnt[h][x]; k++) {
            const Lab& from = layer[h][(size_t)x * KL + k];
            Lab l;
            for (int c = 0; c < C; c++) l.len[c] = from.len[c] + E[p * C + c];
            l.hops = h + 1, l.node = y, l.parent = x * KL + k;
            push(h + 1, l);
          }
        }
      });
    }
    // every label at the destination is a route; keep the KR shortest distinct ones
    vector<pair<Lab, int>> ends;
    for (int h = 1; h <= S; h++)
      for (int k = 0; k < cnt[h][e]; k++) ends.push_back({layer[h][(size_t)e * KL + k], h});
    sort(ends.begin(), ends.end(), [](auto& x, auto& y) { return shorter(x.first, y.first); });
    vector<Via> out;
    for (auto& [l, h] : ends) {
      Via r;
      int p = l.parent;
      for (int k = h - 1; k >= 1; k--) {
        int x = p / KL;
        r.push_back(x);
        p = layer[k][p].parent;
      }
      reverse(r.begin(), r.end());
      if (find(out.begin(), out.end(), r) == out.end()) out.push_back(r);
      if ((int)out.size() == KR) break;
    }
    return out;
  }

  // Best of route r applied in all slots (if valid everywhere) or in slot t0 alone,
  // among the ones that lower d's load on (t0, a0) and are lex-improving. Thread-safe.
  bool eval_route(int d, int t0, int a0, double here, const Via& r, Cand& out) const {
    if (r == routes[d][t0] || !valid(r, d, t0)) return false;
    if (on_arc(r, d, t0, a0) >= here - 1e-15) return false;
    thread_local vector<pair<int, long long>> cost;
    bool every = true;
    for (int t = 0; t < T && every; t++) every = valid(r, d, t);
    bool found = false;
    thread_local Cand c;  // reused: keeps its buffers' capacity across calls
    c.d = d, c.r = r;
    for (int mode = 0; mode < 2; mode++) {  // all slots first (no budget), then t0 alone
      if (mode == 0 && !every) continue;
      if (mode == 0) c.ts.resize(T), iota(c.ts.begin(), c.ts.end(), 0);
      else c.ts.assign(1, t0);
      if (!budget_ok(c, cost)) continue;
      build_delta(c);
      if (compare(c, nullptr) < 0 && (!found || compare(c, &out) < 0)) out = c, found = true;
    }
    return found;
  }

  // Evaluates routes in parallel and folds them into best in list order, keeping
  // a later route only if strictly better: the same pick as a sequential loop.
  void eval_all(int d, int t0, int a0, double here, const vector<Via>& rs, Cand& best, bool& found) {
    int W = THREADS;
    vector<Cand> wb(W);
    vector<int> wi(W, -1);
    pool.run((int)rs.size(), [&](int j, int w) {
      Cand c;
      if (!eval_route(d, t0, a0, here, rs[j], c)) return;
      // per worker: strictly better, or equal with a smaller index
      int cmp = wi[w] < 0 ? -1 : compare(c, &wb[w]);
      if (cmp < 0 || (cmp == 0 && j < wi[w])) wb[w] = std::move(c), wi[w] = j;
    });
    vector<int> order;
    for (int w = 0; w < W; w++)
      if (wi[w] >= 0) order.push_back(w);
    sort(order.begin(), order.end(), [&](int x, int y) { return wi[x] < wi[y]; });
    for (int w : order)
      if (!found || compare(wb[w], &best) < 0) best = wb[w], found = true;
  }

  // best lex-improving move for demand d that lowers its load on entry (t0, a0);
  // gen = use the route generator instead of the scan
  bool improve(int d, int t0, int a0, Cand& best, bool gen) {
    double here = on_arc(routes[d][t0], d, t0, a0);
    bool found = false;
    if (gen) {
      // routes of up to S segments from the closure shortest paths, which the scan cannot reach
      gen_calls++;
      eval_all(d, t0, a0, here, generate(d, t0, a0), best, found);
      gen_hits += found;
      return found;
    }
    // route lists are refilled in place: their Vias keep their buffers (a malloc per route otherwise)
    auto put = [](vector<Via>& v, size_t& m, initializer_list<int> r) {
      if (m == v.size()) v.emplace_back();
      v[m++].assign(r);
    };
    // 1) scan: direct and every single waypoint
    auto& rs = scan_rs;
    size_t m = 0;
    put(rs, m, {});
    for (int w = 0; w < n; w++)
      if (w != I.src[d] && w != I.dst[d]) put(rs, m, {w});
    rs.resize(m);
    eval_all(d, t0, a0, here, rs, best, found);
    // 2) pairs from the 4 single waypoints that load the anchor least
    if (!found && I.max_segments >= 3) {
      vector<pair<double, int>> firsts;
      for (size_t i = 1; i < rs.size(); i++)
        if (valid(rs[i], d, t0)) firsts.push_back({on_arc(rs[i], d, t0, a0), rs[i][0]});
      sort(firsts.begin(), firsts.end());
      auto& pairs = scan_pairs;
      m = 0;
      for (int k = 0; k < min<int>(4, firsts.size()); k++)
        for (int w = 0; w < n; w++)
          if (w != firsts[k].second && w != I.dst[d]) put(pairs, m, {firsts[k].second, w});
      pairs.resize(m);
      eval_all(d, t0, a0, here, pairs, best, found);
    }
    return found;
  }
  vector<Via> scan_rs, scan_pairs;  // improve()'s buffers (main thread only)

  void sorted_entries(vector<size_t>& ord) {
    ord.resize((size_t)T * A);
    iota(ord.begin(), ord.end(), 0);
    sort(ord.begin(), ord.end(), [&](size_t x, size_t y) { return util[x] != util[y] ? util[x] > util[y] : x < y; });
  }

  vector<double> vec() {
    vector<double> v(util);
    sort(v.rbegin(), v.rend());
    return v;
  }

  void report(const vector<double>& best, double el) {
    auto v = vec();
    if (best.empty()) {
      printf("[%7.1fs] top %.6f  (no published best for this instance)\n", el, v[0]);
      fflush(stdout);
      return;
    }
    int k = 0;
    // progress line only (lex/rank.py with the checker is the real verdict): the CSV
    // holds 6-decimal values, our sums may sit 1e-12 off them either way
    auto q = [](double x) { return llround(x * 1e6 - 0.4999); };
    while (k < (int)min(v.size(), best.size()) && q(v[k]) == q(best[k])) k++;
    printf("[%7.1fs] top %.6f  first diff vs best at load %d: %.6f vs %.6f\n", el, v[0], k + 1,
           k < (int)v.size() ? v[k] : 0, k < (int)best.size() ? best[k] : 0);
    fflush(stdout);
  }

  // Descend with single-demand moves until no entry in the first `depth` has an
  // improving move (a pass after clearing the stuck marks finds nothing), or time is up.
  long long descend(Clock::time_point t0, double limit, int depth, vector<char>& stuck) {
    vector<size_t> ord;
    long long moves = 0;
    bool reset = false;
    fill(stuck.begin(), stuck.end(), 0);
    while (since(t0) < limit) {
      sorted_entries(ord);
      bool moved = false;
      // walk `depth` unsettled entries from the frontier; settled ones cannot (or did not) improve
      for (int p = frontier(ord), q = 0; p < (int)ord.size() && q < depth && !moved && since(t0) < limit; p++) {
        size_t k = ord[p];
        if (util[k] <= 0) break;
        if (settled(k)) continue;
        int rank = q++;  // position among unsettled entries; rank 0 is the frontier
        if (stuck[k]) continue;
        int t = (int)(k / A), a = (int)(k % A);
        auto L = on[k];
        sort(L.begin(), L.end(), [](auto& x, auto& y) { return x.second > y.second; });
        // the cheap scan on every demand first; the generator (expensive, rarely
        // useful) only when the scan fails for all of them
        Cand c;
        // generator only near the top: on all `depth` entries one pass took minutes on setX-07 and no kick ever ran
        for (int gen = 0; gen < (rank < gen_depth ? 2 : 1) && !moved; gen++)
          for (int i = 0; i < (int)L.size() && (!gen || i < gen_demands); i++)
            if (improve(L[i].first, t, a, c, gen)) {
              apply(c);
              moved = true, moves++;
              break;
            }
        // the MIP only on the first pass over a local optimum: the confirming pass would repeat it
        bool proved = !cpx;
        if (!moved && !reset && cpx && rank < mip_depth) {
          if (mip(ord, p)) moved = true, moves++;
          else proved = true;
        }
        if (!moved) {
          stuck[k] = 1;
          if (proved) proven[k] = util[k];
        }
      }
      if (moved) {
        reset = false;
        continue;
      }
      if (reset) break;
      fill(stuck.begin(), stuck.end(), 0);
      reset = true;
    }
    return moves;
  }

  // Put demand d on routes nw (one route per slot), keeping spent exact. No budget check.
  void restore(int d, const vector<Via>& nw) {
    int s = I.src[d], e = I.dst[d];
    for (int t = 1; t < T; t++) spent[t] -= change(routes[d][t - 1], routes[d][t], s, e);
    for (int t = 0; t < T; t++)
      if (routes[d][t] != nw[t]) place(d, t, -1), routes[d][t] = nw[t], place(d, t, +1);
    for (int t = 1; t < T; t++) spent[t] += change(routes[d][t - 1], routes[d][t], s, e);
  }

  // MIP search on a stuck entry: no single move helps, so choose new routes for
  // many demands at once. Demands: those on the entry and on its neighbours in our
  // own worst-first order, plus some that hold budget (routed differently across
  // slots). Menu per demand: every direct and one-waypoint route, in all slots or
  // in one slot where it is hot (budget left to the MIP), plus "one of its current
  // routes in every slot". Cutting the menu to the best routes by their own lex
  // effect lost the joint moves (setA-19 stalled at load 5). A binary
  // x picks at most one menu item per demand; loads are linear in x (contributions
  // add), and so is the budget. With g0 the anchor's 6-decimal level, the MIP asks:
  //   entries above level g0 stay in their 6-decimal cell or drop,
  //   entries below g0 stay below it,
  //   fewer of the entries at g0 stay at g0 (binary y marks those that do),
  // which together make the touched entries, hence the whole vector, lex-smaller.
  // Rows are in micro-units so CPLEX tolerances sit far below the 1e-6 grid; the
  // exact lex check after applying decides.
  CPXENVptr cpx = nullptr;
  // 60 demands, not 150: models 2-3x smaller solve 2-3x more often in the same time and
  // found more moves (setX-04, 10 min: score 8 -> 10); 30 was too narrow
  int mip_depth = 30, mip_demands = 60, mip_holders = 20;
  // CPLEX's presolve alone takes 2-5 s on these 100-230k column models (setX-04): a 2 s limit
  // stopped every solve on the contested entries before it started
  double mip_limit = 10;
  long long mip_calls = 0, mip_hits = 0;
  double mip_secs = 0;

  void mip_open() {
    int st = 0;
    cpx = CPXopenCPLEX(&st);
    if (!cpx) throw runtime_error("CPLEX: cannot open environment");
    CPXsetintparam(cpx, CPXPARAM_ScreenOutput, CPX_OFF);
    CPXsetintparam(cpx, CPXPARAM_Threads, THREADS);
    CPXsetdblparam(cpx, CPXPARAM_TimeLimit, mip_limit);
    CPXsetdblparam(cpx, CPXPARAM_Simplex_Tolerances_Feasibility, 1e-9);
    CPXsetdblparam(cpx, CPXPARAM_MIP_Tolerances_Integrality, 0);
  }
  ~Lex() {
    if (cpx) CPXcloseCPLEX(&cpx);
  }

  bool mip(const vector<size_t>& ord, int p) {
    auto start = Clock::now();
    mip_calls++;
    size_t k0 = ord[p];
    // demands, each with the slots where it is on a chosen entry
    vector<int> S, where(D, -1);
    vector<vector<int>> hot;
    int cap = mip_demands;
    auto take = [&](size_t k) {
      auto L = on[k];
      sort(L.begin(), L.end(), [](auto& x, auto& y) { return x.second > y.second; });
      int t = (int)(k / A);
      for (auto [d, x] : L) {
        if (where[d] < 0) {
          if ((int)S.size() >= cap) break;
          where[d] = (int)S.size(), S.push_back(d), hot.push_back({});
        }
        auto& ts = hot[where[d]];
        if (find(ts.begin(), ts.end(), t) == ts.end()) ts.push_back(t);
      }
    };
    // LNS: k0's 20 biggest demands, then a random sample of the demands on the entries around it
    cap = lns ? 20 : mip_demands;
    take(k0);
    cap = mip_demands;
    if (!lns)
      for (int q = max(0, p - 4); q < min<int>(ord.size(), p + 5); q++)
        if (q != p && util[ord[q]] > 0) take(ord[q]);
    if (lns) {
      // blocking entries: those that a one-waypoint reroute (in k0's slot) of one of k0's 5
      // biggest demands lowering k0 would lift into a cell at or above k0's and above their own;
      // their demands are the ones that must move with it. Picked at random, weighted by how often they block.
      auto lvl = [](double u) { return llround(trunc6(u) * 1e6); };
      long long g0 = lvl(util[k0]);
      int t0 = (int)(k0 / A);
      auto L0 = on[k0];
      sort(L0.begin(), L0.end(), [](auto& x, auto& y) { return x.second > y.second; });
      int nd = min<int>(5, L0.size());
      vector<vector<size_t>> blk((size_t)nd * n);
      pool.run(nd * n, [&](int j, int) {
        int d = L0[j / n].first, w = j % n;
        if (w == I.src[d] || w == I.dst[d] || !valid({w}, d, t0) || routes[d][t0] == Via{w}) return;
        Cand c;
        c.d = d, c.r = {w}, c.ts = {t0};
        build_delta(c);
        bool lowers = false;
        for (auto& [k, v] : c.delta) lowers |= k == k0 && v < util[k0];
        if (!lowers) return;
        for (auto& [k, v] : c.delta)
          if (k != k0 && lvl(v) >= g0 && lvl(v) > lvl(util[k])) blk[j].push_back(k);
      });
      unordered_map<size_t, int> times;
      for (auto& b : blk)
        for (size_t k : b) times[k]++;
      vector<pair<double, size_t>> pick;  // (random key weighted by count, entry): Efraimidis-Spirakis
      for (auto [k, c] : times) pick.push_back({-log(uniform_real_distribution<double>(1e-12, 1)(lrng)) / c, k});
      sort(pick.begin(), pick.end());
      vector<pair<int, int>> nb;  // (demand, slot)
      for (auto [key, k] : pick) {
        auto Lk = on[k];
        shuffle(Lk.begin(), Lk.end(), lrng);
        for (auto [d, x] : Lk) nb.push_back({d, (int)(k / A)});
      }
      // then a random sample of the demands on the entries around k0
      vector<pair<int, int>> near;
      for (int q = max(0, p - 10); q < min<int>(ord.size(), p + 11); q++)
        if (util[ord[q]] > 0)
          for (auto [d, x] : on[ord[q]]) near.push_back({d, (int)(ord[q] / A)});
      shuffle(near.begin(), near.end(), lrng);
      nb.insert(nb.end(), near.begin(), near.end());
      for (auto [d, t] : nb) {
        if (where[d] < 0) {
          if ((int)S.size() >= cap) continue;
          where[d] = (int)S.size(), S.push_back(d), hot.push_back({});
        }
        auto& ts = hot[where[d]];
        if (find(ts.begin(), ts.end(), t) == ts.end()) ts.push_back(t);
      }
    }
    vector<int> all(T);
    iota(all.begin(), all.end(), 0);
    auto split = [&](int d) {
      for (int t = 1; t < T; t++)
        if (routes[d][t] != routes[d][0]) return true;
      return false;
    };
    // one of d's current routes in every slot (gives budget back)
    auto unsplit = [&](int d, vector<Cand>& out) {
      vector<Via> seen;
      for (int t = 0; t < T; t++) {
        const Via& r = routes[d][t];
        if (find(seen.begin(), seen.end(), r) != seen.end()) continue;
        seen.push_back(r);
        bool every = true;
        for (int u = 0; u < T && every; u++) every = valid(r, d, u);
        if (!every) continue;
        Cand c;
        c.d = d, c.r = r, c.ts = all;
        build_delta(c);
        out.push_back(std::move(c));
      }
    };
    vector<Cand> cands;
    vector<int> group;  // index of the cand's demand in the "at most one" rows
    int groups = 0;
    for (size_t i = 0; i < S.size(); i++) {
      int d = S[i];
      vector<Via> rs{{}};
      for (int w = 0; w < n; w++)
        if (w != I.src[d] && w != I.dst[d]) rs.push_back({w});
      vector<vector<Cand>> got(rs.size());
      pool.run((int)rs.size(), [&](int j, int) {
        const Via& r = rs[j];
        bool every = true;
        for (int t = 0; t < T && every; t++) every = valid(r, d, t);
        auto make = [&](const vector<int>& ts) {
          bool same = true;
          for (int t : ts) same = same && routes[d][t] == r;
          if (same) return;
          Cand c;
          c.d = d, c.r = r, c.ts = ts;
          build_delta(c);
          got[j].push_back(std::move(c));
        };
        if (every) make(all);
        if (T > 1)
          for (int t : hot[i])
            if (valid(r, d, t)) make({t});
      });
      vector<Cand> menu;
      for (auto& g : got)
        for (auto& c : g) menu.push_back(std::move(c));
      if (split(d)) unsplit(d, menu);
      for (auto& c : menu) cands.push_back(std::move(c)), group.push_back(groups);
      groups++;
    }
    for (int d = 0, h = 0; d < D && h < mip_holders && T > 1; d++)
      if (where[d] < 0 && split(d)) {
        vector<Cand> menu;
        unsplit(d, menu);
        for (auto& c : menu) cands.push_back(std::move(c)), group.push_back(groups);
        groups++, h++;
      }
    int X = (int)cands.size();
    if (X == 0) return mip_secs += since(start), false;

    // rows: CSR with sense 'L'
    vector<int> beg, ind;
    vector<double> val, rhs;
    auto row = [&](double r) { beg.push_back((int)ind.size()), rhs.push_back(r); };
    auto nz = [&](int col, double v) { ind.push_back(col), val.push_back(v); };
    for (int g = 0, j = 0; g < groups; g++) {
      row(1);
      for (; j < X && group[j] == g; j++) nz(j, 1);
    }
    vector<vector<pair<int, long long>>> dc(T);
    vector<pair<int, long long>> cost;
    for (int j = 0; j < X; j++) {
      budget_delta(cands[j], cost);
      for (auto [t, v] : cost) dc[t].push_back({j, v});
    }
    for (int t = 1; t < T; t++)
      if (!dc[t].empty()) {
        row((double)(I.budget[t] - spent[t]));
        for (auto [j, v] : dc[t]) nz(j, (double)v);
      }
    // (entry, cand, change in micro-units) by entry, then cand: a counting sort on the
    // entry, cands being visited in order (each lists an entry once); sort() took most of the MIP's time
    vector<size_t> at((size_t)T * A + 1, 0);
    for (auto& c : cands)
      for (auto& kv : c.delta) at[kv.first + 1]++;
    partial_sum(at.begin(), at.end(), at.begin());
    vector<tuple<size_t, int, double>> trip(at.back());
    for (int j = 0; j < X; j++)
      for (auto [k, v] : cands[j].delta) trip[at[k]++] = {k, j, (v - util[k]) * 1e6};
    auto level = [](double u) { return llround(trunc6(u) * 1e6); };
    long long G0 = level(util[k0]);
    vector<double> ycol_M;  // big-M of each y column (after the x columns)
    for (size_t i = 0; i < trip.size();) {
      size_t k = get<0>(trip[i]), e = i;
      double pos = 0;
      while (e < trip.size() && get<0>(trip[e]) == k) pos += max(0.0, get<2>(trip[e])), e++;
      double U = util[k] * 1e6;
      long long gk = level(util[k]);
      // the -1e-3 margins match trunc6's bias: a value counts in cell g from g + 1e-3
      double cap = gk > G0 ? gk + 1 - 2e-3 : G0 - 1e-3;
      // a value exactly on the 6-decimal grid counts in the cell below (trunc6's bias), so its
      // cap would sit 2e-3 under it and the current solution break its own row: every warm
      // start was infeasible. Letting an entry keep its value is lex-safe (same cell).
      if (gk != G0) cap = max(cap, U);
      if (gk != G0 && U + pos <= cap) {
        i = e;
        continue;  // cannot break its cap
      }
      if (gk == G0) {
        // stays in the anchor's cell (like the entries above) ...
        double top = max(G0 + 1 - 2e-3, U);
        row(top - U);
        for (size_t q = i; q < e; q++) nz(get<1>(trip[q]), get<2>(trip[q]));
        // ... and below it unless y = 1
        row(cap - U);
        for (; i < e; i++) nz(get<1>(trip[i]), get<2>(trip[i]));
        nz(X + (int)ycol_M.size(), -(top - cap));
        ycol_M.push_back(top - cap);
        continue;
      }
      row(cap - U);
      for (; i < e; i++) nz(get<1>(trip[i]), get<2>(trip[i]));
    }
    int Y = (int)ycol_M.size();
    if (Y == 0) return mip_secs += since(start), false;
    row(Y - 1);  // fewer entries at the anchor's level
    for (int y = 0; y < Y; y++) nz(X + y, 1);

    int st = 0;
    CPXLPptr lp = CPXcreateprob(cpx, &st, "frontier");
    vector<double> obj(X + Y), lb(X + Y, 0), ub(X + Y, 1);
    vector<char> ctype(X + Y, 'B');
    for (int j = 0; j < X; j++) obj[j] = 1e-3;  // prefer moving few demands
    for (int y = 0; y < Y; y++) obj[X + y] = 1;
    CPXnewcols(cpx, lp, X + Y, obj.data(), lb.data(), ub.data(), ctype.data(), nullptr);
    vector<char> sense(rhs.size(), 'L');
    CPXaddrows(cpx, lp, 0, (int)rhs.size(), (int)ind.size(), rhs.data(), sense.data(), beg.data(), ind.data(),
               val.data(), nullptr, nullptr);
    vector<double> x(X + Y, 0);
    bool sol = CPXmipopt(cpx, lp) == 0 && CPXgetx(cpx, lp, x.data(), 0, X + Y - 1) == 0;
    CPXfreeprob(cpx, &lp);
    bool better = false;
    if (sol) {
      vector<double> before = vec();
      vector<pair<int, vector<Via>>> old;
      for (int j = 0; j < X; j++)
        if (x[j] > 0.5) {
          int d = cands[j].d;
          vector<Via> nw = routes[d];
          for (int t : cands[j].ts) nw[t] = cands[j].r;
          old.push_back({d, routes[d]});
          restore(d, nw);
        }
      bool ok = !old.empty();
      for (int t = 1; t < T && ok; t++) ok = spent[t] <= I.budget[t];
      better = ok && lexcmp(vec(), before) < 0;
      if (!better)
        for (auto it = old.rbegin(); it != old.rend(); ++it) restore(it->first, it->second);
    }
    mip_hits += better;
    mip_secs += since(start);
    return better;
  }

  // Kick: re-route `kick` demands that load the hottest entries onto random routes
  // (one or two random waypoints), ignoring the objective. A route goes into all
  // slots when it is valid in all of them, else into the entry's slot if the budget allows.
  void perturb(int kick, int hot, mt19937_64& rng) {
    vector<size_t> ord;
    sorted_entries(ord);
    int p0 = frontier(ord);  // kicking settled entries only gets them repaired back
    if (p0 >= (int)ord.size()) return;
    int top = min<int>(hot, (int)ord.size() - p0);
    vector<int> all(T);
    iota(all.begin(), all.end(), 0);
    vector<pair<int, long long>> cost;
    for (int done = 0, tries = 0; done < kick && tries < 50 * kick; tries++) {
      size_t k = ord[p0 + rng() % top];
      if (on[k].empty()) continue;
      int d = on[k][rng() % on[k].size()].first, t = (int)(k / A);
      Via r;
      int len = 1 + (int)(rng() % min(2, max(1, I.max_segments - 1)));
      for (int i = 0; i < len; i++) r.push_back((int)(rng() % n));
      Cand c;
      c.d = d, c.r = r;
      bool every = true;
      for (int u = 0; u < T && every; u++) every = valid(r, d, u);
      c.ts = every ? all : vector<int>{t};
      if (!valid(r, d, t) || r == routes[d][t] || !budget_ok(c, cost)) continue;
      apply(c);
      done++;
    }
  }

  // Budget reset: put every split demand on one of its routes in all slots (the
  // most used one that is valid everywhere), freeing its budget. Splits taken early
  // in the descent for low entries hold the budget a hot entry later needs, and no
  // single move gives it back (setX-07: load 5 went 0.079529 -> 0.077740 after a reset).
  void unsplit_all() {
    for (int d = 0; d < D; d++) {
      const Via* pick = nullptr;
      int most = 0;
      for (int t = 0; t < T; t++) {
        const Via& r = routes[d][t];
        int c = (int)count(routes[d].begin(), routes[d].end(), r);
        if (c == T) break;  // not split
        bool every = true;
        for (int u = 0; u < T && every; u++) every = valid(r, d, u);
        if (every && c > most) pick = &r, most = c;
      }
      if (pick) restore(d, vector<Via>(T, *pick));
    }
    fill(proven.begin(), proven.end(), -1);  // budget is free again: old proofs no longer hold
  }

  // Iterated local search with late acceptance. Kick from the current solution and
  // descend; accept the new local optimum if it is no worse (lex) than the current
  // one or than the current one of `late` kicks ago, else go back to the current.
  // The best solution is kept apart. late = 1 accepts only no-worse optima (plain
  // ILS); a longer history lets the search walk through worse optima for a while.
  void run(double limit, int depth, const vector<double>& best, const string& out, int kick, uint64_t seed) {
    auto t0 = Clock::now();
    mt19937_64 rng(seed);
    vector<char> stuck((size_t)T * A, 0);
    long long moves = descend(t0, limit * first_share, depth, stuck), kicks = 0, wins = 0, worse = 0;
    vector<vector<Via>> keep = routes, cur = routes;
    vector<double> kept = vec(), curv = kept;
    vector<vector<double>> hist(max(1, late), curv);
    report(best, since(t0));
    double last = since(t0);
    write(routes, out);
    double klimit = limit * (1 - lns_share);
    lrng.seed(seed * 7919 + 1);
    while (since(t0) < klimit) {
      // reset on its own, first kick included: a random kick after it spends the freed budget again
      if (reset_every > 0 && kicks % reset_every == 0) unsplit_all();
      else perturb(kick, 30, rng);
      moves += descend(t0, klimit, depth, stuck);
      auto now = vec();
      auto& old = hist[kicks % hist.size()];
      kicks++;
      if (lexcmp(now, curv) <= 0 || lexcmp(now, old) <= 0) {
        worse += lexcmp(now, curv) > 0;
        cur = routes, curv = now;
        if (lexcmp(now, kept) < 0) keep = routes, kept = now, wins++, write(routes, out);
      } else {
        set_all(cur);  // back to the current solution before the next kick
      }
      old = curv;
      if (since(t0) - last > 10) {
        last = since(t0);
        vector<size_t> ord;
        sorted_entries(ord);
        printf("kicks %lld, improving %lld, accepted worse %lld, frontier #%d  ", kicks, wins, worse, frontier(ord) + 1);
        report(best, last);
      }
    }
    if (lexcmp(vec(), kept) != 0) set_all(keep);
    while (since(t0) < limit) {
      vector<size_t> ord;
      sorted_entries(ord);
      // round-robin over the entries above the frontier that the MIP proved stuck
      vector<int> P;
      for (int q = 0, f = frontier(ord); q < f; q++)
        if (util[ord[q]] > LB[ord[q]] + 1e-9) P.push_back(q);
      if (P.empty()) break;
      int p = P[lns_calls % P.size()];
      lns = true, lns_calls++;
      bool hit = mip(ord, p);
      lns = false;
      if (!hit) continue;
      lns_hits++, moves++;
      moves += descend(t0, min(limit, since(t0) + 30), depth, stuck);  // repair around the move, briefly
      keep = routes, kept = vec(), write(routes, out);
      printf("lns hit at #%d  ", p + 1);
      report(best, since(t0));
    }
    printf("lns: %lld hits in %lld solves\n", lns_hits, lns_calls);
    printf("moves %lld (%lld by the MIP in %lld solves, %.1fs), kicks %lld (%lld improved the best, %lld worse accepted), generator found %lld moves in %lld runs\n",
           moves, mip_hits, mip_calls, mip_secs, kicks, wins, worse, gen_hits.load(), gen_calls.load());
    report(best, since(t0));
  }

  vector<vector<Via>> transpose() const { return routes; }

  void self_check() {
    vector<double> u((size_t)T * A, 0);
    vector<pair<int, double>> c;
    for (int d = 0; d < D; d++)
      for (int t = 0; t < T; t++) {
        if (!valid(routes[d][t], d, t) || (int)routes[d][t].size() + 1 > I.max_segments) throw runtime_error("self-check: route");
        contrib(routes[d][t], d, t, c);
        for (auto [a, x] : c) u[(size_t)t * A + a] += x;
      }
    for (size_t k = 0; k < u.size(); k++)
      if (fabs(u[k] - util[k]) > 1e-9) throw runtime_error("self-check: util drift");
    for (int t = 1; t < T; t++) {
      long long s = 0;
      for (int d = 0; d < D; d++) s += change(routes[d][t - 1], routes[d][t], I.src[d], I.dst[d]);
      if (s != spent[t] || s > I.budget[t]) throw runtime_error("self-check: budget");
    }
  }
};

static vector<vector<Via>> read_routes(const string& path, int D, int T) {
  vector<vector<Via>> r(D, vector<Via>(T));
  J j = read_json(path);
  for (auto& e : j["srpaths"].arr) {
    Via w;
    for (auto& x : e["w"].arr) w.push_back(x.i());
    r[e["d"].i()][e["t"].i()] = w;
  }
  return r;
}

static vector<double> read_best(const string& csv, const string& name) {
  ifstream f(csv);
  string line;
  while (getline(f, line)) {
    if (line.rfind(name + ",", 0) != 0) continue;
    vector<double> v;
    stringstream ss(line);
    string cell;
    getline(ss, cell, ','), getline(ss, cell, ',');
    while (getline(ss, cell, ','))
      if (!cell.empty()) v.push_back(stod(cell));
    return v;
  }
  return {};
}

int main(int argc, char** argv) {
  double limit = 600;
  int depth = 400, kick = 5, gen_demands = 3, gen_depth = 30, reset_every = 5;
  double first_share = 0.35, lns_share = 0.3;
  int late = 10, mip_depth = 30;
  double mip_limit = 10;
  uint64_t seed = 1;
  string init, out = "lex/out/solution-srpaths.json", csv, base;
  for (int i = 1; i < argc; i++) {
    string a = argv[i];
    auto next = [&]() -> string { return argv[++i]; };
    if (a == "-t") limit = stod(next());
    else if (a == "-i") init = next();
    else if (a == "-o") out = next();
    else if (a == "-b") csv = next();
    else if (a == "-p") depth = stoi(next());
    else if (a == "-k") kick = stoi(next());
    else if (a == "-g") gen_demands = stoi(next());
    else if (a == "-G") gen_depth = stoi(next());
    else if (a == "-U") reset_every = stoi(next());
    else if (a == "-F") first_share = stod(next());
    else if (a == "-N") lns_share = stod(next());
    else if (a == "-m") mip_depth = stoi(next());
    else if (a == "-M") mip_limit = stod(next());
    else if (a == "-L") late = stoi(next());
    else if (a == "-s") seed = stoull(next());
    else if (a == "-j") THREADS = stoi(next());
    else base = a;
  }
  auto t0 = Clock::now();
  Instance I = load(base);
  Lex L(I);
  L.gen_demands = gen_demands;
  L.gen_depth = gen_depth;
  L.reset_every = reset_every;
  L.first_share = first_share, L.lns_share = lns_share;
  L.mip_depth = mip_depth;
  L.mip_limit = mip_limit;
  if (mip_depth > 0) L.mip_open();
  L.late = late;
  printf("flows ready in %.1fs\n", since(t0));
  L.set_all(init.empty() ? vector<vector<Via>>{} : read_routes(init, I.D, I.T));
  // published bests: sprint results hold set A, qualification results hold set X
  // under setA-XX row names; other sets have none (progress line then shows our values only)
  string name = filesystem::path(base).filename().string(), row = name;
  if (csv.empty() && name.rfind("setA-", 0) == 0) csv = "results/sprint/loads_vector.csv";
  if (name.rfind("setX-", 0) == 0) {
    if (csv.empty()) csv = "results/qualification/loads_vector.csv";
    row = "setA-" + name.substr(5);
  }
  auto best = csv.empty() ? vector<double>{} : read_best(csv, row);
  {
    vector<size_t> ord;
    L.sorted_entries(ord);
    int f = L.frontier(ord);
    printf("frontier #%d: the %d worst entries are at their cut-arc lower bound\n", f + 1, f);
  }
  L.report(best, 0);
  L.run(limit, depth, best, out, kick, seed);
  L.self_check();
  write(L.routes, out);
  printf("wrote %s\n", out.c_str());
}
