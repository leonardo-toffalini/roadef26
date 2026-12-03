"""ls_closure.py made fast on the wall clock. Same local search, same moves.

Profiling ls_closure showed the search itself is the small part: setup
dominates. Every trick here is for seconds, not big-O.

Unit flows
- Many destinations share one block-diagonal sparse matrix (about ROWS rows),
  so scipy runs one matmul per batch instead of one per destination. The
  powers of the step matrix are summed once at the end, not after every step.
- The table is destination-major (pair v * n + u). Blocks come out already in
  order, so the 9M-entry argsort of ls.unit_flows is gone.
- A failure changes only the pairs whose no-failure flow crosses a downed arc.
  Only those pairs are recomputed. Every other pair points at the shared
  no-failure entries, and slots with the same failure set share one table.
- For those pairs, distances are repaired with one small dijkstra over just
  the changed pairs, instead of a full dijkstra per failure set. Arcs on a
  shortest path are patched only where they leave a repaired node.
- With at most one waypoint, only rows from demand sources and columns into
  demand sinks can be used, so only those pairs are built when that saves
  enough (ALL_ROWS).
- Threads instead of processes: scipy's sparse matmul drops the GIL, and
  nothing gets pickled between processes. Dijkstra holds the GIL, so it runs
  inside the jobs, where it overlaps other threads' matmuls.

Search
- Contributions are sparse per demand, not a slots x demands x arcs array
  (6.6 GB on setC-01). A hot arc finds its demands through an arc index built
  once, plus a small dict for the demands that moved since.
- All slots of a candidate are scored in one vectorized pass.
- Per slot, the max, the sum of load^16, the link prices and the hottest arcs
  are cached. After a move only the touched slots and arcs are refreshed:
  arcs that did not change could not climb into the top K. The max with one
  demand removed comes from the cached hottest arcs.
- The initial direct routes are gathered in one vectorized call.

Ties are broken differently from ls_closure: equal loads are visited by
index, and float summation order decides between equal-cost waypoints. So
the search can take a different path to a different local optimum. With
ls_closure's visiting order forced, setB-01 makes the same 91 moves.
"""

import os
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import dijkstra

from ls import DATA, EPS, HOT, PER_ARC, TIME_LIMIT, change, load, pow16, soft, write
from ls_closure import (  # noqa: F401  INSTANCES_* are for the toggle below
    INSTANCES_A,
    INSTANCES_B,
    INSTANCES_C,
    INSTANCES_X,
    MAX_PATH_LENGTH,
    _price,
)

# INSTANCES = INSTANCES_A + INSTANCES_B  # + INSTANCES_C + INSTANCES_X
INSTANCES = INSTANCES_X

OUT = Path(__file__).resolve().parents[1] / "out" / "ls_closure_optimized"
# rows per block-diagonal matmul, and at most this many destinations in one
ROWS = 65536
MAX_DESTS = 512
# 4 threads were ~2.5x faster than 1 on setC-01, and 8 were no faster
THREADS = min(4, os.cpu_count() or 1)
# one waypoint only uses pairs from a source or into a sink. If those are
# less than this share of all pairs, build only them. Otherwise build every
# pair, so failures can repair distances instead of rerunning dijkstra.
ALL_ROWS = 0.75
# hottest arcs cached per slot
TOP = 64
# first waypoints extended to two-waypoint routes once no single one helps
PAIR_FIRST = 4
# most demands rerouted at random when the search restarts from its best
KICK = 5


def _graph(n, fr, to, met, alive):
    """Alive arcs as a dijkstra graph, keeping the cheapest of parallel arcs
    (csr would sum them)."""
    order = alive[np.lexsort((met[alive], to[alive], fr[alive]))]
    _, first = np.unique(fr[order] * n + to[order], return_index=True)
    keep = order[first]
    return sp.csr_matrix((met[keep], (fr[keep], to[keep])), shape=(n, n))


def _on(a, b, met, alive):
    """Whether an arc of metric met, from a node at distance a to one at
    distance b from the destination, is alive and on a shortest path."""
    # summed metrics miss equality by a few ulps on longer paths. Keep it far below
    # the smallest metric: 1e-8 reached 9 on setX-05 (metrics 1..2e8), so short
    # arcs both ways passed as shortest-path arcs and ECMP looped forever.
    tol = 1e-12 * np.maximum(1.0, a)
    with np.errstate(invalid="ignore"):
        return alive & np.isfinite(b) & (np.abs(a - met - b) <= tol)


def _block(n, fr, to, cap, on, dests, rows):
    """ECMP unit flows of pairs (rows[j], dests[j]), where on[:, j] marks the
    arcs on a shortest path to dests[j]. Returns (pair, entries per pair, arc,
    value) chunks. Pairs are v * n + u, increasing, and values are divided by
    capacity."""
    # batches of about ROWS rows: big enough that scipy's per-call overhead
    # stops mattering, small enough that the matmuls stay in cache
    cuts, acc = [0], 0
    for j, r in enumerate(rows):
        if j > cuts[-1] and (acc + len(r) > ROWS or j - cuts[-1] >= MAX_DESTS):
            cuts.append(j)
            acc = 0
        acc += len(r)
    cuts.append(len(rows))
    out = []
    for lo, hi in zip(cuts, cuts[1:]):
        src = rows[lo:hi]
        size = len(src) * n
        start = np.concatenate([j * n + r for j, r in enumerate(src)])
        if start.size == 0:
            continue
        jj, e = np.nonzero(on[:, lo:hi].T)
        node = jj * n + fr[e]
        # ECMP splits evenly over the next hops toward the destination
        w = 1.0 / np.bincount(node, minlength=size)[node]
        step = sp.csr_matrix((w, (node, jj * n + to[e])), shape=(size, size))
        m = start.size
        power = sp.csr_matrix((np.ones(m), start, np.arange(m + 1)), shape=(m, size))
        # at[r, x]: share of row r's flow passing x, summed over hop counts.
        # the shortest-path graph is acyclic, so the powers reach zero.
        rr, cc, vv = [np.arange(m)], [start], [np.ones(m)]
        while (power := power @ step).nnz:
            part = power.tocoo()
            rr.append(part.row)
            cc.append(part.col)
            vv.append(part.data)
        at = sp.csr_matrix(
            (np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))),
            shape=(m, size),
        )
        flow = at @ sp.csr_matrix((w, (node, np.arange(e.size))), (size, e.size))
        arc = e[flow.indices]
        out.append(
            (
                np.repeat(dests[lo:hi], [len(r) for r in src]) * n
                + np.concatenate(src),
                np.diff(flow.indptr).astype(np.int32),
                arc.astype(np.int32),
                flow.data / cap[arc],
            )
        )
    return out


def _repair(n, graph, dist0, pairs):
    """Distance of each pair (v * n + x, sorted) after a failure, given that
    every other pair keeps its no-failure distance dist0[x, v].

    A pair whose flow avoids the downed arcs keeps a shortest path, so it
    keeps its distance. The changed pairs are then solved together by one
    dijkstra on a graph of only those pairs. Edges leaving the set start from
    a super source, weighted with the known distance beyond them.
    """
    m = pairs.size
    v, x = np.divmod(pairs, n)
    deg = np.diff(graph.indptr)[x]
    owner = np.repeat(np.arange(m), deg)
    offs = np.cumsum(deg) - deg
    pos = np.repeat(graph.indptr[x] - offs, deg) + np.arange(int(deg.sum()))
    y, w = graph.indices[pos], graph.data[pos]
    q = v[owner] * n + y
    j = np.minimum(np.searchsorted(pairs, q), m - 1)
    inside = pairs[j] == q
    seed = np.full(m, np.inf)
    out = ~inside
    np.minimum.at(seed, owner[out], w[out] + dist0[y[out], v[owner[out]]])
    start = np.flatnonzero(np.isfinite(seed))
    # node m is the super source. edges point from y to x, toward the source.
    g = sp.csr_matrix(
        (
            np.concatenate((seed[start], w[inside])),
            (
                np.concatenate((np.full(start.size, m), j[inside])),
                np.concatenate((start, owner[inside])),
            ),
        ),
        shape=(m + 1, m + 1),
    )
    return dijkstra(g, indices=m)[:m]


def _chunks(sizes, pieces):
    """range(len(sizes)) cut into about `pieces` runs of equal total size."""
    cum = np.cumsum(sizes)
    cuts = np.searchsorted(cum, cum[-1] * np.arange(1, pieces) / pieces, "right")
    return [c for c in np.split(np.arange(len(sizes)), cuts) if c.size]


def build_flows(n, links, groups, sources, sinks, all_rows=False):
    """Unit flow tables of each failure group, sharing the pairs a failure
    does not touch.

    groups[0] must be the empty set. The entries of pair p = v * n + u in
    group g are cols/vals[lo[g, p] : lo[g, p] + ln[g, p]], and reach[g, u, v]
    says whether u reaches v. Every pair with u in sources or v in sinks is
    built, and all pairs when all_rows or when that is most of them.
    """
    fr = np.array([link["from"] for link in links])
    to = np.array([link["to"] for link in links])
    met = np.array([link["metric"] for link in links], float)
    cap = np.array([link["capacity"] for link in links], float)
    index = {link["id"]: i for i, link in enumerate(links)}
    arcs = np.arange(len(links))
    every = np.arange(n)
    srcs, snks = np.unique(sources), np.unique(sinks)
    share = (srcs.size * n + n * snks.size - srcs.size * snks.size) / n**2
    full = np.full(n, all_rows or share >= ALL_ROWS)
    full[snks] = True
    # arcs leaving each node: out_arc[out_ptr[x] : out_ptr[x + 1]]
    out_arc = np.argsort(fr, kind="stable")
    out_ptr = np.searchsorted(fr[out_arc], np.arange(n + 1))
    # dist0[u, v]: distance from u to v with no failure, filled by the base
    # jobs so their dijkstra (which holds the GIL) overlaps other jobs' matmuls
    dist0 = np.empty((n, n))
    rev0 = _graph(n, to, fr, met, arcs)
    # on0[e, v]: arc e is on a shortest path to v with no failure
    on0 = np.empty((len(links), n), bool)

    def job(spec):
        alive, dests, rows, how = spec
        if how is None:
            # dijkstra on the reversed graph gives distances to dests
            dist = np.ascontiguousarray(dijkstra(rev0, indices=dests).T)
            dist0[:, dests] = dist
            on = on0[:, dests] = _on(dist[fr], dist[to], met[:, None], alive[:, None])
        elif isinstance(how, tuple):
            # repaired distances over the no-failure ones. Only arcs leaving a
            # repaired node can change whether they are on a shortest path.
            u, j, d = how
            dist = dist0[:, dests]
            dist[u, j] = d
            on = on0[:, dests]
            flat, _ = _flat(out_ptr[u], out_ptr[u + 1] - out_ptr[u])
            e = out_arc[flat]
            jj = np.repeat(j, out_ptr[u + 1] - out_ptr[u])
            on[e, jj] = _on(dist[fr[e], jj], dist[to[e], jj], met[e], alive[e])
        else:
            dist = np.ascontiguousarray(dijkstra(how, indices=dests).T)
            on = _on(dist[fr], dist[to], met[:, None], alive[:, None])
        parts = _block(n, fr, to, cap, on, dests, rows)
        sizes = [len(r) for r in rows]
        fin = np.isfinite(
            dist[np.concatenate(rows), np.repeat(np.arange(len(rows)), sizes)]
        )
        return parts, fin

    def pieces(total):
        return int(np.clip(np.ceil(total / ROWS), 1, THREADS * 4))

    def prepare(dn):
        """Jobs that rebuild the pairs failure set dn changes."""
        alive = np.ones(len(links), bool)
        alive[[index[i] for i in dn]] = False
        # a pair changes only if its no-failure flow crosses a downed arc
        hit = np.searchsorted(start0, np.flatnonzero(~alive[col0]), "right") - 1
        pairs = pid0[np.unique(hit)]
        # with every row of a destination built, the changed pairs are all
        # known and their distances can be repaired. Otherwise dijkstra.
        whole = full[pairs // n]
        specs = []
        for sub, fix in ((pairs[whole], True), (pairs[~whole], False)):
            if sub.size == 0:
                continue
            if fix:
                d = _repair(n, _graph(n, fr, to, met, arcs[alive]), dist0, sub)
            else:
                rev = _graph(n, to, fr, met, arcs[alive])
            dests, first = np.unique(sub // n, return_index=True)
            rows = np.split(sub % n, first[1:])
            sizes = np.diff(np.append(first, sub.size))
            for c in _chunks(sizes, pieces(sub.size)):
                if fix:
                    span = slice(first[c[0]], first[c[0]] + sizes[c].sum())
                    how = (
                        sub[span] % n,
                        np.repeat(np.arange(c.size), sizes[c]),
                        d[span],
                    )
                else:
                    how = rev
                specs.append((alive, dests[c], [rows[i] for i in c], how))
        return specs

    with ThreadPoolExecutor(THREADS) as pool:
        rows0 = [every if full[v] else srcs for v in every]
        sizes = [len(r) for r in rows0]
        alive0 = np.ones(len(links), bool)
        base = list(
            pool.map(
                job,
                [
                    (alive0, c, [rows0[v] for v in c], None)
                    for c in _chunks(sizes, pieces(sum(sizes)))
                ],
            )
        )
        pid0, len0, col0, val0 = _cat([p for parts, _ in base for p in parts])
        del base
        start0 = np.cumsum(len0) - len0
        specs, owner = [], []
        for g, more in enumerate(pool.map(prepare, groups[1:]), 1):
            specs += more
            owner += [g] * len(more)
        fixed = list(pool.map(job, specs))

    G = len(groups)
    total = col0.size + sum(p[2].size for parts, _ in fixed for p in parts)
    lo = np.zeros((G, n * n), np.int32 if total < 2**31 else np.int64)
    ln = np.zeros((G, n * n), np.int32)
    lo[0, pid0] = start0
    ln[0, pid0] = len0
    lo[1:] = lo[0]
    ln[1:] = ln[0]
    reach = np.empty((G, n, n), bool)
    reach[:] = np.isfinite(dist0)
    cols = np.empty(total, np.int32)
    vals = np.empty(total)
    cols[: col0.size] = col0
    vals[: col0.size] = val0
    offset = col0.size
    col0 = val0 = None
    for i, (g, spec) in enumerate(zip(owner, specs)):
        parts, fin = fixed[i]
        fixed[i] = None
        for pid, lens, c, v in parts:
            lo[g, pid] = offset + np.cumsum(lens) - lens
            ln[g, pid] = lens
            cols[offset : offset + c.size] = c
            vals[offset : offset + c.size] = v
            offset += c.size
        dests, rows = spec[1], spec[2]
        reach[g, np.concatenate(rows), np.repeat(dests, [len(r) for r in rows])] = fin
    return cols, vals, lo, ln, reach


def _cat(parts):
    if not parts:
        return (
            np.zeros(0, np.int64),
            np.zeros(0, np.int32),
            np.zeros(0, np.int32),
            np.zeros(0),
        )
    return tuple(np.concatenate(x) for x in zip(*parts))


def _flat(starts, lens):
    """Entry positions of the given pairs, and where each pair starts in them."""
    offs = np.cumsum(lens) - lens
    total = int(offs[-1] + lens[-1]) if lens.size else 0
    return np.repeat(starts - offs, lens) + np.arange(total), offs


def _cost(cols, vals, starts, lens, price):
    """Sum of unit flow x price over each pair's entries."""
    flat, offs = _flat(starts, lens)
    # reduceat gives the next element for an empty pair, so pad and zero them
    cost = np.add.reduceat(np.append(vals[flat] * price[cols[flat]], 0.0), offs)
    cost[lens == 0] = 0.0
    return cost


def two_hop(flows, g, price, s: int, dest: int):
    """Priced cost of s -> w and of w -> dest for every w, and of s -> w -> dest
    (inf where w is s, dest, or does not route)."""
    cols, vals, lo, ln, reach = flows
    n = reach.shape[1]
    # only s -> w and w -> dest can be on the path: price 2n pairs, not n^2.
    # s -> w are pairs w * n + s (a stride), w -> dest are a contiguous run
    row = slice(dest * n, dest * n + n)
    cost = _cost(
        cols,
        vals,
        np.concatenate((lo[g, s::n], lo[g, row])),
        np.concatenate((ln[g, s::n], ln[g, row])),
        price,
    )
    out = np.where(reach[g, s], cost[:n], np.inf)
    into = np.where(reach[g, :, dest], cost[n:], np.inf)
    two = out + into
    two[[s, dest]] = np.inf
    return out, into, two


def closure_via(flows, g, price, s: int, dest: int, hops: int) -> tuple:
    """Waypoints of a cheapest s-t path of at most ``hops`` closure edges in
    failure group g, with closure edge uv costing sum(flow x price).

    Fewer hops wins a tie, so a zero-cost detour is not added. An empty tuple
    is the direct route. Returns () when s cannot reach dest within the limit.
    """
    cols, vals, lo, ln, reach = flows
    n = reach.shape[1]
    if hops < 1 or s == dest:
        return ()
    if hops <= 2:
        out, _, two = two_hop(flows, g, price, s, dest)
        k = int(np.argmin(two))
        # fewer hops wins a tie
        return (k,) if hops == 2 and two[k] < out[dest] - 1e-9 else ()
    cost = _cost(cols, vals, lo[g], ln[g], price).reshape(n, n).T.copy()
    cost[~reach[g]] = np.inf
    np.fill_diagonal(cost, np.inf)
    # s is only the start and dest is only the end, same as a waypoint list
    cost[:, s] = np.inf
    cost[dest, :] = np.inf

    dist = np.full((hops + 1, n), np.inf)
    prev = np.full((hops + 1, n), -1, np.int32)
    dist[0, s] = 0.0
    for k in range(1, hops + 1):
        at = dist[k - 1].copy()
        at[dest] = np.inf
        choice = at[:, None] + cost
        prev[k] = np.argmin(choice, axis=0).astype(np.int32)
        dist[k] = choice[prev[k], np.arange(n)]
        prev[k, ~np.isfinite(dist[k])] = -1

    finite = np.flatnonzero(np.isfinite(dist[1:, dest]))
    if finite.size == 0:
        return ()
    best = dist[1:, dest][finite].min()
    k = int(finite[dist[1:, dest][finite] <= best + 1e-9][0]) + 1
    nodes = [dest]
    v = dest
    for step in range(k, 0, -1):
        v = int(prev[step, v])
        if v < 0 or v in nodes:
            return ()
        nodes.append(v)
    nodes.reverse()
    if nodes[0] != s or len(nodes) != k + 1:
        return ()
    return tuple(nodes[1:-1])


def search(
    n,
    links,
    demands,
    scenario,
    time_limit=TIME_LIMIT,
    log=True,
    max_path_length=MAX_PATH_LENGTH,
    seed=0,
):
    slots = len(demands[0]["v"])
    n_arcs, n_dem = len(links), len(demands)
    down = {t: set() for t in range(slots)}
    for step in scenario["interventions"]:
        down[step["t"]] |= set(step["links"])
    budget = {step["t"]: step["value"] for step in scenario["budget"]}
    # one closure edge is one segment. max_path_length 2 allows one waypoint.
    hops = min(scenario["max_segments"], max_path_length)
    vol = np.array([demand["v"] for demand in demands], float)
    src = np.array([demand["s"] for demand in demands])
    dst = np.array([demand["t"] for demand in demands])

    t0 = time.perf_counter()
    keys = [frozenset(down[t]) for t in range(slots)]
    groups = [frozenset()] + sorted({k for k in keys if k}, key=sorted)
    grp = np.array([groups.index(k) for k in keys])
    flows = build_flows(n, links, groups, src, dst, all_rows=hops > 2)
    cols, vals, lo, ln, reach = flows

    def gather(g, p):
        """(pair index, arc, unit value) of every entry of pairs p in groups g."""
        lens = ln[g, p]
        flat, _ = _flat(lo[g, p], lens)
        return np.repeat(np.arange(lens.size), lens), cols[flat], vals[flat]

    # every demand starts on its direct route, gathered for all (d, t) at once
    g_dt = np.tile(grp, n_dem)
    assert reach[g_dt, np.repeat(src, slots), np.repeat(dst, slots)].all()
    owner, arc, val = gather(g_dt, np.repeat(dst * n + src, slots))
    d_e, t_e = np.divmod(owner, slots)
    val = val * vol[d_e, t_e]
    keep = val > 0
    d_e, t_e, arc, val = d_e[keep], t_e[keep], arc[keep], val[keep]
    # entries of demand d are [dptr[d], dptr[d + 1]) until it first moves
    dptr = np.searchsorted(d_e, np.arange(n_dem + 1))
    moved_routes: dict[int, tuple] = {}
    key = t_e * n_arcs + arc
    util = np.bincount(key, weights=val, minlength=slots * n_arcs).reshape(
        slots, n_arcs
    )
    # arc index: demands on (t, a) are hot_d/hot_v[hot_ptr[k]:hot_ptr[k + 1]],
    # k = t * n_arcs + a, except the stale ones, which moved into moved_in
    order = np.argsort(key, kind="stable")
    hot_ptr = np.zeros(slots * n_arcs + 1, np.int64)
    hot_ptr[1:] = np.cumsum(np.bincount(key, minlength=slots * n_arcs))
    hot_d, hot_v = d_e[order].astype(np.int32), val[order]
    stale = np.zeros((slots, n_dem), bool)
    moved_in: dict[int, dict[int, float]] = {}
    del owner, key, order, keep
    setup = time.perf_counter() - t0

    K = min(TOP, n_arcs)
    rows = np.arange(slots)[:, None]
    mass = np.zeros(slots)
    price = np.zeros((slots, n_arcs))
    top_i = np.zeros((slots, K), np.int64)
    top_v = np.zeros((slots, K))
    scratch = np.zeros((slots, n_arcs))
    mark = np.zeros((slots, n_arcs), bool)

    def top(u: np.ndarray, idx: np.ndarray):
        """Indices and values of the K largest of each row of u, largest first."""
        part = np.argpartition(-u, K - 1, axis=1)[:, :K]
        val = np.take_along_axis(u, part, 1)
        order = np.argsort(-val, axis=1, kind="stable")
        return (
            np.take_along_axis(np.take_along_axis(idx, part, 1), order, 1),
            np.take_along_axis(val, order, 1),
        )

    def refresh(ts: np.ndarray, changed: np.ndarray) -> None:
        """Update the caches of slots ts, where only arcs `changed` moved."""
        mass[ts] = soft(util[ts])
        cell = (ts[:, None], changed[None, :])
        price[cell] = _price(util[cell])
        # arcs that did not change were at most the old K-th load, so the old
        # list plus the changed arcs holds the new top K, unless fewer than K
        # of them still reach that load
        old = top_i[ts]
        mark[ts[:, None], old] = True
        dup = mark[cell]
        mark[ts[:, None], old] = False
        cand = np.concatenate((old, np.broadcast_to(changed, dup.shape)), 1)
        val = util[ts[:, None], cand]
        val[:, K:][dup] = -np.inf
        ok = (val >= top_v[ts, -1:]).sum(1) >= K
        if ok.any():
            top_i[ts[ok]], top_v[ts[ok]] = top(val[ok], cand[ok])
        if not ok.all():
            redo = ts[~ok]
            top_i[redo], top_v[redo] = top(
                util[redo], np.broadcast_to(np.arange(n_arcs), (redo.size, n_arcs))
            )

    mass[:] = soft(util)
    price[:] = _price(util)
    top_i[:], top_v[:] = top(util, np.broadcast_to(np.arange(n_arcs), util.shape))

    def entries_of(d: int):
        if d in moved_routes:
            return moved_routes[d]
        a, b = dptr[d], dptr[d + 1]
        return t_e[a:b], arc[a:b], val[a:b]

    def route(d: int, via: tuple):
        """(slot, arc, value) of d on via in every slot, and whether it routes."""
        hop = np.array((src[d], *via, dst[d]))
        a, b = hop[:-1], hop[1:]
        ok = reach[grp[:, None], a, b].all(1)
        owner, c, v = gather(np.repeat(grp, a.size), np.tile(b * n + a, slots))
        t = owner // a.size
        v = v * vol[d, t]
        if a.size > 1:
            # segments of one route can share arcs
            key, inverse = np.unique(t * n_arcs + c, return_inverse=True)
            v = np.bincount(inverse, weights=v, minlength=key.size)
            t, c = np.divmod(key, n_arcs)
        keep = v > 0
        return t[keep], c[keep], v[keep], ok

    def better(g: float, s: float, g0: float, s0: float) -> bool:
        return g < g0 - EPS or (g <= g0 + EPS and s < s0 * (1 - EPS))

    def apply(d: int, best, new) -> None:
        _, _, new_routes, ts, cost = best
        nt, na, nv = new
        ot, oa, ov = entries_of(d)
        on = np.zeros(slots, bool)
        on[ts] = True
        mo, mn = on[ot], on[nt]
        util[ot[mo], oa[mo]] -= ov[mo]
        util[nt[mn], na[mn]] += nv[mn]
        held = mo & stale[ot, d]
        for k in (ot[held] * n_arcs + oa[held]).tolist():
            del moved_in[k][d]
        stale[ts, d] = True
        for k, v in zip((nt[mn] * n_arcs + na[mn]).tolist(), nv[mn].tolist()):
            moved_in.setdefault(k, {})[d] = v
        t2 = np.concatenate((ot[~mo], nt[mn]))
        order = np.argsort(t2, kind="stable")
        moved_routes[d] = (
            t2[order],
            np.concatenate((oa[~mo], na[mn]))[order],
            np.concatenate((ov[~mo], nv[mn]))[order],
        )
        refresh(np.array(ts), np.unique(np.concatenate((oa[mo], na[mn]))))
        routes[d] = new_routes
        spent.update(cost)

    def hot_arcs() -> list[int]:
        """Hottest HOT (slot, arc) as t * n_arcs + a, hottest first."""
        v = top_v.ravel()
        f = (rows * n_arcs + top_i).ravel()
        if v.size > HOT:
            sel = np.argpartition(-v, HOT - 1)[:HOT]
            v, f = v[sel], f[sel]
        return f[np.lexsort((f, -v))].tolist()

    def hot_demands(t: int, a: int) -> list[int]:
        """Up to PER_ARC demands on arc a at slot t, largest load first."""
        k = t * n_arcs + a
        ds, vs = hot_d[hot_ptr[k] : hot_ptr[k + 1]], hot_v[hot_ptr[k] : hot_ptr[k + 1]]
        keep = ~stale[t, ds]
        ds, vs = ds[keep], vs[keep]
        extra = moved_in.get(k)
        if extra:
            ds = np.concatenate((ds, np.fromiter(extra, np.int32, len(extra))))
            vs = np.concatenate((vs, np.fromiter(extra.values(), float, len(extra))))
        if vs.size > PER_ARC:
            sel = np.argpartition(-vs, PER_ARC - 1)[:PER_ARC]
            ds, vs = ds[sel], vs[sel]
        return ds[np.lexsort((ds, -vs))].tolist()

    def evaluate_many(d: int, cands: list[tuple]):
        """Best feasible move of d onto any of cands, for one slot or all slots
        at once, as ((G, S, new_routes, ts, cost), (slot, arc, value))."""
        C = len(cands)
        # segments of every candidate, candidate-major
        if len({len(via) for via in cands}) == 1:
            hop = np.empty((C, len(cands[0]) + 2), np.int64)
            hop[:, 0], hop[:, -1] = src[d], dst[d]
            hop[:, 1:-1] = np.array(cands, np.int64).reshape(C, -1)
            seg_a, seg_b = hop[:, :-1].ravel(), hop[:, 1:].ravel()
            seg_c = np.repeat(np.arange(C), hop.shape[1] - 1)
        else:
            hops_ = [(int(src[d]), *via, int(dst[d])) for via in cands]
            seg_c = np.repeat(np.arange(C), [len(h) - 1 for h in hops_])
            seg_a = np.array([x for h in hops_ for x in h[:-1]])
            seg_b = np.array([x for h in hops_ for x in h[1:]])
        S_ = seg_c.size
        first = np.searchsorted(seg_c, np.arange(C))
        ok = np.logical_and.reduceat(reach[grp[:, None], seg_a, seg_b], first, axis=1).T
        owner, c, v = gather(np.repeat(grp, S_), np.tile(seg_b * n + seg_a, slots))
        t, j = np.divmod(owner, S_)
        # segments of one route can share arcs: csr sums duplicate (row, arc)
        # entries, row = candidate * slots + slot
        M = sp.csr_matrix(
            (v * vol[d, t], (seg_c[j] * slots + t, c)), shape=(C * slots, n_arcs)
        )
        M.sum_duplicates()
        row = np.repeat(np.arange(C * slots), np.diff(M.indptr))
        keep = M.data > 0
        row, c, v = row[keep], M.indices[keep], M.data[keep]
        k, t = np.divmod(row, slots)

        ot, oa, ov = entries_of(d)
        cur = util[ot, oa]
        bo = cur - ov
        scratch[ot, oa] = ov
        free = scratch[rows, top_i] == 0
        has = free.any(1)
        bmax = np.where(has, top_v[rows[:, 0], free.argmax(1)], -np.inf)
        if K < n_arcs:
            for tt in np.flatnonzero(~has):
                b = util[tt].copy()
                b[oa[ot == tt]] -= ov[ot == tt]
                bmax[tt] = b.max()
        bn = util[t, c] - scratch[t, c]
        scratch[ot, oa] = 0.0
        np.maximum.at(bmax, ot, bo)
        new = bn + v
        # rows come sorted out of csr, so each row's entries are one run
        gm = np.tile(bmax, C)
        if row.size:
            starts = np.flatnonzero(np.r_[True, row[1:] != row[:-1]])
            r = row[starts]
            gm[r] = np.maximum(gm[r], np.maximum.reduceat(new, starts))
        gm = gm.reshape(C, slots)
        sm = np.tile(mass - np.bincount(ot, pow16(cur) - pow16(bo), minlength=slots), C)
        sm += np.bincount(row, pow16(new) - pow16(bn), minlength=C * slots)
        sm = sm.reshape(C, slots)
        peak = top_v[:, 0]
        g0, s0 = peak.max(), mass.sum()
        other = np.full(slots, -np.inf)
        if slots > 1:
            i = int(np.argmax(peak))
            other[:] = peak[i]
            other[i] = np.delete(peak, i).max()
        # column slots is "every slot takes the route"
        G = np.concatenate((np.maximum(gm, other), gm.max(1, keepdims=True)), 1)
        S = np.concatenate((sm + (s0 - mass), sm.sum(1, keepdims=True)), 1)
        okk = np.concatenate((ok, ok.all(1, keepdims=True)), 1)
        good = okk & ((G < g0 - EPS) | ((G <= g0 + EPS) & (S < s0 * (1 - EPS))))
        idx = np.flatnonzero(good)
        old = routes[d]
        s, e = src[d], dst[d]
        # best score first; the first one inside the budget wins
        for f in idx[np.lexsort((S.ravel()[idx], G.ravel()[idx]))].tolist():
            kk, col = divmod(f, slots + 1)
            ts = [col] if col < slots else list(range(slots))
            new_routes = list(old)
            for tt in ts:
                new_routes[tt] = cands[kk]
            near = (col, col + 1) if col < slots else range(1, slots)
            cost = {
                tt: spent[tt]
                - change(old[tt - 1], old[tt], s, e)
                + change(new_routes[tt - 1], new_routes[tt], s, e)
                for tt in near
                if tt in spent
            }
            if any(cost[tt] > budget[tt] for tt in cost):
                continue
            m = k == kk
            return (G[kk, col], S[kk, col], new_routes, ts, cost), (t[m], c[m], v[m])
        return None

    def best_move(d: int, t: int):
        """Best improving move of d, like ls: the direct route and every
        single waypoint, scored together. If none improves, two-waypoint
        routes from the PAIR_FIRST best priced first waypoints, then the
        multi-hop closure path, which prices all n^2 pairs and so comes last.
        Prices are taken at slot t with d's own load removed."""
        et, ea, ev = entries_of(d)
        m = et == t
        pr = price[t].copy()
        pr[ea[m]] = _price(util[t, ea[m]] - ev[m])
        s, e = int(src[d]), int(dst[d])
        g = grp[t]
        if hops < 2:
            return evaluate_many(d, [()])
        out, into, two = two_hop(flows, g, pr, s, e)
        order = np.argsort(two, kind="stable")[: int(np.isfinite(two).sum())]
        move = evaluate_many(d, [()] + [(int(w),) for w in order])
        if move is not None or hops < 3:
            return move
        # a -> b are pairs b * n + a, a stride
        pairs = []
        for a in order[:PAIR_FIRST].tolist():
            ab = _cost(cols, vals, lo[g, a::n], ln[g, a::n], pr)
            c = np.where(reach[g, a], out[a] + ab + into, np.inf)
            c[[s, e, a]] = np.inf
            pairs += [(a, int(x)) for x in np.flatnonzero(np.isfinite(c))]
        move = evaluate_many(d, pairs) if pairs else None
        if move is not None:
            return move
        return evaluate_many(d, [closure_via(flows, g, pr, s, e, hops)])

    def force(d: int, via: tuple, ts: list[int], within_budget: bool) -> bool:
        """Put d on via in slots ts whatever the score. Nothing changes, and
        False comes back, when via does not route or breaks the budget."""
        nt, na, nv, ok = route(d, via)
        if not ok[ts].all():
            return False
        old = routes[d]
        new_routes = list(old)
        for t in ts:
            new_routes[t] = via
        s, e = src[d], dst[d]
        cost = {
            t: spent[t]
            - change(old[t - 1], old[t], s, e)
            + change(new_routes[t - 1], new_routes[t], s, e)
            for t in spent
        }
        if within_budget and any(cost[t] > budget[t] for t in cost):
            return False
        apply(d, (None, None, new_routes, ts, cost), (nt, na, nv))
        return True

    def restore(saved: list[list[tuple]]) -> None:
        """Move every demand back onto its saved routes. Each step may pass
        over the budget, the end state is the saved one, which fits."""
        for d in range(n_dem):
            if routes[d] == saved[d]:
                continue
            by_via: dict[tuple, list[int]] = {}
            for t in range(slots):
                if routes[d][t] != saved[d][t]:
                    by_via.setdefault(saved[d][t], []).append(t)
            for via, ts in by_via.items():
                assert force(d, via, ts, within_budget=False)

    def key() -> np.ndarray:
        """Every (slot, arc) load, worst first: the order the challenge ranks."""
        return -np.sort(-util.ravel())

    def lex_less(a: np.ndarray, b: np.ndarray) -> bool:
        diff = np.flatnonzero(np.abs(a - b) > EPS)
        return diff.size > 0 and a[diff[0]] < b[diff[0]]

    def kick(size: int) -> None:
        """Send `size` random demands of the 3 hottest arcs to a random single
        waypoint in every slot, worse or not."""
        pool = list(
            {d for f in hot_arcs()[:3] for d in hot_demands(*divmod(f, n_arcs))}
        )
        if not pool or hops < 2:
            return
        for d in rng.choice(pool, min(size, len(pool)), replace=False).tolist():
            for w in rng.permutation(n)[:8].tolist():
                if w not in (src[d], dst[d]) and force(
                    d, (w,), list(range(slots)), True
                ):
                    break

    def out_of_time() -> bool:
        return time.perf_counter() - started >= time_limit

    def descend() -> int:
        """Improving moves until none is left or time runs out."""
        moves = 0
        # per demand, like ls: every single waypoint is scored in every slot, so
        # a demand that failed from one hot slot fails from the others too
        skip: set[int] = set()
        cleared = False
        while not out_of_time():
            moved = False
            for f in hot_arcs():
                t, a = divmod(f, n_arcs)
                for d in hot_demands(t, a):
                    if out_of_time():
                        break
                    if d in skip:
                        continue
                    move = best_move(d, t)
                    if move is None:
                        skip.add(d)
                        continue
                    apply(d, *move)
                    moves += 1
                    moved = True
                    break
                if moved or out_of_time():
                    break
            if moved:
                cleared = False
                continue
            # don't-look bits: retry skipped demands once before stopping
            if cleared:
                break
            skip.clear()
            cleared = True
        return moves

    routes: list[list[tuple]] = [[() for _ in range(slots)] for _ in range(n_dem)]
    spent = {t: 0 for t in range(1, slots)}
    rng = np.random.default_rng(seed)
    started = time.perf_counter()
    first = top_v[:, 0].copy()
    # iterated local search: descend, keep the best local optimum by the full
    # worst-first load vector, then restart from it after a random kick
    moves = descend()
    best_key, best_routes = key(), [list(r) for r in routes]
    rounds = wins = 0
    while not out_of_time():
        restore(best_routes)
        kick(int(rng.integers(1, KICK + 1)))
        moves += descend()
        rounds += 1
        now = key()
        if lex_less(now, best_key):
            best_key, best_routes = now, [list(r) for r in routes]
            wins += 1
    restore(best_routes)
    if log:
        print(
            f"  {moves} moves, {rounds} kicks ({wins} improved), mlu "
            f"{np.round(first, 4).tolist()} -> {np.round(util.max(1), 4).tolist()}, "
            f"spent {spent}, setup {setup:.1f}s, search {time.perf_counter() - started:.1f}s",
            flush=True,
        )
    return routes, util, spent


def _check() -> None:
    import ls
    import ls_closure
    from utils import load_demands, load_net, loads

    rng = np.random.default_rng(0)

    def length(ref, price, n, hop):
        pairs = np.array([a * n + b for a, b in zip(hop, hop[1:])])
        return ls_closure._pair_cost(ref, price, pairs).sum()

    for name in ["setA/setA-01", "setB/setB-01"]:
        n, links, demands, scenario = load(name)
        groups = [frozenset()] + [
            frozenset(step["links"]) for step in scenario["interventions"][:3]
        ]
        src = [dm["s"] for dm in demands]
        dst = [dm["t"] for dm in demands]
        flows = build_flows(n, links, groups, src, dst, all_rows=True)
        part = build_flows(n, links, groups, src, dst)
        need = np.zeros((n, n), bool)
        need[src, :] = True
        need[:, dst] = True
        for g, dn in enumerate(groups):
            ref = ls.unit_flows(n, links, set(dn))
            ptr, rc, rv, rr = ref
            assert (flows[4][g] == rr).all()
            assert (part[4][g][need] == rr[need]).all()
            # every pair's flow, compared through a random price
            price = rng.random(len(links))
            pairs = np.arange(n * n)
            lens = np.diff(ptr)
            want = np.bincount(
                np.repeat(pairs, lens), weights=rv * price[rc], minlength=n * n
            ).reshape(n, n)
            for fl, mask in [(flows, np.ones((n, n), bool)), (part, need)]:
                got = _cost(fl[0], fl[1], fl[2][g], fl[3][g], price).reshape(n, n).T
                assert np.allclose(got[mask], want[mask], rtol=1e-12, atol=0)
                assert (
                    fl[3][g].reshape(n, n).T[mask] == lens.reshape(n, n)[mask]
                ).all()
            for _ in range(50):
                base = rng.random(len(links))
                pr = _price(base)
                s, t = (int(x) for x in rng.choice(n, 2, replace=False))
                # equal-cost waypoints exist, so compare path costs
                for hops in (2, 3):
                    want_via = ls_closure.closure_via(ref, base, s, t, hops)
                    got = [closure_via(flows, g, pr, s, t, hops)]
                    # the search only asks from a source to a sink
                    if hops == 2 and s in src and t in dst:
                        got.append(closure_via(part, g, pr, s, t, 2))
                    for via in got:
                        assert len(via) == len(want_via)
                        assert np.isclose(
                            length(ref, pr, n, (s, *via, t)),
                            length(ref, pr, n, (s, *want_via, t)),
                            rtol=1e-12,
                        )

    name = "setA/setA-01"
    n, links, demands, scenario = load(name)
    for path in (2, 3):
        routes, util, spent = search(
            n, links, demands, scenario, time_limit=5, log=False, max_path_length=path
        )
        base = DATA / name
        waypoints = {
            (d, t): list(via)
            for d, route in enumerate(routes)
            for t, via in enumerate(route)
        }
        want = loads(
            load_net(Path(f"{base}-net.json")),
            load_demands(Path(f"{base}-tm.json")),
            Path(f"{base}-scenario.json"),
            waypoints,
        )
        for t in range(util.shape[0]):
            for i, link in enumerate(links):
                expected = want.get((link["from"], link["to"], t), 0.0)
                assert abs(util[t, i] - expected) < 1e-9, (t, i, util[t, i], expected)
        for t, cost in spent.items():
            assert cost == sum(
                change(r[t - 1], r[t], dm["s"], dm["t"])
                for r, dm in zip(routes, demands)
            )
            assert cost <= {s["t"]: s["value"] for s in scenario["budget"]}[t]


if __name__ == "__main__":
    _check()
    print("self-check ok", flush=True)
    for name in INSTANCES:
        print(name, flush=True)
        n, links, demands, scenario = load(name)
        routes, _, _ = search(n, links, demands, scenario)
        write(routes, OUT / f"{Path(name).name}-srpaths.json")
