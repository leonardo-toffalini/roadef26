// Draft talk (10 min): problem + modeling on the toy instance, then the
// lexicographic local search (docs/lex.typ), then an outlook.
// Compile: typst compile docs/slides.typ
#import "@preview/touying:0.6.1": *
#import themes.university: *
#import "@preview/cetz:0.4.2"
#import "@preview/lilaq:0.6.0" as lq

#show: university-theme.with(
  aspect-ratio: "16-9",
  config-info(
    handout: true,
    title: [Exact lexicographic local search for segment routing],
    subtitle: [ROADEF/EURO Challenge 2026 \ #text(size: 0.6em)[French Operational Research and Decision Support Society (ROADEF) and Association of European Operational Research Societies (EURO)]],
    author: [TODO: names],
    date: datetime.today(),
    institution: [TODO],
  ),
)

#set text(size: 20pt)

#let todo(body) = text(fill: red, size: 0.8em)[#text(weight: "bold", fill: red)[TODO:] #body]

// ---------- toy network (data/toy), positions as in src/toy.py ----------
#let pos = (
  A: (1, 2), B: (3, 2), C: (0, 1), D: (4, 1), E: (2, 1), F: (3, 0), G: (1, 0),
)
// undirected view of the 11 link pairs: (u, v, metric)
#let links = (
  ("A", "B", 100), ("A", "C", 200), ("B", "D", 200), ("B", "E", 100),
  ("C", "E", 100), ("C", "G", 300), ("D", "F", 100), ("D", "E", 100),
  ("E", "F", 300), ("E", "G", 100), ("F", "G", 100),
)
// toy(loads: (("E","D", 0.3125), ...), down: (("B","D"),), highlight: ("E",))
// loads are drawn as arrows u -> v labelled with the utilization
// route: (("A","C","1"), ...) arcs of one demand's route with its share, the target arc in red
#let route-col = rgb("#7b3294")
#let toy(loads: (), down: (), highlight: (), route: (), target: ("D", "F"), metrics: true, k: 3) = cetz.canvas({
  import cetz.draw: *
  let p(n) = pos.at(n).map(x => x * k)
  let r = 0.4
  let shrink(a, b) = {
    let (dx, dy) = (b.at(0) - a.at(0), b.at(1) - a.at(1))
    let l = calc.sqrt(dx * dx + dy * dy)
    ((a.at(0) + dx * r / l, a.at(1) + dy * r / l), (b.at(0) - dx * r / l, b.at(1) - dy * r / l))
  }
  for (u, v, m) in links {
    let is-down = down.any(e => (e.at(0) == u and e.at(1) == v) or (e.at(0) == v and e.at(1) == u))
    line(p(u), p(v), stroke: if is-down { (paint: red, thickness: 2pt, dash: "dashed") } else { gray })
    if metrics {
      content((p(u), 50%, p(v)), text(size: 0.55em, fill: gray)[#m], fill: white, frame: "rect", stroke: none, padding: 1pt)
    }
  }
  for (u, v, util) in loads {
    let (a, b) = shrink(p(u), p(v))
    let col = if util >= 0.4 { red } else if util >= 0.3 { orange } else { blue }
    line(a, b, stroke: 2.5pt + col, mark: (end: ">", fill: col))
    content((a, 50%, b), text(size: 0.6em, fill: col, weight: "bold")[#util],
      fill: white, frame: "rect", stroke: none, padding: 1pt)
  }
  for (u, v, share) in route {
    let (a, b) = shrink(p(u), p(v))
    let col = if (u, v) == target { red } else { route-col }
    line(a, b, stroke: 2.5pt + col, mark: (end: ">", fill: col))
    content((a, 50%, b), text(size: 0.6em, fill: col, weight: "bold")[#share],
      fill: white, frame: "rect", stroke: none, padding: 1pt)
  }
  for (n, xy) in pos {
    let c = if n in highlight { rgb("#eb811b") } else { rgb("#23373b") }
    circle(p(n), radius: r, fill: c, stroke: none)
    content(p(n), text(size: 0.8em, fill: white, weight: "bold")[#n])
  }
})

#title-slide()

// ======================================================================
= The problem

== Setting
#slide(composer: (1fr, 1fr))[
  - Directed network, arc capacities $c_a$
  - Time slots $tau = 1, dots, T$; in some slots links are *down* $=>$ one graph $G_tau$ per slot
  - Demands $d: s_d -> t_d$ with volume $v_(d,tau)$
  - Routing is *fixed by the interior gateway protocol (IGP)*: shortest paths with respect to link metrics, traffic split evenly where shortest paths diverge (*equal-cost multi-path*, ECMP)
  - Our only lever: *segment routing* -- up to $S-1$ waypoints per demand and slot
][
  #align(center, toy())
  #text(size: 0.7em)[Toy instance: 7 routers, 22 arcs (both directions), gray numbers are metrics. $S = 4$.]
]

== Toy example: plain shortest-path routing
#slide(composer: (1.2fr, 1fr))[
  #align(center, toy(metrics: false, loads: (
    ("A", "B", 0.125), ("B", "D", 0.125), ("B", "E", 0.125), ("C", "E", 0.25),
    ("E", "D", 0.3125), ("E", "G", 0.3125), ("D", "F", 0.4375), ("G", "F", 0.3125),
  )))
][
  Slot 1, two demands:
  - $A -> F$, volume 50
  - $C -> F$, volume 100

  $A -> F$ has three shortest paths (length 400): ECMP sends $1/2$ via $B -> D$, $1/2$ via $B -> E$, which splits again.

  #pause
  Arc $D -> F$ ends up at $87.5 / 200 = bold(0.4375)$.
]

== Toy example: one waypoint
#slide(composer: (1.2fr, 1fr))[
  #align(center, toy(metrics: false, highlight: ("E",), loads: (
    ("A", "B", 0.125), ("B", "E", 0.25), ("C", "E", 0.25),
    ("E", "D", 0.375), ("E", "G", 0.375), ("D", "F", 0.375), ("G", "F", 0.375),
  )))
][
  Route $A -> F$ via waypoint $E$: shortest paths $A -> E$, then $E -> F$.

  #pause
  The max drops from $0.4375$ to $0.375$, even though *more* arcs are now at the top.
]

== Comparing solutions: sorted utilizations
// slot 1 of the toy, all 22 arcs (unused arcs are 0); the loads drawn on the two slides before
#let toy-direct = (0.4375, 0.3125, 0.3125, 0.3125, 0.25, 0.125, 0.125, 0.125)
#let toy-via-e = (0.375, 0.375, 0.375, 0.375, 0.25, 0.25, 0.125)
#let sorted-desc(v) = (v + (0,) * (links.len() * 2 - v.len())).sorted().rev()
#let lex-a = sorted-desc(toy-direct)
#let lex-b = sorted-desc(toy-via-e)
// first position where the sorted vectors differ (0-based)
#let first-diff = range(lex-a.len()).find(i => lex-a.at(i) != lex-b.at(i))
#let lex-hist(v, title) = lq.diagram(
  width: 12cm, height: 6cm, title: title,
  ylim: (0, 0.5), xlim: (0.3, v.len() + 0.7),
  xlabel: [position in the sorted vector], ylabel: [utilization],
  lq.bar(range(1, v.len() + 1), v,
    fill: range(v.len()).map(i => if i == first-diff { red } else { rgb("#1f4e79") })),
)

#{
  set text(size: 15pt)
  grid(columns: (1fr, 1fr), column-gutter: 1em,
    align(center, lex-hist(lex-a, [direct])),
    align(center, lex-hist(lex-b, [via $E$])))
}
Compare position by position, worst first: the first difference is at position #(first-diff + 1), #text(fill: red)[$#lex-b.at(first-diff) < #lex-a.at(first-diff)$], so *via $E$ is better*, although its total load is larger ($#calc.round(lex-b.sum(), digits: 3)$ vs $#calc.round(lex-a.sum(), digits: 3)$). Here: slot 1 only; the real vector has every (slot, arc) pair.

== Segments: computed once, then just added
Per slot, one unit of ECMP flow from $x$ to $y$ is a *fixed vector* $phi_(x y) in RR^(|A|)$ (the utilization it puts on every arc; shares shown here, divide by $c_a$).

#let seg-panel(caption, ..args) = align(center)[#toy(metrics: false, k: 1.45, target: none, ..args) #v(-0.3em) #caption]
#let op(sym) = align(center + horizon, text(size: 30pt, weight: "bold", sym))
#grid(columns: (1fr, auto, 1fr, auto, 1fr), column-gutter: 0.3em,
  seg-panel($phi_(A E)$, highlight: ("A", "E"), route: (("A", "B", "1"), ("B", "E", "1"))),
  op[+],
  seg-panel($phi_(E F)$, highlight: ("E", "F"), route: (
    ("E", "D", "½"), ("E", "G", "½"), ("D", "F", "½"), ("G", "F", "½"))),
  op[=],
  seg-panel([route $chevron.l A, E, F chevron.r$], highlight: ("E",), route: (
    ("A", "B", "1"), ("B", "E", "1"), ("E", "D", "½"), ("E", "G", "½"), ("D", "F", "½"), ("G", "F", "½"))),
)
#pause
- *Transitive closure* $G'_tau$: an edge $x -> y$ for every reachable pair, with vector weight $phi_(x y)$, built once per slot topology
- A route is a path in $G'_tau$: its load is $v_(d,tau) (phi_(s w_1) + phi_(w_1 w_2) + dots + phi_(w_k t))$, *no ECMP recomputation* per candidate
- Loads of different demands add up as well

== Time slots and budget
#slide(composer: (1.2fr, 1fr))[
  #align(center, toy(metrics: false, down: (("B", "D"), ("B", "E"))))
][
  - Slot 2: maintenance takes $B -> D$, $B -> E$ down, volumes change ($A -> F$: 100, $C -> F$: 50)
  - A route is *invalid* in a slot if down links disconnect one of its segments (not the case in the toy: $B$ still reaches $F$ via $A$)
  - Routes may differ per slot, but each change costs budget $|W_tau triangle.stroked.small W_(tau+1)|$, limited per transition
  #todo[say what the toy budget means in practice]
]

== Objective: lexicographic
- Utilization $u_(tau,a) = "load"_(tau,a) \/ c_a$ for every (slot, arc) pair
- Score: the vector of all $u_(tau,a)$ *sorted worst-first*, compared *lexicographically* (6 decimals, as the official scorer)
- Not just the max: ties at the top are broken by the next entries

#pause
#v(0.5em)
Two facts make this tractable:
+ Per slot, one unit of ECMP flow $x -> y$ is a *fixed vector* $phi_(x y)$ $=>$ a route's load is a sum of segment vectors, demands add up
+ For multisets of equal size, $"sort"(U union X)$ vs $"sort"(U union Y)$ compares like $"sort"(X)$ vs $"sort"(Y)$ \
  $=>$ a move is scored *exactly* by looking only at the entries it touches

// ======================================================================
= Local search

== Where to look: lower bounds and the frontier
- An arc $a$ is *unavoidable* for demand $d$ in slot $tau$ if every $s_d -> t_d$ path in $G_tau$ uses it (no waypoints can help)
$
  u_(tau,a) >= L B_(tau,a) = sum_(d in X_(a,tau)) v_(d,tau) / c_a
$
- Entries at their bound are *settled*; the first unsettled entry in worst-first order is the *frontier*
- All search effort goes from the frontier downward
- Toy, slot 2: $B$ cannot reach $F$, so $A -> C$ is unavoidable for $A -> F$: $u_(2, A C) >= 100 \/ 300 approx 0.333$

== Descent with single-demand moves
Walk the entries worst-first from the frontier; for entry $(tau_0, a_0)$ try to re-route a demand that loads it.

#grid(columns: (1fr, 1fr), gutter: 1em)[
  *Where* the new route applies
  - all slots: free
  - slot $tau_0$ only: costs budget (*split* demand)
][
  *Candidates* (cheap $->$ expensive)
  + direct and all 1-waypoint routes, $O(n)$
  + 2 waypoints, first among the $k = 4$ best singles, $O(n k)$
  + *route generator* for the largest demands
]

Apply the best improving move of the first demand that has one, re-sort, restart. Local optimum: no improving move among the first 400 unsettled entries.

== Candidate routes: one waypoint
Demand $A -> F$, target arc #text(fill: red)[$D -> F$]. Every node $w$ gives the route $chevron.l A, w, F chevron.r$: shortest paths $A -> w$, then $w -> F$ (numbers: share of the demand).

#let panel(caption, ..args) = align(center)[#toy(metrics: false, k: 1.65, ..args) #v(-0.3em) #caption]
#grid(columns: (1fr, 1fr, 1fr), gutter: 0.5em,
  panel([via $C$: #text(fill: red)[$1/2$] on $D -> F$], highlight: ("C",), route: (
    ("A", "C", "1"), ("C", "E", "1"), ("E", "D", "½"), ("E", "G", "½"), ("D", "F", "½"), ("G", "F", "½"))),
  panel([via $E$: #text(fill: red)[$1/2$] on $D -> F$], highlight: ("E",), route: (
    ("A", "B", "1"), ("B", "E", "1"), ("E", "D", "½"), ("E", "G", "½"), ("D", "F", "½"), ("G", "F", "½"))),
  panel([via $G$: #text(fill: red)[$0$] on $D -> F$], highlight: ("G",), route: (
    ("A", "B", "1"), ("B", "E", "1"), ("E", "G", "1"), ("G", "F", "1"))),
)
#pause
Rank the waypoints by the load they put on the target arc: $G (0) < C = E (1/2) < B (3/4) < D (1)$; direct: $3/4$.

== Candidate routes: two waypoints
#slide(composer: (1.25fr, 1.6fr))[
  Only if no single waypoint improves:
  - first waypoint $w_1$: one of the $k = 4$ best singles \
    #box(inset: 4pt, radius: 3pt, fill: rgb("#eb811b").lighten(70%))[$G, C, E, B$] #h(0.3em) #text(fill: gray)[$D$]
  - second waypoint $w_2$: any node
  - $O(n k)$ routes instead of $O(n^2)$, each scored exactly
  #pause
  Segment $C -> G$ is a shortest path, so it goes via $E$, not over the link $C - G$ (metric 300).
][
  #let panel(caption, ..args) = align(center)[#toy(metrics: false, k: 1.65, ..args) #v(-0.3em) #caption]
  #grid(columns: (1fr, 1fr), gutter: 0.5em,
    panel([$chevron.l A, C, G, F chevron.r$ \ #text(fill: red)[$0$] on $D -> F$], highlight: ("C", "G"), route: (
      ("A", "C", "1"), ("C", "E", "1"), ("E", "G", "1"), ("G", "F", "1"))),
    panel([$chevron.l A, C, D, F chevron.r$ \ #text(fill: red)[$1$] on $D -> F$], highlight: ("C", "D"), route: (
      ("A", "C", "1"), ("C", "E", "1"), ("E", "D", "1"), ("D", "F", "1"))),
  )
]

== The route generator
- A routing in $G_tau$ = a path with $<= S$ edges in the transitive closure $G'_tau$
- Edge length is a *vector*, compared lexicographically:
$
  ell(x, y) = (phi_(x y)(a_0), thin phi_(x y)(h_1), dots, phi_(x y)(h_5), thin sum_a 16 thin b_a^(15) thin phi_(x y)(a))
$
  target arc, the 5 next hottest arcs, then a linearized $sum_a u_a^(16)$ surrogate for everything else
- Prune edges that alone lift an arc to the target's level
- Layered Bellman--Ford: layer $h$ = walks with exactly $h$ edges, 3 best labels per node and layer $=>$ up to 8 candidates, each checked *exactly*
#todo[small picture of the layers?]

== Escaping local optima
Iterated local search:
- *Kick*: 5 demands on hot entries get random 1--2 waypoint routes (all slots if valid, else one slot)
- *Budget reset* (every 5th perturbation): undo all splits at once
  - descent spends budget early on minor entries; no single move can give it back
  - after the reset, the worst entries get first claim on the freed budget
- *Late acceptance*: accept if no worse than the current optimum, or than the one 10 perturbations ago; keep the best separately

== Late acceptance (illustrated with $k = 3$)
// Stylized landscape: f = 10 - sum of Gaussian wells, lower is better.
// Every point below is computed from f: kicks are fixed jumps, descents are gradient steps.
#let wells = (
  // (center x, center y, depth): X0, then the wells kicks 1-4 fall into
  (2.0, 5.0, 5.0), (1.0, 1.5, 3.0), (4.5, 1.8, 4.0), (6.8, 5.0, 7.0), (9.0, 2.0, 5.5),
)
#let f(x, y) = 10 - wells.map(((cx, cy, a)) => a * calc.exp(-((x - cx) * (x - cx) + (y - cy) * (y - cy)) / 2)).sum()
#let descend(p) = {
  let path = (p,)
  for _ in range(120) {
    let (x, y) = path.last()
    let h = 1e-4
    let (gx, gy) = ((f(x + h, y) - f(x - h, y)) / (2 * h), (f(x, y + h) - f(x, y - h)) / (2 * h))
    path.push((x - 0.12 * gx, y - 0.12 * gy))
  }
  path
}
#let x0 = descend((2.3, 4.6)).last()
// kick i jumps from the current solution to a start point; accepted? decided by the rule below
#let kicks = ((1.4, 3.0), (3.7, 3.0), (4.9, 5.7))
#let late-k = 3
#let history = {
  // simulate the rule: accept if f(new) <= f(cur) or f(new) <= f(cur of k kicks ago)
  let cur = x0
  let hist = (f(..x0),) * late-k
  let out = ()
  let starts = kicks
  for i in range(4) {
    // kick 4 starts from wherever the search is after kick 3
    let start = if i < 3 { starts.at(i) } else { (cur.at(0) + 1.4, cur.at(1) - 1.6) }
    let path = descend(start)
    let new = path.last()
    let old = hist.at(calc.rem(i, late-k))
    let ok = f(..new) <= f(..cur) or f(..new) <= old
    out.push((from: cur, start: start, path: path, fnew: f(..new), fcur: f(..cur), fold: old, ok: ok))
    if ok { cur = new }
    hist.at(calc.rem(i, late-k)) = f(..cur)
  }
  out
}
#let r1(v) = str(calc.round(v, digits: 1))

#slide(composer: (1.25fr, 1fr))[
  #let colors = (luma(90), luma(90), luma(90), rgb("#eb811b"))
  #lq.diagram(
    width: 14.5cm, height: 10.5cm,
    xaxis: (hidden: true), yaxis: (hidden: true),
    xlim: (0, 10.5), ylim: (0, 7),
    lq.colormesh(lq.linspace(0, 10.5, num: 90), lq.linspace(0, 7, num: 60), f,
      map: (rgb("#3a7cb0"), rgb("#9ecae1"), rgb("#f4f8fc"))),
    lq.contour(lq.linspace(0, 10.5, num: 60), lq.linspace(0, 7, num: 40), f,
      levels: range(5, 21).map(i => i / 2), stroke: 0.4pt + white),
    ..history.enumerate().map(((i, h)) => (
      // kick: dashed jump from the current solution
      lq.plot((h.from.at(0), h.start.at(0)), (h.from.at(1), h.start.at(1)),
        mark: none, stroke: (paint: luma(40), dash: "dashed", thickness: 1pt)),
      // descent
      lq.plot(h.path.map(q => q.at(0)), h.path.map(q => q.at(1)), mark: none,
        stroke: 2pt + if h.ok { rgb("#1a7f37") } else { rgb("#cf222e") }),
      lq.place(h.start.at(0), h.start.at(1), align: bottom + center,
        pad(bottom: 3pt, text(size: 13pt, weight: "bold")[#(i + 1)])),
      lq.place(h.path.last().at(0), h.path.last().at(1),
        text(size: 16pt, weight: "bold", fill: if h.ok { rgb("#1a7f37") } else { rgb("#cf222e") },
          if h.ok [✓] else [✗])),
    )).flatten(),
    lq.place(x0.at(0), x0.at(1), text(size: 16pt, weight: "bold")[●]),
    // the best solution found, kept apart from the current one
    ..{
      let b = history.filter(h => h.ok).sorted(key: h => h.fnew).first().path.last()
      (lq.place(b.at(0) + 0.35, b.at(1) + 0.35, align: left + bottom, text(size: 13pt, weight: "bold")[best]),)
    },
    lq.place(x0.at(0), x0.at(1) + 0.45, text(size: 13pt, weight: "bold")[start]),
  )
][
  #set text(size: 15pt)
  Kick (dashed), then descend; lower $f$ is better.
  #table(
    columns: 5, align: right, stroke: none, inset: (x: 5pt, y: 4pt),
    table.hline(),
    table.header([kick], [$f("new")$], [$f("cur")$], [$f$ #late-k ago], []),
    table.hline(stroke: 0.5pt),
    ..history.enumerate().map(((i, h)) => (
      [#(i + 1)], r1(h.fnew), r1(h.fcur), r1(h.fold),
      if h.ok { text(fill: rgb("#1a7f37"))[accept] } else { text(fill: rgb("#cf222e"))[reject] },
    )).flatten(),
    table.hline(),
  )
  Kick 4 is *worse* than the current and best solution, but no worse than the solution #late-k kicks ago $=>$ accepted. The search can leave a basin; the best is kept separately.
]

== Kick: one demand, all slots or one slot
// rows: current routes, case (a), case (b); the tau_j column is the kicked entry's slot
#let kick-figure = cetz.canvas(length: 1.12cm, {
  import cetz.draw: *
  let T = 5
  let tj = 3
  let (bw, gap, bh) = (3.7, 0.8, 0.85)
  let x(i) = (i - 1) * (bw + gap)
  let old = $chevron.l s_d, w_1, w_2, t_d chevron.r$
  let new = $chevron.l s_d, w'_1, w'_2, t_d chevron.r$
  let accent = rgb("#eb811b")
  rect((x(tj) - 0.2, 0.5), (x(tj) + bw + 0.2, -6.95), fill: accent.lighten(85%), stroke: none, radius: 4pt)
  for i in range(1, T + 1) {
    content((x(i) + bw / 2, 0), text(size: 15pt, if i == tj [$tau_j$] else [$tau = #i$]))
  }
  let row(y, label, changed) = {
    content((x(1), y + 0.8), anchor: "west", text(size: 15pt, label))
    for i in range(1, T + 1) {
      let is-new = changed.contains(i)
      rect((x(i), y - bh / 2), (x(i) + bw, y + bh / 2), radius: 4pt, stroke: none,
        fill: if is-new { accent.lighten(40%) } else { luma(225) })
      content((x(i) + bw / 2, y), text(size: 14pt, if is-new { new } else { old }))
    }
  }
  row(-1.5, [current routes of demand $d$], ())
  row(-3.8, [(a) $r'$ valid in *every* slot $->$ all slots, no budget], range(1, T + 1))
  row(-6.1, [(b) otherwise $->$ slot $tau_j$ only, others keep their route], (tj,))
  // budget is paid at the transitions into and out of tau_j
  for xb in (x(tj) - gap / 2, x(tj) + bw + gap / 2) {
    content((xb, -6.1), text(size: 14pt, fill: red, weight: "bold")[$beta$])
  }
})

#text(size: 17pt)[Pick a hot entry $(tau_j, a)$, a demand $d$ loading it, and a random route $r'$ with 1--2 waypoints:]
#align(center, kick-figure)
#text(size: 15pt)[#text(fill: red)[$beta$]: budget $|{w_1, w_2} triangle {w'_1, w'_2}|$ paid at each of the two transitions; if it is not available, draw again.]

== Set X: the real instances
// copied from data/setX/readme.md (outside the typst root); all have 12 slots, S = 8
#let setx = (
  ("01", 264, 864, 5099, 286), ("02", 380, 2806, 3423, 110), ("03", 408, 1260, 7561, 110),
  ("04", 408, 1616, 6874, 858), ("05", 547, 1512, 5687, 341), ("06", 598, 1740, 6985, 110),
  ("07", 615, 2444, 2546, 286), ("08", 789, 3982, 6000, 110), ("09", 790, 2522, 3140, 110),
  ("10", 811, 2594, 15000, 110), ("11", 1260, 5036, 14908, 451), ("12", 1263, 4454, 8653, 110),
)
#let fmt-int(n) = {
  let s = str(n)
  let out = ""
  for (i, c) in s.clusters().enumerate() {
    if i > 0 and calc.rem(s.len() - i, 3) == 0 { out += "," }
    out += c
  }
  out
}
#{
  set text(size: 19pt)
  [12 instances, each with *12 time slots* and up to *8 segments*; the toy (first row) only served to explain the model.]
  align(center, {
    table(
      columns: 5, align: (left, right, right, right, right), stroke: none, inset: (x: 14pt, y: 3.2pt),
      table.hline(),
      table.header([*Inst.*], [*Nodes*], [*Arcs*], [*Demands*], [*Budget*]),
      table.hline(stroke: 0.5pt),
      text(fill: rgb("#eb811b"))[toy], text(fill: rgb("#eb811b"))[7], text(fill: rgb("#eb811b"))[22],
      text(fill: rgb("#eb811b"))[2], text(fill: rgb("#eb811b"))[20],
      table.hline(stroke: 0.3pt),
      ..setx.map(((n, v, a, d, b)) => ([#n], [#fmt-int(v)], [#fmt-int(a)], [#fmt-int(d)], [#b])).flatten(),
      table.hline(),
    )
  })
}

== Results on set X
// numbers come from solvers.json (regenerated by src/solver_table.py)
#let res = json("solvers.json")
#let lex-i = res.solvers.position(x => x == "Lex")
#let lex-sum = res.summary.Lex
#let span((a, b)) = if a == b [#a] else [#a#sym.dash.en#b]
// 6 decimals, truncated like the official scorer
#let trunc6(x) = {
  let v = str(calc.trunc(x * 1e6))
  "0." + "0" * (6 - v.len()) + v
}
// first differing position k and ours - published, green when we beat it
#let vs-pub(d) = if d == none or d == "tie" [=] else {
  let (k, gap) = d
  let col = if gap < 0 { rgb("#1a7f37") } else { rgb("#cf222e") }
  text(fill: col)[\##k: #if gap < 0 [$-$] else [$+$]#calc.round(calc.abs(gap) * 1e6)e-6]
}
#let results-table(rows) = table(
  columns: 4,
  align: (left, right, right, right),
  stroke: none,
  inset: (x: 6pt, y: 3pt),
  table.hline(),
  table.header([*Inst.*], [*MLU*], [*vs. best*], [*Rank*]),
  table.hline(stroke: 0.5pt),
  ..rows.map(r => (
    r.name.slice(5),
    trunc6(r.cells.at(lex-i)),
    vs-pub(r.diffs.at(lex-i)),
    span(r.ranks.at(lex-i)),
  )).flatten(),
  table.hline(),
)

10 minutes per instance, from scratch, same settings everywhere: *#span(lex-sum.points) points*, place *#span(lex-sum.place) of #res.teams* qualification teams.
#let ties = res.sets.X.filter(r => trunc6(r.cells.at(lex-i)) == trunc6(r.best)).len()
Maximum link utilization (MLU) equal to the best published one on *#ties of #res.sets.X.len()* instances; the ranking is decided further down the sorted vector.

#{
  set text(size: 18pt)
  let rows = res.sets.X
  align(center, grid(columns: 2, column-gutter: 2em,
    results-table(rows.slice(0, 6)), results-table(rows.slice(6))))
}
#text(size: 14pt)[MLU = maximum link utilization; _vs. best_: first position $k$ where our sorted load vector differs from the best published one, and by how much. Rank among #res.teams teams.]

// ======================================================================
= Outlook

== Joint moves by integer programming
Sometimes an entry improves only if *several* demands move together.
- Mixed integer program (MIP) over $approx 60$ demands near a stuck entry, options = direct / 1-waypoint routes (all slots or one slot)
- Loads are linear: $u'_k = u_k + sum_j Delta_(k j) x_j$
- Constraints force a *lexicographic improvement*: nothing above the target level rises, nothing below reaches it, at least one entry leaves the level
- Objective picks the improvement clearing the most entries
- Last 30% of time: *large neighborhood search* (LNS) re-solving this MIP with randomized demand sets (blocking entries)
#todo[only if time is left, otherwise one line]

== Other ideas
#todo[pick a couple: dominator trees for unavoidable arcs, ...]

== Summary
- Lexicographic objective, but moves are scored *exactly* and cheaply
- Lower bounds focus the search on what can still improve
- Local search + budget resets + MIP/LNS for joint moves
#todo[take-home message]
