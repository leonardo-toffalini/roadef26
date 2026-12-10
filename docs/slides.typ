// Draft talk (10 min): problem + modeling on the toy instance, then the
// lexicographic local search (docs/lex.typ), then an outlook.
// Compile: typst compile docs/slides.typ
#import "@preview/touying:0.6.1": *
#import themes.university: *
#import "@preview/cetz:0.4.2"
#import "@preview/lilaq:0.6.0" as lq

// true: include the Outlook section (joint-move MIP, other ideas); false: go from the results straight to the summary
#let show-outlook = false

#show: university-theme.with(
  aspect-ratio: "16-9",
  config-common(handout: false),
  config-info(
    title: [Operations research project presentation],
    subtitle: [ROADEF/EURO Challenge 2026],
    author: [Leonardo Toffalini, Luyanda Mjiyakho],
    date: datetime.today(),
  ),
)

#set text(size: 20pt)

// cetz canvas whose body may contain (pause,) to reveal drawing steps
#let cetz-canvas = touying-reducer.with(reduce: cetz.canvas, cover: cetz.draw.hide.with(bounds: true))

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
// loads are drawn as arrows u -> v labelled load/capacity (input is the utilization)
// route: (("A","C","1"), ...) arcs of one demand's route with its share, the target arc in red
// capacities from data/toy/toy-net.json (same in both directions)
#let cap(u, v) = (AB: 400, AC: 300, CE: 400).at((u, v).sorted().join(), default: 200)
#let route-col = rgb("#7b3294")
#let demand-cols = (blue, orange)
#let toy(demands: (), loads: (), down: (), highlight: (), route: (), target: ("D", "F"), metrics: true, k: 3) = cetz.canvas({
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
    let loaded = loads.any(e => (e.at(0) == u and e.at(1) == v) or (e.at(0) == v and e.at(1) == u))
    if metrics and not loaded {
      content((p(u), 50%, p(v)), text(size: 0.55em, fill: gray)[#m], fill: white, frame: "rect", stroke: none, padding: 1pt)
    }
  }
  for (u, v, util) in loads {
    let (a, b) = shrink(p(u), p(v))
    let col = if util >= 0.4 { red } else if util >= 0.3 { orange } else { blue }
    line(a, b, stroke: 2.5pt + col, mark: (end: ">", fill: col))
    let m = links.find(e => (e.at(0), e.at(1)) in ((u, v), (v, u))).at(2)
    content((a, 50%, b), stack(spacing: 2pt,
      text(size: 0.6em, fill: col, weight: "bold")[#calc.round(util * cap(u, v), digits: 1)\/#cap(u, v)],
      ..if metrics { (align(center, text(size: 0.55em, fill: gray)[#m]),) }),
      fill: white, frame: "rect", stroke: none, padding: 1pt)
  }
  for (u, v, share) in route {
    let (a, b) = shrink(p(u), p(v))
    let col = if (u, v) == target { red } else { route-col }
    line(a, b, stroke: 2.5pt + col, mark: (end: ">", fill: col))
    content((a, 50%, b), text(size: 0.6em, fill: col, weight: "bold")[#share],
      fill: white, frame: "rect", stroke: none, padding: 1pt)
  }
  // demands: ((s, t, volume), ...) drawn as a tag left of the source, sources and targets ringed
  // one colour per demand; a node shared by several demands gets nested rings
  let rings = (:)
  for (i, (src, dst, vol)) in demands.enumerate() {
    let col = demand-cols.at(calc.rem(i, demand-cols.len()))
    let (x, y) = p(src)
    content((x - r - 0.15, y), anchor: "east", text(size: 0.7em, fill: col, weight: "bold")[#vol])
    for n in (src, dst) {
      let j = rings.at(n, default: 0)
      circle(p(n), radius: r + 0.1 + 0.12 * j, fill: none, stroke: 2pt + col)
      rings.insert(n, j + 1)
    }
  }
  for (n, xy) in pos {
    let c = if n in highlight { rgb("#eb811b") } else { rgb("#23373b") }
    circle(p(n), radius: r, fill: c, stroke: none)
    content(p(n), text(size: 0.8em, fill: white, weight: "bold")[#n])
  }
})

#title-slide()

// ======================================================================
= Problem setting

== Setting
#slide(composer: (1fr, 1fr))[
  - Directed network $G = (V, A)$, where every arc $a$ has a *metric* $w_a$ and
    a *capacity* $c_a$, that are the same in all slots.
  #pause
  - Time slots $tau = 1, dots, T$, one graph per slot: $G_tau = (V, A_tau)$
    with $A_tau subset.eq A$, i.e. some links may be *down* in slot $tau$.
  #pause
  - Demands $d: s_d -> t_d$ with volume $v_(d,tau)$
  #pause
  - Routing is prescribed by waypoints and traffic splits evenly across
    shortest paths between waypoints via the equal cost multi path rule (*ECMP*).
  #pause
  - The only thing we can modify are the waypoints that the traffic must flow
    through: *segment routing*.
][
  #meanwhile
  #align(center, alternatives-match((
    "1-2": toy(k: 2.7),
    "3-": toy(k: 2.7, demands: (("A", "F", 50), ("C", "F", 100))),
  )))
  #text(size: 0.7em)[Toy instance: 7 nodes, 22 arcs (both directions), gray
    numbers are metrics.
    #uncover("3-")[Two demands, #text(fill: demand-cols.at(0))[$A -> F$]
    and #text(fill: demand-cols.at(1))[$C -> F$], volumes shown for slot $tau =
    1$.]]
]

== Toy example: plain shortest-path routing
#slide(composer: (1.2fr, 1fr))[
  // step 1: A -> F alone (50 split 1/2 at B, then 1/2 at E); step 2: C -> F added
  #align(center, alternatives(
    toy(loads: (
      ("A", "B", 0.125), ("B", "D", 0.125), ("B", "E", 0.125),
      ("E", "D", 0.0625), ("E", "G", 0.0625), ("D", "F", 0.1875), ("G", "F", 0.0625),
    )),
    toy(loads: (
      ("A", "B", 0.125), ("B", "D", 0.125), ("B", "E", 0.125), ("C", "E", 0.25),
      ("E", "D", 0.3125), ("E", "G", 0.3125), ("D", "F", 0.4375), ("G", "F", 0.3125),
    )),
  ))
][
  Slot 1, two demands:
  - $A -> F$, volume 50
  - $C -> F$, volume 100

  $A -> F$ has three shortest paths: $[A, B, D, F], [A, B, E, D, F], [A, B, E, G, F]$
  #uncover("2-")[$C -> F$ has two shortest paths: $[C, E, G, F], [C, E, D, F]$]

  #uncover("3-")[In total arc $(D, F)$ ends up with utilization $87.5 / 200 = bold(0.4375)$.]
]

== Toy example: one waypoint
#slide(composer: (1.2fr, 1fr))[
  #align(center, toy(highlight: ("E",), loads: (
    ("A", "B", 0.125), ("B", "E", 0.25), ("C", "E", 0.25),
    ("E", "D", 0.375), ("E", "G", 0.375), ("D", "F", 0.375), ("G", "F", 0.375),
  )))
][
  Route $A -> F$ via waypoint $E$: shortest paths $A -> E$, then $E -> F$.

  #pause
  The max drops from $0.4375$ to $75/200 = 0.375$.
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
#let lex-hist(v, title, hl: false) = lq.diagram(
  width: 12cm, height: 6cm, title: title,
  ylim: (0, 0.5), xlim: (0.3, v.len() + 0.7),
  xlabel: [rank in the sorted vector of utilizations], ylabel: [utilization],
  lq.bar(range(1, v.len() + 1), v,
    fill: range(v.len()).map(i => if hl and i == first-diff { red } else { rgb("#1f4e79") })),
)

#{
  set text(size: 15pt)
  grid(columns: (1fr, 1fr), column-gutter: 1em,
    // the first difference turns red together with the comparison in the text (step 3)
    align(center, alternatives-match((
      "1-2": lex-hist(lex-a, [direct: $chevron.l A, F chevron.r$]),
      "3-": lex-hist(lex-a, [direct: $chevron.l A, F chevron.r$], hl: true)))),
    align(center, alternatives-match((
      "1": hide(lex-hist(lex-b, [via $E$: $chevron.l A, E, F chevron.r$])),
      "2": lex-hist(lex-b, [via $E$: $chevron.l A, E, F chevron.r$]),
      "3-": lex-hist(lex-b, [via $E$: $chevron.l A, E, F chevron.r$], hl: true)))))
}
#pause
#pause
Compare the sorted utlizations, worst first: the first difference is at position
#(first-diff + 1), #text(fill: red)[$#lex-b.at(first-diff) <
  #lex-a.at(first-diff)$], so *via $E$ is better*, although its total utilization is
larger ($#calc.round(lex-b.sum(), digits: 3)$ vs $#calc.round(lex-a.sum(),
  digits: 3)$). \
#pause
*NOTE:* In this comparison we only cared about $tau=1$, the real utilization
vector has every (slot, arc) pair. In total, the utilization vector is $T times
A$ long.

== Segments: computed once, then just added
Per slot, one unit of ECMP flow from $x$ to $y$ is a *fixed vector* $phi_(x y)
in RR^(|A|)$ (the utilization it puts on every arc, only shares shown here, divide
by $c_a$).

#let seg-panel(caption, ..args) = align(center)[#toy(metrics: false, k: 1.45, target: none, ..args) #v(-0.3em) #caption]
#let op(sym) = align(center + horizon, text(size: 30pt, weight: "bold", sym))
#grid(columns: (1fr, auto, 1fr, auto, 1fr), column-gutter: 0.3em,
  seg-panel($phi_(A E)$, highlight: ("A", "E"), route: (("A", "B", "1"), ("B", "E", "1"))),
  uncover("2-", op[+]),
  uncover("2-", seg-panel($phi_(E F)$, highlight: ("E", "F"), route: (
    ("E", "D", "½"), ("E", "G", "½"), ("D", "F", "½"), ("G", "F", "½")))),
  uncover("3-", op[=]),
  uncover("3-", seg-panel([route $chevron.l A, E, F chevron.r$], highlight: ("E",), route: (
    ("A", "B", "1"), ("B", "E", "1"), ("E", "D", "½"), ("E", "G", "½"), ("D", "F", "½"), ("G", "F", "½")))),
)
#pause
#pause
#pause
- *Transitive closure* $G'_tau$: an edge $(x, y)$ for every reachable pair,
  with vector weight $phi_(x y)$, computed once for each $G_tau$ ($tau =
  1, ..., T$).
- Segment routing in $G_tau$ $<==>$ path in $G'_tau$ with utilization vector:
  $v_(d, tau) dot sum_(w_i) phi_(w_i, w_(i+1))$.
- For a fixed time slot $tau$, the utilizations across demands also add up.
- $==>$ Only need to precompute the ECMP flows once, then just work with
  $RR^(abs(A))$ vectors.

== Time slots and budget
#slide(composer: (1.2fr, 1fr))[
  #align(center, alternatives(toy(metrics: false), toy(metrics: false, down: (("B", "D"), ("B", "E")))))
][
  #pause
  - Slot 2: maintenance takes $(B, D)$, and $(B, E)$ down, volumes change $(50,
    100) -> (100, 50)$ \ For example, tram 4--6 does not run on Friday between
    #text(fill: red)[B]laha and #text(fill: red)[E]LTE and M2 does not run
    between #text(fill: red)[B]laha and #text(fill: red)[D]eák, but we still need
    to route the commuters.
  #pause
  - A route is *invalid* in a slot if down links disconnect one of its segments.
  #pause
  - Routes may differ per slot, but each change costs budget $=|W_tau
    triangle.stroked W_(tau+1)|$. We must stay under budget with the reroute
    costs.
  // #todo[say what the toy budget means in practice]
]

== Objective: lexicographic minimum
- Utilization $u_(tau,a) = "load"_(tau,a) \/ c_a$ for every (slot $tau$, arc
  $a$) pair
#pause
- Score: the vector of all $u_(tau,a)$ *sorted worst-first*, compared
  *lexicographically*.
#pause
- Total utilization does not matter.

#pause
#v(0.5em)
Two facts make this tractable:
+ Per slot, one unit of ECMP flow $x -> y$ is a *fixed vector* $phi_(x y)$ $=>$ a route's load is a sum of segment vectors, demands add up
#pause
+ For sets of equal size
  $
    "sort"(U union X) <_"lex" "sort"(U union Y) <==> "sort"(X) <_"lex" "sort"(Y)
  $
  $=>$ a move is scored *exactly* by sorting and comparing only the entries it
  changed.

// ======================================================================
= Local search

== Where to look: lower bounds and the frontier
#slide(composer: (1.25fr, 1fr))[
  - An arc $a$ is *unavoidable* for demand $d$ in slot $tau$ if every $s_d ->
    t_d$ path in $G_tau$ uses it (no waypoints can help)
    $
      u_(tau,a) >= L B_(tau,a) := sum_(d in X_(a,tau)) v_(d,tau) / c_a
    $
    where $X_(a,tau)$ is the set of demands for which $a$ is unavoidable in slot $tau$
  #pause
  - Entries at their bound are *settled*; the first unsettled entry in
    worst-first order is the *frontier*.
  #pause
  - All search effort goes from the frontier downward.
][
  #meanwhile
  #align(center, toy(k: 2.3, metrics: false, down: (("B", "D"), ("B", "E")),
    demands: (("A", "F", 100),), loads: (("A", "C", 100 / 300),)))
  #text(size: 0.7em)[Toy network, $d = 1$, $tau = 2$: links $(B, D)$ and $(B,
    E)$ are down, so from $A$ every path to $F$ must cross $(A, C)$. \
    No matter the routing, $u_(2, (A C)) >= 100 \/ 300$.]
]

== Descent with single-demand moves
Walk the entries worst-first from the frontier, for entry $(tau, a)$ try to
re-route a demand that loads it.

#pause
#grid(columns: (1fr, 1fr), gutter: 1em)[
  Where the new route applies:
  - all slots: free
  - slot $tau$ only: costs twice the reconfiguration
  - up to slot $tau$: costs once reconfiguration
  - from slot $tau$: costs once reconfiguration
][
  #pause
  *Candidates* (cheap $->$ expensive)
  + direct and all 1-waypoint routes: $O(n)$.
  + 2 waypoints, first among the $k = 4$ best singles: $O(n k)$
  + *route generator*, shortest paths in the closure: $O(S n^2)$
]

#pause
Apply the best improving move of the first demand that has one, re-sort, then
restart.

#pause
A *local optimum* is a routing that has no improving move among the first 400
unsettled entries.

#pause
*NOTE:* We can focus on few waypoint routes, because adding more waypoints
reduces the number of shortest paths, in turn concentrating the loads on the
edges via the ECMP rule.

== Candidate routes: one waypoint
Demand $A -> F$, target arc #text(fill: red)[$(D, F)$].

#let panel(caption, ..args) = align(center)[#toy(metrics: false, k: 1.65, ..args) #v(-0.3em) #caption]
#grid(columns: (1fr, 1fr, 1fr), gutter: 0.5em,
  panel([via $C$: #text(fill: red)[$1/2$] on $(D, F)$], highlight: ("C",), route: (
    ("A", "C", "1"), ("C", "E", "1"), ("E", "D", "½"), ("E", "G", "½"), ("D", "F", "½"), ("G", "F", "½"))),
  uncover("2-", panel([via $E$: #text(fill: red)[$1/2$] on $(D, F)$], highlight: ("E",), route: (
    ("A", "B", "1"), ("B", "E", "1"), ("E", "D", "½"), ("E", "G", "½"), ("D", "F", "½"), ("G", "F", "½")))),
  uncover("3-", panel([via $G$: #text(fill: red)[$0$] on $(D, F)$], highlight: ("G",), route: (
    ("A", "B", "1"), ("B", "E", "1"), ("E", "G", "1"), ("G", "F", "1")))),
)
#pause
#pause
#pause
Rank the waypoints by the load they put on the target arc: $G #text(fill:
  gray)[(0)] < C = E #text(fill: gray)[(1/2)] < B #text(fill: gray)[(3/4)] < D
#text(fill: gray)[(1)]$ vs direct: $3/4$.

== Candidate routes: two waypoints
#slide(composer: (1.25fr, 1.6fr))[
  Only if no single waypoint improves:
  - first waypoint $w_1$: one of the $k = 4$ best singles \
    #box(inset: 4pt, radius: 3pt, fill: rgb("#eb811b").lighten(70%))[$G, C, E, B$] #h(0.3em) #text(fill: gray)[$D$]
  - second waypoint $w_2$: any node
  - $O(n k)$ routes instead of cecking each pair of waypoints $O(n^2)$
][
  #let panel(caption, ..args) = align(center)[#toy(metrics: false, k: 1.65, ..args) #v(-0.3em) #caption]
  #grid(columns: (1fr, 1fr), gutter: 0.5em,
    uncover("2-", panel([$chevron.l A, C, G, F chevron.r$ \ #text(fill: red)[$0$] on $(D, F)$], highlight: ("C", "G"), route: (
      ("A", "C", "1"), ("C", "E", "1"), ("E", "G", "1"), ("G", "F", "1")))),
    uncover("3-", panel([$chevron.l A, C, D, F chevron.r$ \ #text(fill: red)[$1$] on $(D, F)$], highlight: ("C", "D"), route: (
      ("A", "C", "1"), ("C", "E", "1"), ("E", "D", "1"), ("D", "F", "1")))),
  )
]

== The route generator
#slide[
#set text(size: 18pt)
- Edge length is a *vector*, compared lexicographically, and adds up along a path:
$
  ell(x, y) = (underbrace(phi_(x y)(a_0), "target arc"), thin underbrace(phi_(x y)(h_1)\, dots\, phi_(x y)(h_5), "5 next hottest arcs"), thin underbrace(sum_a 16 thin b_a^(15) thin phi_(x y)(a), "everything else"))
$
#pause
- Last entry: minimizing $sum_a u_a^(16)$ behaves like lex (the largest terms
  dominate), but is not additive. However, its linear part is: $(b + phi)^(16) - b^(16)
  approx 16 thin b^(15) phi$, a *price per unit of load* that grows steeply
  with the background $b_a$ (utilization without this demand)
#pause
- *Prune* edges that alone lift an arc to the target's level: $b_a + v thin phi_(x y)(a) >= u_(a_0)$
#pause
- *Layered Bellman--Ford*: layer $h$ = walks from $s$ with exactly $h$ edges, built only from layer $h - 1$ $=>$ segment limit enforced; 3 best labels per node and layer, up to 8 candidates at $t$, each checked *exactly*
#pause
- Cost: Bellman--Ford $O(S thin n^2)$

]

== Route generator on the toy ($S = 4$)
// Numbers from the exact layered Bellman--Ford on data/toy, slot 1, demand A -> F, target D -> F
#let gen-fig = cetz-canvas(length: 1.3cm, {
  import cetz.draw: *
  let r = 0.27
  let rows = ("B", "C", "D", "E", "G")
  let dx = 2.3
  let P(n, h) = if n == "A" { (0, 0) } else if n == "F" { (h * dx, -3.1) } else { (h * dx, 2 - rows.position(x => x == n)) }
  // closure edges that survive pruning, between intermediate nodes
  let mid = (("B","C"),("B","D"),("B","E"),("C","B"),("C","E"),("D","B"),("D","C"),("D","E"),("D","G"),
             ("E","B"),("E","C"),("G","B"),("G","C"),("G","D"),("G","E"))
  let reach = (none, ("B","C","D","E"), rows, rows)
  for n in reach.at(1) { line(P("A", 0), P(n, 1), stroke: 0.5pt + luma(190)) }
  for h in (1, 2) {
    for (u, v) in mid { if u in reach.at(h) { line(P(u, h), P(v, h + 1), stroke: 0.5pt + luma(190)) } }
  }
  for h in (1, 2, 3) { for u in ("C", "E") { if u in reach.at(h) { line(P(u, h), P("F", h + 1), stroke: 0.5pt + luma(190)) } } }
  // nodes
  circle(P("A", 0), radius: r, fill: rgb("#23373b"), stroke: none)
  content(P("A", 0), text(size: 0.55em, fill: white, weight: "bold")[A])
  for h in (1, 2, 3) {
    for n in rows {
      circle(P(n, h), radius: r, fill: rgb("#23373b"), stroke: none)
      content(P(n, h), text(size: 0.55em, fill: white, weight: "bold")[#n])
    }
  }
  for h in (1, 2, 3, 4) {
    circle(P("F", h), radius: r, fill: rgb("#23373b"), stroke: none)
    content(P("F", h), text(size: 0.55em, fill: white, weight: "bold")[F])
  }
  for h in range(5) { content((h * dx, -3.85), text(size: 0.5em, fill: gray)[layer #h]) }
  // best walk to F in each layer, revealed one layer per step; drawn last, so stop at the node rims
  let walk(nodes, st) = {
    for i in range(nodes.len() - 1) {
      let (a, b) = (P(nodes.at(i), i), P(nodes.at(i + 1), i + 1))
      let (ddx, ddy) = (b.at(0) - a.at(0), b.at(1) - a.at(1))
      let l = calc.sqrt(ddx * ddx + ddy * ddy)
      line((a.at(0) + ddx * r / l, a.at(1) + ddy * r / l), (b.at(0) - ddx * r / l, b.at(1) - ddy * r / l),
        stroke: st, mark: (end: ">", fill: st.paint))
    }
  }
  (pause,)
  walk(("A", "E", "F"), 2.2pt + route-col)
  (pause,)
  walk(("A", "B", "E", "F"), 1.8pt + blue)
  (pause,)
  walk(("A", "E", "B", "E", "F"), (paint: red, thickness: 1.8pt, dash: "dashed"))
})
#slide(composer: (1.35fr, 1fr))[
  #align(center, gen-fig)
  #meanwhile
  #text(size: 0.6em)[The closure is complete (every node reaches every other); gray: the 32 of its 42 edges that survive pruning, the 10 pruned ones are not drawn. Layer $h$ = walks with $h$ segments. The edge $(A, F)$ alone puts $50 + 3/4 dot 50 = 87.5$ on $(D, F)$, the target's level, so it is pruned and $F$ is first reached in layer 2.]
][
  #meanwhile
  #set text(size: 0.72em)
  *Goal:* Reroute demand $A -> F$, $v = 50$, to reduce the load on $(D, F)$
  from $87.5\/200$. \
  Best walk from $A$ to $F$ per layer, each $25$ on $(D, F)$:
  #pause
  - #text(fill: route-col)[*layer 2*] $chevron.l A, E, F chevron.r$
  #pause
  - #text(fill: blue)[*layer 3*] $chevron.l A, B, E, F chevron.r$: the same route, $B$ already lies on $A -> E$
  #pause
  - #text(fill: red)[*layer 4*] $chevron.l A, E, B, E, F chevron.r$: loads $(B, E)$ twice. The length vector cannot see it ($b_(B E) = 0$), the *exact check* does: $100\/200$, rejected
  #uncover("5-")[The 8 best labels at $F$ go to the exact check; winner $chevron.l A, E, F chevron.r$, worst arc $75\/200$.

  On the toy no 3-waypoint route wins; the layers matter on large instances.]
]

== Escaping local optima
Iterated local search:
- *Kick*: 5 demands on hot entries get random 1--2 waypoint routes (all slots if valid, else one slot)
#pause
- *Budget reset* (every 5th perturbation): undo all splits at once
  - descent spends budget early on minor entries; no single move can give it back
  - after the reset, the worst entries get first claim on the freed budget
#pause
- *Late acceptance*: accept if no worse than the current optimum, or than the one 10 perturbations ago; keep the best separately

== Kick: one demand, all slots or one slot
// rows: current routes, case (a), case (b); the tau_j column is the kicked entry's slot
#let kick-figure = cetz-canvas(length: 1.12cm, {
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
  (pause,)
  row(-3.8, [(a) $r'$ valid in *every* slot $->$ all slots, no budget], range(1, T + 1))
  (pause,)
  row(-6.1, [(b) otherwise $->$ slot $tau_j$ only, others keep their route], (tj,))
  // budget is paid at the transitions into and out of tau_j
  for xb in (x(tj) - gap / 2, x(tj) + bw + gap / 2) {
    content((xb, -6.1), text(size: 14pt, fill: red, weight: "bold")[$beta$])
  }
})

#text(size: 17pt)[Pick a hot entry $(tau_j, a)$, a demand $d$ loading it, and a random route $r'$ with 1--2 waypoints:]
#align(center, kick-figure)
#uncover("3-")[#text(size: 15pt)[#text(fill: red)[$beta$]: budget $|{w_1, w_2} triangle {w'_1, w'_2}|$ paid at each of the two transitions; if it is not available, draw again.]]

== Budget reset: undo all splits at once
// rows: demands, columns: slots; orange = a slot where the demand leaves its main route P (a split).
// every route change between neighbouring slots costs beta = 2; total budget 10.
// step 1: budget full, step 2: reset, step 3: the next descent spends the freed budget on the worst entry
#let reset-figure(step) = cetz.canvas(length: 1.12cm, {
  import cetz.draw: *
  let T = 5
  let tj = 3
  let (bw, gap, bh, dy) = (2.4, 0.8, 0.75, 1.25)
  let x0 = 1.6
  let x(i) = x0 + (i - 1) * (bw + gap)
  let accent = rgb("#eb811b")
  let (B, cost) = (10, 2)  // not named beta: that would shadow the math symbol
  rect((x(tj) - 0.2, 0.5), (x(tj) + bw + 0.2, -4 * dy - 0.5), fill: accent.lighten(85%), stroke: none, radius: 4pt)
  for i in range(1, T + 1) {
    content((x(i) + bw / 2, 0), text(size: 15pt, if i == tj [$tau_j$] else [$tau = #i$]))
  }
  // routes per slot; d4 has no route valid in every slot, so the reset keeps its split
  let rows = (
    ("d_1", if step == 3 { ("P", "P", "Q", "P", "P") } else { ("P",) * 5 }),
    ("d_2", if step == 1 { ("P", "Q", "P", "P", "P") } else { ("P",) * 5 }),
    ("d_3", if step == 1 { ("P", "P", "P", "Q", "P") } else { ("P",) * 5 }),
    ("d_4", ("P", "P", "P", "P", "Q")),
  )
  let used = ()
  for (k, (name, r)) in rows.enumerate() {
    let y = -(k + 1) * dy
    content((x0 - 0.4, y), anchor: "east", text(size: 15pt, eval(name, mode: "math")))
    for i in range(1, T + 1) {
      let split = r.at(i - 1) != "P"
      rect((x(i), y - bh / 2), (x(i) + bw, y + bh / 2), radius: 4pt, stroke: none,
        fill: if split { accent.lighten(40%) } else { luma(225) })
      content((x(i) + bw / 2, y), text(size: 14pt, eval(r.at(i - 1), mode: "math")))
      if i < T and r.at(i - 1) != r.at(i) {
        content((x(i) + bw + gap / 2, y), text(size: 14pt, fill: red, weight: "bold")[$beta$])
        used.push(name)
      }
    }
  }
  // drawn in white at step 1 so the canvas keeps its width and the figure does not jump
  content((x(T) + bw + 0.3, -4 * dy), anchor: "west",
    text(size: 12pt, fill: if step >= 2 { gray } else { white })[no route valid \ in every slot: \ stays split])
  // budget bar: one segment of beta per paid transition, labelled with its demand
  let yb = -4 * dy - 1.4
  let W = x(T) + bw - x0
  let u = W / B
  content((x0 - 0.4, yb), anchor: "east", text(size: 15pt)[budget])
  rect((x0, yb - 0.3), (x0 + W, yb + 0.3), stroke: 0.6pt + luma(150), radius: 3pt)
  for (j, name) in used.enumerate() {
    let (a, b) = (x0 + j * cost * u, x0 + (j + 1) * cost * u)
    rect((a, yb - 0.3), (b, yb + 0.3), fill: red.lighten(60%), stroke: 0.6pt + white)
    content(((a + b) / 2, yb), text(size: 12pt, eval(name, mode: "math")))
  }
  content((x0 + W + 0.3, yb), anchor: "west", text(size: 14pt)[#(used.len() * cost)\/#B])
})

#text(size: 17pt)[Every 5th perturbation: each split demand goes back to one route in all slots, its most used one among those valid in every slot.]
#align(center, alternatives(..range(1, 4).map(reset-figure)))
#text(size: 15pt)[
  #alternatives[
    Budget is full: $d_1$ loads the worst entry in slot $tau_j$, but its improving move needs $2 beta = 4$. Undoing $d_2$ or $d_3$ alone makes a minor entry worse $=>$ rejected.
  ][
    Reset: $d_2$ and $d_3$ return to $P$ everywhere, both payments of each are freed; the stuck marks are cleared.
  ][
    The next descent starts from the worst entries, so $d_1$ gets the first claim on the freed budget.
  ]
]

== Late acceptance (illustrated with $k = 3$)
// Stylized landscape: f = 10 - sum of Gaussian wells, lower is better.
// Every point below is computed from f: kicks are fixed jumps, descents are gradient steps.
// Patches of classic test functions (Wikipedia, "Test functions for optimization"),
// each turned into a basin of depth a and windowed by a Gaussian envelope.
#let sq(t) = t * t
#let env(x, y, cx, cy, R) = calc.exp(-(sq(x - cx) + sq(y - cy)) / (2 * R * R))
// rotated, stretched Gaussian; bend > 0 curves it into a Rosenbrock-like banana
#let gauss(x, y, cx, cy, a, sx, sy, ang, bend: 0) = {
  let (c, s) = (calc.cos(ang * 1deg), calc.sin(ang * 1deg))
  let u = c * (x - cx) + s * (y - cy)
  let v = -s * (x - cx) + c * (y - cy) - bend * u * u
  a * calc.exp(-(sq(u / sx) + sq(v / sy)) / 2)
}
// Rastrigin: an egg crate of many equal small minima
#let rastrigin(x, y, cx, cy, a, R, period) = {
  let (u, v) = ((x - cx) / period, (y - cy) / period)
  a * env(x, y, cx, cy, R) * (2 + calc.cos(2 * calc.pi * u) + calc.cos(2 * calc.pi * v)) / 4
}
// Himmelblau: four lobes
#let himmelblau(x, y, cx, cy, a, k) = {
  let (u, v) = ((x - cx) * k, (y - cy) * k)
  a * calc.exp(-(sq(u * u + v - 11) + sq(u + v * v - 7)) / 40) * env(x, y, cx, cy, 5 / k)
}
// six-hump camel: two equal minima, shallow side humps
#let camel(x, y, cx, cy, a, k) = {
  let (u, v) = ((x - cx) * k, (y - cy) * k)
  let c = (4 - 2.1 * u * u + calc.pow(u, 4) / 3) * u * u + u * v + (-4 + 4 * v * v) * v * v
  a * calc.exp(-(c + 1.0316) / 1.2) * env(x, y, cx, cy, 2.2 / k)
}
// background relief over the whole canvas, so there are no flat plateaus:
// a stretched Himmelblau (four broad basins) plus a low ripple
#let relief(x, y) = {
  let (u, v) = ((x - 5.25) * 0.95, (y - 3.5) * 1.4)
  (2.2 * calc.exp(-(sq(u * u + v - 11) + sq(u + v * v - 7)) / 150)
    + 0.35 * (calc.cos(2 * calc.pi * x / 1.7) + calc.cos(2 * calc.pi * (y + 0.3) / 1.5)))
}
// patches superimposed on the relief and partly on each other
#let f(x, y) = 10 - (
  relief(x, y)
  + gauss(x, y, 2.0, 5.0, 3.5, 1.2, .6, 20)               // start basin
  + rastrigin(x, y, 1.8, 2.6, 2.2, 1.3, 0.7)              // kick 1 gets stuck in the egg crate
  + himmelblau(x, y, 5.0, 2.0, 2.0, 3.0)                  // kick 2 gets stuck in a lobe
  + gauss(x, y, 6.8, 5.0, 5.5, 1.6, .35, 0, bend: .5)     // best: banana valley, kick 3
  + camel(x, y, 8.6, 2.0, 3.5, 1.0)                       // kick 4
  + gauss(x, y, 3.9, 5.9, 2.5, .8, .8, 0) + gauss(x, y, 9.9, 6.4, 3.0, .6, .6, 0)   // broad round wells
  + gauss(x, y, 0.5, 6.3, 2.5, .5, .5, 0) + gauss(x, y, 7.3, 3.6, 2.5, .5, .5, 0)   // smaller wells
  + gauss(x, y, 10.0, 0.8, 3.0, .55, .55, 0) + gauss(x, y, 3.2, 3.9, 2.2, .45, .45, 0)
  + gauss(x, y, 6.3, 0.7, 8.0, .7, .7, 0)                 // deepest, never found
)
// infeasible region (polygon): the search may not enter it (e.g. over budget).
// It blocks kick 2, whose descent stops on its edge, not at a local minimum.
#let holes = (
  ((5.0, 2.9), (5.15, 3.3), (5.45, 3.2), (5.6, 3.0), (5.9, 2.85), (5.8, 2.45), (5.95, 2.1),
   (5.6, 1.75), (5.35, 1.9), (5.05, 1.7), (4.95, 2.15), (5.1, 2.45)),
)
#let edges(P) = P.zip(P.slice(1) + (P.first(),))
// ray casting
#let inside((x, y), P) = calc.rem(edges(P).filter((((x1, y1), (x2, y2))) =>
  (y1 > y) != (y2 > y) and x < x1 + (y - y1) * (x2 - x1) / (y2 - y1)).len(), 2) == 1
// nearest point on the polygon's boundary
#let nearest((x, y), P) = edges(P).map((((x1, y1), (x2, y2))) => {
  let (dx, dy) = (x2 - x1, y2 - y1)
  let t = calc.clamp(((x - x1) * dx + (y - y1) * dy) / (dx * dx + dy * dy), 0, 1)
  (x1 + t * dx, y1 + t * dy)
}).sorted(key: ((qx, qy)) => sq(qx - x) + sq(qy - y)).first()
// a step that lands inside a hole is moved to the hole's edge
#let project(p) = {
  for P in holes { if inside(p, P) { p = nearest(p, P) } }
  p
}
#let descend(p) = {
  let path = (p,)
  for _ in range(1000) {
    let (x, y) = path.last()
    let h = 1e-4
    let (gx, gy) = ((f(x + h, y) - f(x - h, y)) / (2 * h), (f(x, y + h) - f(x, y - h)) / (2 * h))
    path.push(project((x - 0.01 * gx, y - 0.01 * gy)))
  }
  path
}
#let x0 = descend((2.3, 4.6)).last()
// kick i jumps from the current solution to a start point; accepted? decided by the rule below
#let kicks = ((2.25, 0.5), (4.5, 3.5), (7.75, 6.75))
#let late-k = 3
#let history = {
  // simulate the rule: accept if f(new) <= f(cur) or f(new) <= f(cur of k kicks ago)
  let cur = x0
  let hist = (f(..x0),) * late-k
  let out = ()
  let starts = kicks
  for i in range(4) {
    // kick 4 starts from wherever the search is after kick 3
    let start = if i < 3 { starts.at(i) } else { (cur.at(0) + 2.85, cur.at(1) - 1.75) }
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

// f evaluated once; every animation step reuses the grids
#let mesh-x = lq.linspace(0, 10.5, num: 150)
#let mesh-y = lq.linspace(0, 7, num: 100)
#let mesh-z = mesh-y.map(y => mesh-x.map(x => f(x, y)))
#let cont-x = lq.linspace(0, 10.5, num: 120)
#let cont-y = lq.linspace(0, 7, num: 80)
#let cont-z = cont-y.map(y => cont-x.map(x => f(x, y)))
// global optimum: lowest grid point, polished by a descent
#let x-glob = {
  let (j, i) = range(mesh-y.len()).map(j => (j, range(mesh-x.len()).sorted(key: i => mesh-z.at(j).at(i)).first()))
    .sorted(key: ((j, i)) => mesh-z.at(j).at(i)).first()
  descend((mesh-x.at(i), mesh-y.at(j))).last()
}
// the landscape with the first n kicks drawn; the best label once all are shown
#let la-fig(n) = lq.diagram(
  width: 19cm, height: 12.6cm,
  xaxis: (hidden: true), yaxis: (hidden: true),
  xlim: (0, 10.5), ylim: (0, 7),
  lq.colormesh(mesh-x, mesh-y, mesh-z, map: (rgb("#3a7cb0"), rgb("#9ecae1"), rgb("#f4f8fc"))),
  lq.contour(cont-x, cont-y, cont-z, levels: range(2, 21).map(i => i / 2), stroke: 0.4pt + white),
  // infeasible regions: cut out of the landscape
  ..holes.map(P => lq.path(..P, fill: white, stroke: 0.8pt + luma(150), closed: true)),
  ..history.slice(0, n).enumerate().map(((i, h)) => (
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
  ..if n == history.len() {
    let b = history.filter(h => h.ok).sorted(key: h => h.fnew).first().path.last()
    (
      lq.place(b.at(0) + 0.35, b.at(1) + 0.35, align: left + bottom, text(size: 13pt, weight: "bold")[best so far]),
      // the deepest well is never visited: the search only knows its best so far
      lq.place(x-glob.at(0), x-glob.at(1), text(size: 18pt, fill: rgb("#ffd33d"), stroke: 0.5pt + black)[★]),
      lq.place(x-glob.at(0) + 1.25, x-glob.at(1) - 0.2, align: bottom + center,
        text(size: 13pt, weight: "bold")[global optimum]),
    )
  },
  lq.place(x0.at(0), x0.at(1) + 0.45, text(size: 13pt, weight: "bold")[start]),
)

#slide[
  #align(center, alternatives(..range(history.len() + 1).map(la-fig)))
]
// Explanation given verbally; uncomment as a right column if needed:
//
//   #set text(size: 15pt)
//   Kick (dashed), then descend; lower $f$ is better.
//   #table(
//     columns: 5, align: right, stroke: none, inset: (x: 5pt, y: 4pt),
//     table.hline(),
//     table.header([kick], [$f("new")$], [$f("cur")$], [$f$ #late-k ago], []),
//     table.hline(stroke: 0.5pt),
//     ..history.enumerate().map(((i, h)) => (
//       [#(i + 1)], r1(h.fnew), r1(h.fcur), r1(h.fold),
//       if h.ok { text(fill: rgb("#1a7f37"))[accept] } else { text(fill: rgb("#cf222e"))[reject] },
//     )).flatten(),
//     table.hline(),
//   )
//   Kick 4 is *worse* than the current and best solution, but no worse than the solution #late-k kicks ago $=>$ accepted. The search can leave a basin; the best is kept separately. Many small basins trap a descent (kicks 1, 2), and deeper ones may never be found.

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

#if show-outlook [
// ======================================================================
= Outlook

== Joint moves by integer programming
Sometimes an entry improves only if *several* demands move together.
- Mixed integer program (MIP) over $approx 60$ demands near a stuck entry, options = direct / 1-waypoint routes (all slots or one slot)
#pause
- Loads are linear: $u'_k = u_k + sum_j Delta_(k j) x_j$
#pause
- Constraints force a *lexicographic improvement*: nothing above the target level rises, nothing below reaches it, at least one entry leaves the level
#pause
- Objective picks the improvement clearing the most entries
#pause
- Last 30% of time: *large neighborhood search* (LNS) re-solving this MIP with randomized demand sets (blocking entries)
#todo[only if time is left, otherwise one line]

== The joint-move MIP
// model as in docs/lex.typ, section "Joint moves by integer programming"
#slide(composer: (1.25fr, 1fr))[
  #set text(size: 16pt)
  $
    min quad & sum_k y_k + 0.001 sum_j x_j \
    "s.t." quad & sum_(j in "opt"(d)) x_j <= 1 && "each demand" d \
    & R_tau + sum_j beta_(tau j) x_j <= B_tau && "each transition" tau \
    & u'_k < g_k + epsilon && "if" g_k > g_0 \
    & u'_k < g_0 && "if" g_k < g_0 \
    & u'_k < g_0 + epsilon thin y_k && "if" g_k = g_0 \
    & sum_(k : g_k = g_0) y_k <= Y - 1 \
    & x, y "binary", quad u'_k = u_k + sum_j Delta_(k j) x_j
  $
][
  #set text(size: 14pt)
  - $x_j$: option $j$ applied (direct or 1-waypoint route, all slots or one slot); no option $=>$ keep current routes
  - $k = (tau, a)$: an entry, $u_k$ its utilization, $Delta_(k j)$ the change option $j$ causes
  - $g_k$: $u_k$ truncated to 6 decimals (its *level*), $g_0$: level of the target, $epsilon = 10^(-6)$
  - $y_k$: entry $k$ at level $g_0$ may stay there; $Y$ such entries
  - $beta_(tau j)$: budget option $j$ uses at transition $tau$, $R_tau$ used, $B_tau$ limit
  - Objective: clear most entries from level $g_0$, then move few demands
  #pause
  #v(0.3em)
  Any feasible solution is a *lexicographic improvement*: nothing above $g_0$ goes up a level, nothing below climbs to $g_0$, and at least one entry leaves level $g_0$.
]

== The MIP on the toy (slot 2)
// numbers from the exact ECMP flows on data/toy with (B, D), (B, E) down, volumes A -> F 100, C -> F 50;
// current routes <A, D, F> and <C, G, F> are a local optimum for single moves (checked by enumeration)
#let mip-cur = (("A", "C", 1 / 3), ("C", "E", 0.375), ("E", "D", 0.5), ("D", "F", 0.5), ("E", "G", 0.25), ("G", "F", 0.25))
#let mip-new = (("A", "C", 1 / 3), ("C", "E", 0.375), ("E", "D", 0.375), ("D", "F", 0.375), ("E", "G", 0.375), ("G", "F", 0.375))
#slide(composer: (1fr, 1.35fr))[
  #align(center, alternatives(
    toy(k: 2.1, metrics: false, down: (("B", "D"), ("B", "E")), loads: mip-cur, demands: (("A", "F", 100), ("C", "F", 50))),
    toy(k: 2.1, metrics: false, down: (("B", "D"), ("B", "E")), loads: mip-new, demands: (("A", "F", 100), ("C", "F", 50))),
  ))
  #set text(size: 14pt)
  Current: $A -> F$ via $D$, $C -> F$ via $G$. Options:
  - $x_1$: $A -> F$ direct
  - $x_2$: $A -> F$ via $G$
  - $x_3$: $C -> F$ direct
  $g_0 = 0.5$: entries $(E, D)$, $(D, F)$, so $Y = 2$. One slot: no budget rows.
][
  #set text(size: 16pt)
  $
    min quad & y_(E D) + y_(D F) + 0.001 (x_1 + x_2 + x_3) \
    "s.t." quad & x_1 + x_2 <= 1, quad x_3 <= 1 \
    & underbrace(0.5 - 0.25 x_1 - 0.5 x_2 + 0.125 x_3, u'_k\, thin k in {(E, D)\, (D, F)}) < 0.5 + epsilon thin y_k \
    & underbrace(0.25 + 0.25 x_1 + 0.5 x_2 - 0.125 x_3, u'_k\, thin k in {(E, G)\, (G, F)}) < 0.5 \
    & y_(E D) + y_(D F) <= 1 \
    & x, y "binary"
  $
  #pause
  #set text(size: 15pt)
  - No single option works: $x_1$ lifts $(E, G)$, $(G, F)$ to $0.5$; $x_2$ to $0.75$; $x_3$ lifts $(E, D)$, $(D, F)$ to $0.625$
  - Optimum $x_1 = x_3 = 1$, $y = 0$: all four arcs at $0.375$, objective $0.002$
]

== Other ideas
#todo[pick a couple: dominator trees for unavoidable arcs, ...]
]

== Summary
- Lexicographic objective, but moves are scored *exactly* and cheaply with the help of tricks.
- Lower bounds focus the search on what can still improve: *frontier*.
- Local search + pertrubations + budget resets + late acceptance#if show-outlook [ \+ MIP/LNS for joint moves]
#v(0.6em)
// first draft of the take-home message
#block(inset: (left: 0.8em), stroke: (left: 3pt + rgb("#eb811b")))[
  We started out with heavier machinery: one MIP for the whole problem, MIPs
  over a few coordinates at a time, shortest paths in the transitive closure.
  In the end, the method that worked best was the first and simplest one we
  could think of: start from a feasible solution, such as routing every demand
  directly, and keep improving it locally as long as possible. The clever ideas
  survived only as small helpers inside that loop. \
  *Try the simplest idea that works first, only then optimize it.*
]
