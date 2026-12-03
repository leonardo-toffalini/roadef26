#set page(paper: "a4", margin: (x: 2cm, y: 1.8cm), numbering: "1")
#set text(size: 10pt)
#set par(justify: true)
#set heading(numbering: "1.")
#show heading: set block(above: 1em, below: 0.6em)

#align(center)[
  #text(size: 14pt, weight: "bold")[Exact lexicographic local search for segment routing]
  #v(-0.4em)
  #text(size: 9pt)[`lex/lex.cpp`]
]

= Problem and objective

The network is a directed graph with arc capacities $c_a$. Time is split into slots $tau = 1, dots, T$, and in each slot some links may be down, so every slot has its own topology. A demand $d$ goes from a source $s_d$ to a sink $t_d$ with volume $v_(d,tau)$ in slot $tau$. It is routed by segment routing: we choose a list of at most $S - 1$ waypoints, and between consecutive waypoints the traffic follows the ECMP shortest paths of that slot. Routes may differ from slot to slot, but each change between consecutive slots costs budget, and the budget per transition is limited.

Every pair (slot $tau$, arc $a$) has a utilization $u_(tau,a)$, the total load from all demands on $a$ in slot $tau$ divided by $c_a$. The objective is the vector of all $u_(tau,a)$ sorted worst-first, compared lexicographically, with values truncated to 6 decimals as the official scorer does.

Two facts make this objective tractable. First, once a slot's topology is fixed, the ECMP flow of one unit from $x$ to $y$ is a fixed vector $phi_(x y)$ (its utilization on each arc), so a route's load is the sum of its segments' vectors scaled by the volume, and loads of different demands add up. Second, a move changes only a few entries. For multisets of equal size, $"sort"(U union X)$ versus $"sort"(U union Y)$ compares the same way as $"sort"(X)$ versus $"sort"(Y)$, so a move is scored *exactly* by comparing the old and new values of the entries it touches. No weighted surrogate is ever used to accept a move.

= Lower bounds: unavoidable arcs

Some loads cannot be lowered by any routing. Fix a slot $tau$ and a demand from $s$ to $t$. An arc $a$ is *unavoidable* for this demand if deleting $a$ from the slot's topology makes $t$ unreachable from $s$, i.e. every directed path from $s$ to $t$ uses $a$. Waypoints can steer traffic onto any path, so only these arcs are forced; but every route, and every ECMP branch of it, crosses them. Hence for every feasible solution
$
  u_(tau,a) >= L B_(tau,a) = sum_(d : a "unavoidable for" (s_d, t_d) "in slot" tau) v_(d,tau) / c_a .
$
These arcs are found with dominators. In a graph with a start node $s$, a node $x$ *dominates* $t$ if every path from $s$ to $t$ passes through $x$; the dominators of $t$ form a chain that the dominator tree gives directly. Subdividing every arc with a middle node turns the question about arcs into one about nodes: $a$ is unavoidable exactly when its middle node dominates $t$. One dominator tree per source and topology serves all demands from that source.

An entry already at its bound cannot improve, so the search treats it as *settled* and skips it. The first unsettled entry in worst-first order is the *frontier*; the search effort is spent from there on.

= Descent with single-demand moves

The descent walks the entries worst-first from the frontier. For an entry $(tau_0, a_0)$ it tries to re-route one of the demands that load it, so that the demand's load on $(tau_0, a_0)$ drops and the whole vector becomes lexicographically smaller. A new route is applied either in all slots, which costs no budget, or in slot $tau_0$ only, which splits the demand across slots and costs budget (checked). Candidate routes are tried from cheap to expensive:

+ the direct route and every route with one waypoint;
+ routes with two waypoints, built on the four single waypoints that load $a_0$ least;
+ if no demand on the entry has an improving move, a *route generator* (below) for the few largest demands on the entry.

The best improving move of the first demand that has one is applied, the entries are re-sorted, and the walk restarts. The descent ends at a local optimum: no entry among the first few dozen unsettled ones has an improving move.

*The route generator.* It searches routes with up to $S$ segments that the scan cannot reach. Consider the graph on the nodes with an edge $x -> y$ whenever $y$ is reachable from $x$ in slot $tau_0$; each edge is one segment and a route is a path of at most $S$ edges from $s$ to $t$. Let $b_a$ be the *background* utilization of arc $a$ in slot $tau_0$, that is $u_(tau_0,a)$ with the demand's current route removed, and let $h_1, dots, h_5$ be the five hottest arcs below $a_0$. The length of an edge is the vector
$
  ell(x, y) = (phi_(x y)(a_0), thin phi_(x y)(h_1), thin dots, thin phi_(x y)(h_5), thin sum_a 16 thin b_a^(15) thin phi_(x y)(a)),
$
and lengths add along a path and are compared lexicographically. The first component is the load the segment puts on the target arc, the next five the load on the arcs most likely to rise above it. The last orders everything else. It is a linear surrogate for the lexicographic order: minimizing $sum_a u_a^p$ for large $p$ behaves like lex-minimization, because the largest entries dominate. The exact change that a load $phi$ causes on an arc,
$
  (b + phi)^(16) - b^(16) = 16 thin b^(15) phi + binom(16, 2) b^(14) phi^2 + dots ,
$
is not additive over segments, but its linear part is: with $b$ fixed, $16 thin b^(15)$ is a constant price per unit of load on that arc, and it grows steeply with how hot the arc already is. Edges that alone would lift some arc to the target's level ($b_a + v thin phi_(x y)(a) >= u_(tau_0,a_0)$) are removed, since no route using them can be improving.

Paths are found by a hop-layered Bellman–Ford: layer $h$ holds, for each node, the best walks from $s$ with exactly $h$ edges, and layer $h + 1$ is built only by extending layer $h$ by one edge. Keeping layers apart enforces the segment limit, which a single-label Dijkstra cannot do: a cheaper path to a node may use too many edges to continue, while a costlier one with fewer edges would still reach $t$. Each node keeps its 3 best labels per layer, which gives the exact 3 best walks per node and layer. The labels that reach $t$ in all layers are merged and the 8 shortest become candidate routes, each then judged by the exact lexicographic comparison.

= Joint moves by integer programming

Sometimes an entry can only improve if several demands move together. For a stuck entry near the frontier a mixed integer program (solved by CPLEX) re-routes about 60 demands at once: those on the entry and on its neighbours in the worst-first order, plus some that hold budget. Each demand gets a menu: the direct route and every one-waypoint route, in all slots or in a single hot slot, or one of its current routes in every slot. A binary variable picks at most one menu item per demand; loads and budget use are linear in these choices.

The lexicographic improvement is written as linear constraints around the target's 6-decimal level $g_0$: entries above $g_0$ may not climb to a higher level, entries below $g_0$ must stay below it, and fewer entries than now may remain at $g_0$ (a binary per entry marks those that do). Together these force a lex-smaller vector. If the MIP finds no solution, the entry is marked *proven stuck* and treated as settled until its load changes. The proof holds only for the demands and menus the model contained, which the last phase exploits.

= Escaping local optima

At a local optimum the solution is perturbed and the descent runs again (iterated local search):

- *Kick:* a few demands on the hottest unsettled entries get random routes with one or two random waypoints, ignoring the objective.
- *Budget reset:* every fifth perturbation, the first included, every split demand is instead put back on a single route in all slots. Splits made early for minor entries hold budget that a top entry may need later, and no single move gives it back.

The new local optimum is accepted if it is no worse than the current one, or no worse than the current one of ten perturbations ago (*late acceptance*); otherwise the search returns to the current solution. This lets the search pass through slightly worse optima for a while. The best solution seen is kept separately.

= Large neighborhood search

For the last 30% of the time the search returns to the best solution and runs a *large neighborhood search*: it cycles over the top entries that are still above their lower bound, frees a set of demands (the 20 largest on the entry and a random sample from the entries around it), and lets the MIP re-route them jointly. Because the sample is random, a later call can find a move where an earlier one proved the entry stuck for a different set of demands. Each success is followed by a short descent to repair the area around the move.
