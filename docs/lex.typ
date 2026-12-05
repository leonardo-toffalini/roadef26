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

The network is a directed graph with arc capacities $c_a$. Time is split into
slots $tau = 1, dots, T$, and in each slot some links may be down, so every
slot has its own graph $G_tau$. A demand $d$ goes from a source $s_d$ to a sink
$t_d$ with volume $v_(d,tau)$ in slot $tau$. It is routed by segment routing:
we choose a list of at most $S - 1$ waypoints, and between consecutive
waypoints the traffic follows the shortest paths between the two waypoints, and
is split evenly where multiple shortest paths diverge (ECMP). Routes may differ
from slot to slot, but each change between consecutive slots costs budget, the
size of the symmetric difference between the waypoints, and the budget per
transition is limited.

Every pair (slot $tau$, arc $a$) has a utilization $u_(tau,a)$, the total load
from all demands on $a$ in slot $tau$ divided by $c_a$. The objective is the
vector of all $u_(tau,a)$ sorted worst-first, compared lexicographically, with
values truncated to 6 decimals as the official scorer does.

Two facts make this objective tractable. First, once a slot's topology is
fixed, the ECMP flow of one unit from $x$ to $y$ is a fixed vector $phi_(x y)$
(its utilization on each arc), so a route's load is the sum of its segments'
vectors scaled by the demand's volume, and loads of different demands add up.
Second, a move changes only a few entries. For multisets of equal size,
$"sort"(U union X)$ versus $"sort"(U union Y)$ compares the same way as
$"sort"(X)$ versus $"sort"(Y)$, so a move is scored *exactly* by comparing the
old and new values of the entries it touches. This allows us to always compare
a move exactly on the real objective in a reasonable time.

= Lower bounds: unavoidable arcs

Some loads cannot be lowered by any routing. Fix a slot $tau$ and a demand from
$s$ to $t$. An arc $a$ is *unavoidable* for this demand if deleting $a$ from
the slot's graph $G_tau$ makes $t$ unreachable from $s$, i.e. every directed
path (not just the shortests) from $s$ to $t$ uses $a$. Waypoints can steer
traffic onto any path, so only these arcs are forced, but every route, and
every ECMP branch of it, crosses them. Let $X_(a, tau)$ be the set of demands
where the arc $a$ is unavoidable in $G_tau$. Hence for every feasible solution
$
  u_(tau,a) >= L B_(tau,a) = sum_(d in X_(a, tau)) v_(d,tau) / c_a .
$

// These arcs are found with dominators. In a graph with
// a start node $s$, a node $x$ *dominates* $t$ if every path from $s$ to $t$
// passes through $x$; the dominators of $t$ form a chain that the dominator tree
// gives directly. Subdividing every arc with a middle node turns the question
// about arcs into one about nodes: $a$ is unavoidable exactly when its middle
// node dominates $t$. One dominator tree per source and topology serves all
// demands from that source.

An entry already at its bound cannot improve, so the search treats it as
*settled* and skips it. The first unsettled entry in worst-first order is the
*frontier*; the search effort is spent from there on.

= Descent with single-demand moves

The descent walks the entries worst-first from the frontier. For an entry
$(tau_0, a_0)$ it tries to re-route one of the demands that load it, so that
the demand's load on $(tau_0, a_0)$ drops and the whole vector becomes
lexicographically smaller. A new route is applied either in all slots, which
costs no budget, or in slot $tau_0$ only, which costs budget and is allowed
only if enough is left. We call a demand *split* if it does not use the same
route in every slot. The split is over time: within one slot a demand always
has a single waypoint list. A split demand pays budget at every transition
where its route changes, while a demand that is not split pays nothing. The
candidate routes that are tried are the following (from cheap to expensive):

+ the direct route and every route with exactly one waypoint ($O(n)$ routes)
+ routes with two waypoints, where the first waypoint is one of the $k$ best
  single waypoints ($O(n k)$ routes)
+ if no demand on the entry has an improving move, a *route generator* (below)
  for the few largest demands on the entry.

The best improving move of the first demand that has one is applied, the
entries are re-sorted, and the walk restarts. The descent ends at a local
optimum: no entry among the first 400 unsettled ones has an improving move.

*The route generator.* It searches routes with up to $S$ segments that the scan
cannot reach. Consider the graph on the nodes with an edge $x -> y$ whenever
$y$ is reachable from $x$ in slot $tau_0$; each edge is one segment and a route
is a path of at most $S$ edges from $s$ to $t$. Let $b_a$ be the *background*
utilization of arc $a$ in slot $tau_0$, that is $u_(tau_0,a)$ with the demand's
current route removed, and let $h_1, dots, h_5$ be the five hottest arcs below
$a_0$. The length of an edge is the vector $ ell(x, y) = (phi_(x y)(a_0), thin
phi_(x y)(h_1), thin dots, thin phi_(x y)(h_5), thin sum_a 16 thin b_a^(15)
thin phi_(x y)(a)), $ and lengths add along a path and are compared
lexicographically. The first component is the load the segment puts on the
target arc, the next five the load on the arcs most likely to rise above it.
The last orders everything else. It is a linear surrogate for the lexicographic
order: minimizing $sum_a u_a^p$ for large $p$ behaves like lex-minimization,
because the largest entries dominate. The exact change that a load $phi$ causes
on an arc, $ (b + phi)^(16) - b^(16) = 16 thin b^(15) phi + binom(16, 2) b^(14)
phi^2 + dots , $ is not additive over segments, but its linear part is: with
$b$ fixed, $16 thin b^(15)$ is a constant price per unit of load on that arc,
and it grows steeply with how hot the arc already is. Edges that alone would
lift some arc to the target's level ($b_a + v thin phi_(x y)(a) >=
u_(tau_0,a_0)$) are removed, since no route using them can be improving.

Paths are found by a hop-layered Bellman–Ford: layer $h$ holds, for each node,
the best walks from $s$ with exactly $h$ edges, and layer $h + 1$ is built only
by extending layer $h$ by one edge. Keeping layers apart enforces the segment
limit, which a single-label Dijkstra cannot do: a cheaper path to a node may
use too many edges to continue, while a costlier one with fewer edges would
still reach $t$. Each node keeps its 3 best labels per layer, which gives the
exact 3 best walks per node and layer. The labels that reach $t$ in all layers
are merged and the 8 shortest become candidate routes, each then judged by the
exact lexicographic comparison.

= Joint moves by integer programming

Sometimes an entry can only improve if several demands move together. For a
stuck entry near the frontier, a mixed integer program (solved by CPLEX)
re-routes about 60 demands at once: those on the entry and on its neighbours in
the worst-first order. Each of them gets a list of options: the direct route
and every one-waypoint route, in all slots or in a single slot where the demand
is on one of these entries. A demand that is currently split across slots may
also take one of its current routes in every slot, and up to 20 further split
demands get only this last kind of option, so that they can give budget back.

Every option $j$ has effects that are known in advance: it changes the
utilization of entry $k = (tau, a)$ by $Delta_(k j)$, and the budget used at
the transition into slot $tau$ by $beta_(tau j)$. The binary variable $x_j$
says whether option $j$ is applied; a demand with no option applied keeps its
current routes. Since loads add up, the new utilization of entry $k$ is linear
in $x$: $ u'_k = u_k + sum_j Delta_(k j) x_j . $ Let $epsilon = 10^(-6)$, let
the *level* $g_k$ of an entry be $u_k$ truncated to 6 decimals, and let $g_0$
be the level of the target entry. A second binary variable $y_k$, one for each
entry at level $g_0$ that some option touches, says whether that entry is
allowed to stay at this level. With $Y$ the number of such entries, $R_tau$ the
budget currently used and $B_tau$ the budget limit, the model is $ min quad &
sum_k y_k + 0.001 sum_j x_j \ "s.t." quad & sum_(j in "options"(d)) x_j <= 1 &&
quad "for each demand" d \ & R_tau + sum_j beta_(tau j) x_j <= B_tau && quad
"for each transition" tau \ & u'_k < g_k + epsilon && quad "if" g_k > g_0
"(does not go up a level)" \ & u'_k < g_0 && quad "if" g_k < g_0 "(stays below
the target)" \ & u'_k < g_0 + epsilon thin y_k && quad "if" g_k = g_0 \ &
sum_(k : g_k = g_0) y_k <= Y - 1, && quad x, y "binary." $ The strict
inequalities are implemented with a small margin. Any feasible solution is a
lexicographic improvement: nothing above $g_0$ gets worse, nothing from below
climbs to $g_0$, and at least one entry drops out of level $g_0$. The objective
only chooses among the improvements: it clears as many entries from level $g_0$
as possible, with a small penalty that favours moving few demands. As a
safeguard, the result is still checked with the exact comparison before it is
kept.

If no improving solution is found, the entry is marked *stuck* and treated as
settled until its load changes or a budget reset (next section) clears the
mark. This is a heuristic decision, not a proof of optimality: the model
contains only some of the demands and routes, and CPLEX stops after 10 seconds,
so the mark may also mean that it ran out of time.

= Escaping local optima

At a local optimum the solution is perturbed and the descent runs again
(iterated local search):

- *Kick:* five demands get random routes, ignoring the objective. Each one is
  found by picking a random entry $(tau, a)$ among the 30 hottest from the
frontier on, then a random demand that loads arc $a$ in slot $tau$. Its new
route has one or two random waypoints. If this route is valid in every slot,
the demand takes it in all slots, which costs no budget. Otherwise (a link that
is down in some slot makes it impossible there) the demand takes it only in
slot $tau$, provided it is valid there and the budget allows it; if not, the
draw is repeated.
- *Budget reset:* every fifth perturbation, the first included, replaces the
  kick by undoing the splits. Each split demand is put on one route in all
slots: among its current routes that are valid in every slot, the one it uses
in the most slots. For example, a demand that uses route $P$ everywhere except
for $Q$ in slot 24 pays for the switch to $Q$ and for the switch back; after
the reset it uses $P$ everywhere and both payments are freed. A demand with no
such route stays split.

The reset helps because the descent may spend budget early on splits that only
improve minor entries, and a top entry may need that budget later. No single
move can give it back: undoing a split makes the minor entry worse without yet
helping the top one, so the move is rejected. The reset undoes all splits at
once, and the next descent, which starts from the worst entries, gives them the
first claim on the freed budget. The stuck marks are cleared too, since an
entry may have been stuck only for lack of budget.

The new local optimum is accepted if it is no worse than the current one, or no
worse than the current one of ten perturbations ago (*late acceptance*);
otherwise the search returns to the current solution. This lets the search pass
through slightly worse optima for a while. The best solution seen is kept
separately.

= Large neighborhood search

The last 30% of the time is spent on a *large neighborhood search* (LNS), which
starts from the best solution found so far. It uses the same MIP as the joint
moves: each call targets a single bad entry and re-routes about 60 demands to
bring it down, while all other demands stay fixed. The loop is:

+ take the next target, one of the worst entries that is marked stuck but still
  above its lower bound;
+ choose about 60 demands: the largest ones on the target and a partly random
  set of others that may have to move too;
+ solve the MIP for these demands;
+ if it finds an improvement, keep it and run a short descent to repair the
  area around the move. Either way, go on to the next target, and start over
after the last one until time runs out.

The main difference from the joint moves is how the demands are chosen. There
the choice is deterministic, so after a failure, calling the MIP again on the
same solution would pose the same problem again. Here each visit to an entry
tries a different combination, and one of them may work where the earlier ones
did not. There are no kicks in this phase and a worse solution is never
accepted, so the best solution can only improve.

*Choosing the demands.* The set starts with the 20 largest demands on the
target. Next come demands on *blocking* entries. These are the entries that
would rise to the target's level or above if one of the target's five largest
demands were moved away through a single waypoint, so their demands are the
ones that have to make room. Blocking entries are drawn at random, favouring
those that block more often. Any places left are filled with random demands
from the entries around the target.
