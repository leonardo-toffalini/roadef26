#set page(paper: "a4", margin: 2cm)
#set text(size: 10pt)

#let data = json("solvers.json")
#let solvers = data.solvers

= Solver comparison

Each cell is the worst-slot maximum link utilization (MLU) reported by the
checker, lower is better. The best value among our solvers in each row is *bold*.
_Published_ is the best solution published by the challenge (sprint results for
set A, qualification results for set X), truncated to 6 decimals; it is not
counted when choosing the bold value. _Lex_ is run on set X only: from scratch,
10 minutes per instance, with the same settings for every instance (`lex/fair10.sh`).

For sets with published results, a second table compares the whole load vector:
every (link, time slot) utilization sorted worst-first, which is the order the
challenge ranks by. A cell \#_k_: _δ_ means the vectors agree on the first
_k_#sym.minus\1 loads and differ at position _k_ by _δ_ = ours #sym.minus published,
at the 6 decimals the published files keep.
#text(fill: rgb("#1a7f37"))[Green] (_δ_ < 0) beats the published solution,
#text(fill: rgb("#cf222e"))[red] (_δ_ > 0) loses to it, and = is an exact tie.
#sym.dash.en means the solver returned no solution for that instance;
#sym.crossmark means its solution was rejected by the checker as infeasible.
For set X, the number in parentheses under each cell is the rank that solution would have had among
the qualification teams (`lex/rank.py`); a range such as (5–9) means the
organizers' log cannot break a tie with some teams.
Above the set X table, _points_ is the qualification score a solver would have
earned (15 for first place on an instance, one less per place, never below 0) and
_place_ is where that total would have ranked; the other teams lose the points
they would have lost to it. Ranges come from those unbroken ties.

// fixed number of decimals; str() alone drops trailing zeros
#let fixed(x, digits) = {
  let r = str(calc.round(calc.abs(x), digits: digits))
  let parts = r.split(".")
  parts.at(0) + "." + (parts.at(1, default: "") + "0" * digits).slice(0, digits)
}

#let fmt(c, best) = {
  if c == none { sym.dash.en }
  else if type(c) == str { sym.crossmark }
  else {
    let s = fixed(c, 4)
    if calc.abs(c - best) < 1e-6 { strong(s) } else { s }
  }
}

// "tie", or (position, ours - published); rank is none or (best, worst)
#let diff(d, rank) = {
  let r = if rank == none { [] } else {
    let (lo, hi) = rank
    [\ #text(fill: luma(100))[(#lo#if hi != lo [–#hi])]]
  }
  if d == none { sym.dash.en }
  else if d == "tie" { [=#r] }
  else {
    let (k, gap) = d
    let sign = if gap < 0 { sym.minus } else { [+] }
    // ~ keeps "#k: δ" on one line; the rank goes on the next
    [#text(fill: if gap < 0 { rgb("#1a7f37") } else { rgb("#cf222e") })[\##k:~#sign#fixed(gap, 6)]#r]
  }
}

#for (set-name, rows) in data.sets [
  == Set #set-name
  #let solved = solvers.enumerate().map(((i, _)) => rows.filter(r => type(r.cells.at(i)) == float).len())
  #table(
    columns: (auto,) + (1fr,) * (solvers.len() + 1),
    align: (left,) + (right,) * (solvers.len() + 1),
    stroke: none,
    table.hline(),
    table.header([*Instance*], ..solvers.map(s => strong(s)), [*_Published_*]),
    table.hline(stroke: 0.5pt),
    ..rows.map(r => {
      let nums = r.cells.filter(c => type(c) == float)
      let best = if nums.len() > 0 { calc.min(..nums) } else { 0 }
      ([#r.name], ..r.cells.map(c => fmt(c, best)), emph(fmt(r.best, -1)))
    }).flatten(),
    table.hline(stroke: 0.5pt),
    [_solved_], ..solved.map(n => [_#n / #rows.len()_]), [_#rows.filter(r => r.best != none).len() / #rows.len()_],
    table.hline(),
  )
]

#pagebreak()
= First difference from published

#set text(size: 9pt)  // six "#k: δ" columns overflow at 10pt
#for (set-name, rows) in data.sets [
  #let compared = rows.filter(r => r.best != none)
  #if compared.len() > 0 [
    == Set #set-name
    #let span((a, b)) = if a == b [#a] else [#a–#b]
    #if set-name == "X" [
      #table(
        columns: 3,
        align: (left, right, right),
        stroke: none,
        table.hline(),
        table.header([*Solver*], [*Points*], [*Place*]),
        table.hline(stroke: 0.5pt),
        ..data.summary.pairs().map(((name, x)) => ([#name], span(x.points), [#span(x.place) / #data.teams])).flatten(),
        table.hline(),
      )
    ]
    #table(
      columns: (auto,) + (1fr,) * solvers.len() + (auto,),
      align: (left,) + (right,) * (solvers.len() + 1),
      stroke: none,
      table.hline(),
      table.header([*Instance*], ..solvers.map(s => strong(s)), [*Loads*]),
      table.hline(stroke: 0.5pt),
      ..compared.map(r => ([#r.name], ..r.diffs.zip(r.ranks).map(((d, k)) => diff(d, k)), [#r.loads])).flatten(),
      table.hline(stroke: 0.5pt),
      [_beats / ties / loses_],
      ..solvers.enumerate().map(((i, _)) => {
        let ds = compared.map(r => r.diffs.at(i)).filter(d => d != none)
        let win = ds.filter(d => d != "tie" and d.at(1) < 0).len()
        let tie = ds.filter(d => d == "tie").len()
        [_#win / #tie / #(ds.len() - win - tie)_]
      }),
      [],
      table.hline(),
    )
  ]
]
