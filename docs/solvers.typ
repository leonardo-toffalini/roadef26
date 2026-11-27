#set page(paper: "a4", margin: 2cm)
#set text(size: 10pt)

#let data = json("solvers.json")
#let solvers = data.solvers

= Solver comparison

Each cell is the worst-slot maximum link utilization (MLU) reported by the
checker, lower is better. The best value among our solvers in each row is *bold*.
_Published_ is the best solution published by the challenge (sprint results for
set A, qualification results for set X), truncated to 6 decimals; it is not
counted when choosing the bold value.
#sym.dash.en means the solver returned no solution for that instance;
#sym.crossmark means its solution was rejected by the checker as infeasible.

#let fmt(c, best) = {
  if c == none { sym.dash.en }
  else if type(c) == str { sym.crossmark }
  else {
    let r = str(calc.round(c, digits: 4))
    let parts = r.split(".")
    let s = parts.at(0) + "." + (parts.at(1, default: "") + "0000").slice(0, 4)
    if calc.abs(c - best) < 1e-6 { strong(s) } else { s }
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
