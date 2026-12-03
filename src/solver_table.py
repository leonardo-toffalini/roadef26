"""Check every saved solution of each solver and write docs/solvers.json for docs/solvers.typ.

Each cell is the worst-slot MLU, "infeasible" when the checker rejects the file,
or null when the solver left no file for that instance. "best" is the worst load
of the published best solution (see vs_best.py), or null when none is published.
Where one is published, "diffs" compares each solver's full worst-first load vector
with it: "tie", or [1-based position of the first difference, ours - published]
at 6 decimals like vs_best.py; null when the solver has no feasible solution.
For setX, "ranks" is each solver's [best, worst] 1-based rank among the qualification
teams (lex/rank.py); the two differ when the log cannot break a tie; null otherwise.
"summary" gives, per solver with any setX solution, its [worst, best] total setX
points and [best, worst] place out of "teams" had it entered the qualification.
"""

import json
import sys
from concurrent.futures import ThreadPoolExecutor

from compare import DATA, ROOT, check
from vs_best import PHASES, fetch, first_diff, load_vector, load_vectors

sys.path.insert(0, str(ROOT / "lex"))
from rank import placement, team_scores, standing  # noqa: E402

SOLVERS = {
    # data/*-srpaths.json was overwritten by LP_coord; the LP originals are in out/lp (from commit ce1a86d)
    "LP": lambda name: ROOT / "out" / "lp" / f"{name}-srpaths.json",
    "LP_coord": lambda name: ROOT / "out" / "coord" / f"{name}-srpaths.json",
    "LS": lambda name: ROOT / "out" / "ls" / f"{name}-srpaths.json",
    "LS_closure": lambda name: ROOT / "out" / "ls_closure_optimized" / f"{name}-srpaths.json",
    # src/sol.cpp, the C++ port of ls_closure_optimized
    "LS_cpp": lambda name: ROOT / "out" / "sol_cpp" / f"{name}-srpaths.json",
    # lex/lex.cpp from scratch, 10 min per setX instance, same settings for all (lex/fair10.sh)
    "Lex": lambda name: ROOT / "lex" / "out_fair" / f"{name}-srpaths.json",
}


def cell(name: str, solver: str, published: dict[str, list[float]]):
    """(worst-slot MLU or marker, first difference from the published vector, setX standing)."""
    path = SOLVERS[solver](name)
    if not path.exists():
        return None, None, None
    result = check(f"{name.split('-')[0]}/{name}", path)
    if not result.get("valid"):
        return "infeasible", None, None
    mlu = max(row["mlu"] for row in result["objectives"])
    if name not in published:
        return mlu, None, None
    loads = load_vector(result)
    diff = first_diff(loads, published[name])
    return mlu, "tie" if diff is None else [diff[0] + 1, round(diff[1], 6)], standing(name, loads) if name.startswith("setX") else None


def main() -> None:
    sets = {
        s: sorted(p.name.removesuffix("-scenario.json") for p in (DATA / f"set{s}").glob("*-scenario.json"))
        for s in "ABCX"
    }
    published = {name: loads for phase in PHASES for name, _, loads in load_vectors(fetch(phase, False), phase)}
    jobs = [(name, solver) for names in sets.values() for name in names for solver in SOLVERS]
    with ThreadPoolExecutor() as pool:
        got = dict(zip(jobs, pool.map(lambda job: cell(*job, published), jobs)))

    def rank(name, solver):
        st = got[name, solver][2]
        return None if st is None else [len(st[1]) + 1, len(st[1]) + len(st[2]) + 1]

    summary = {}
    for solver in SOLVERS:
        standings = {name: got[name, solver][2] for name in sets["X"] if got[name, solver][2] is not None}
        if standings:
            (lo, best), (hi, worst) = placement(standings, False), placement(standings, True)
            summary[solver] = {"points": [lo, hi], "place": [worst, best]}
    out = {
        "solvers": list(SOLVERS),
        "summary": summary,
        "teams": len(team_scores()) + 1,
        "sets": {
            s: [
                {
                    "name": name,
                    "cells": [got[name, solver][0] for solver in SOLVERS],
                    # vectors are sorted worst-first, so [0] is the worst-slot MLU
                    "best": published[name][0] if name in published else None,
                    "loads": len(published[name]) if name in published else None,
                    "diffs": [got[name, solver][1] for solver in SOLVERS],
                    "ranks": [rank(name, solver) for solver in SOLVERS],
                }
                for name in names
            ]
            for s, names in sets.items()
        },
    }
    (ROOT / "docs" / "solvers.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
