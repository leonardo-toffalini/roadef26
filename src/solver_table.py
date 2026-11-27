"""Check every saved solution of each solver and write docs/solvers.json for docs/solvers.typ.

Each cell is the worst-slot MLU, "infeasible" when the checker rejects the file,
or null when the solver left no file for that instance. "best" is the worst load
of the published best solution (see vs_best.py), or null when none is published.
"""

import json
from concurrent.futures import ThreadPoolExecutor

from compare import DATA, ROOT, check
from vs_best import PHASES, fetch, load_vectors

SOLVERS = {
    # data/*-srpaths.json was overwritten by LP_coord; the LP originals are in out/lp (from commit ce1a86d)
    "LP": lambda name: ROOT / "out" / "lp" / f"{name}-srpaths.json",
    "LP_coord": lambda name: ROOT / "out" / "coord" / f"{name}-srpaths.json",
    "LS": lambda name: ROOT / "out" / "ls" / f"{name}-srpaths.json",
    "LS_closure": lambda name: ROOT / "out" / "ls_closure_optimized" / f"{name}-srpaths.json",
}


def cell(name: str, solver: str):
    path = SOLVERS[solver](name)
    if not path.exists():
        return None
    result = check(f"{name.split('-')[0]}/{name}", path)
    if not result.get("valid"):
        return "infeasible"
    return max(row["mlu"] for row in result["objectives"])


def main() -> None:
    sets = {
        s: sorted(p.name.removesuffix("-scenario.json") for p in (DATA / f"set{s}").glob("*-scenario.json"))
        for s in "ABCX"
    }
    jobs = [(name, solver) for names in sets.values() for name in names for solver in SOLVERS]
    with ThreadPoolExecutor() as pool:
        got = dict(zip(jobs, pool.map(lambda job: cell(*job), jobs)))
    # vectors are sorted worst-first, so [0] is the worst-slot MLU
    best = {name: loads[0] for phase in PHASES for name, _, loads in load_vectors(fetch(phase, False), phase)}
    out = {
        "solvers": list(SOLVERS),
        "sets": {
            s: [{"name": name, "cells": [got[name, solver] for solver in SOLVERS], "best": best.get(name)} for name in names]
            for s, names in sets.items()
        },
    }
    (ROOT / "docs" / "solvers.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
