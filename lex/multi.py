"""Run lex/lex with several seeds in parallel and keep the lex-best solution.

Usage: python3 lex/multi.py data/setA/setA-02 [-n 4] [-t 120] [-o out.json] [-- extra lex args]

Each seed runs as its own process (cores split evenly between them), starting from
the solution already at the output path unless --fresh, logging to lex/logs/<name>-seed<s>.log. The results,
plus the solution already at the output path if there is one, are re-checked with
the checker and compared on the worst-first load vector truncated to 6 decimals
(exact values break ties). The best one is written to the output path, so a run
never replaces a better earlier solution.
"""

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from compare import DATA, check  # noqa: E402
from vs_best import PHASES, fetch, first_diff, load_vector, load_vectors, trunc6  # noqa: E402


def key(path: Path, instance: str):
    """Sort key of a solution: smaller is better; None if invalid."""
    result = check(instance, path)
    loads = load_vector(result)
    return None if loads is None else ([trunc6(x) for x in loads], loads)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("base", help="instance path without suffix, e.g. data/setA/setA-02")
    p.add_argument("-n", type=int, default=4, help="number of seeds")
    p.add_argument("-t", type=float, default=120, help="seconds per run")
    p.add_argument("-o", help="output path (default lex/out/<name>-srpaths.json)")
    p.add_argument("--first-seed", type=int, default=1)
    p.add_argument("--fresh", action="store_true", help="start from direct routes, not from the existing solution")
    p.add_argument("extra", nargs="*", help="more lex arguments, after --")
    a = p.parse_args()

    base = Path(a.base).resolve()
    name = base.name
    instance = str(base.relative_to(DATA))
    out = Path(a.o) if a.o else ROOT / "lex" / "out" / f"{name}-srpaths.json"
    jobs = max(1, (os.cpu_count() or 1) // a.n)
    tmp = Path(tempfile.mkdtemp(prefix=f"lex-{name}-"))
    logs = ROOT / "lex" / "logs"
    seeds = list(range(a.first_seed, a.first_seed + a.n))

    def run(seed: int) -> Path:
        path = tmp / f"seed{seed}.json"
        init = ["-i", str(out)] if out.exists() and not a.fresh else []
        cmd = [str(ROOT / "lex" / "lex"), "-t", str(a.t), "-j", str(jobs), "-s", str(seed), "-o", str(path), *init, *a.extra, str(base)]
        logs.mkdir(exist_ok=True)
        with open(logs / f"{name}-seed{seed}.log", "w") as log:
            subprocess.run(cmd, cwd=ROOT, stdout=log, check=True)
        return path

    print(f"{name}: {a.n} seeds x {a.t:g} s, {jobs} thread(s) each", flush=True)
    with ThreadPoolExecutor(a.n) as pool:
        paths = list(pool.map(run, seeds))

    candidates = [(f"seed {s}", path) for s, path in zip(seeds, paths)]
    if out.exists():
        candidates.append(("existing", out))
    published = {n: v for ph in PHASES for n, _, v in load_vectors(fetch(ph, False), ph)}

    def describe(k) -> str:
        if k is None:
            return "invalid"
        if name not in published:
            return f"worst load {k[0][0]:.6f}"
        d = first_diff(k[1], published[name])
        return "ties the published best" if d is None else f"first diff vs published best #{d[0] + 1}: {d[1]:+.6f}"

    scored = []
    for label, path in candidates:
        k = key(path, instance)
        scored.append((label, path, k))
        print(f"  {label:9s} {describe(k)}")
    valid = [s for s in scored if s[2] is not None]
    if not valid:
        raise SystemExit("no valid solution")
    label, path, _ = min(valid, key=lambda s: s[2])
    if path != out:
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, out)
    print(f"best: {label} -> {out}")
    shutil.rmtree(tmp)


if __name__ == "__main__":
    main()
