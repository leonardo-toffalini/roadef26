"""Rank a setX solution against the qualification teams.

Usage: python3 lex/rank.py setX-01 lex/out/setX-01-srpaths.json

The published loads_vector.csv only has the best team's vector. The organizers'
log has, for every pair of teams, the first differing load and both values.
With the best team's comparisons we know, for each team T, where T leaves the
best vector and its value there; that places our vector against T exactly
unless we leave the best vector at the same load with the same value.
Values are compared truncated to 6 decimals, as the CSV and the log print them.
"""

import re
import sys
import urllib.request
from functools import cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from compare import ROOT, check  # noqa: E402
from vs_best import fetch, load_vector, load_vectors, trunc6  # noqa: E402

LOG = ROOT / "results" / "qualification" / "log"
LOG_URL = "https://gitlab.com/Orange-OpenSource/network-optimization-tools/challenge-roadef-2026/-/raw/main/qualification_results/log"
R = 15


@cache  # the log is 5 MB and solver_table.py reads it once per instance and solver
def log_lines() -> list[str]:
    if not LOG.exists():
        urllib.request.urlretrieve(LOG_URL, LOG)
    return LOG.read_text().splitlines()


@cache
def team_scores() -> dict[str, dict[int, int]]:
    """Every team's score on every instance, as the organizers computed it."""
    out, team, inst = {}, None, None
    for line in log_lines():
        if m := re.search(r"Computing scores for team (\w+)", line):
            team = m[1]
        elif m := re.search(r"^\[qualif_score\] INFO   Instance (\d+):", line):
            inst = int(m[1])
        elif m := re.search(r"--> rank \d+ ; score (\d+)", line):
            out.setdefault(team, {})[inst] = int(m[1])
    return out


@cache
def comparisons(best_team: str, instance: int) -> dict[str, tuple | str]:
    """Best team's view of every other team on one instance."""
    out, team, inst = {}, None, None
    for line in log_lines():
        if m := re.search(r"Computing scores for team (\w+)", line):
            team = m[1]
        elif m := re.search(r"^\[qualif_score\] INFO   Instance (\d+):", line):
            inst = int(m[1])
        elif team == best_team and inst == instance:
            if m := re.search(r"than team (\w+) \(load number (\d+): ([\d.e-]+) [<>] ([\d.e-]+)\)", line):
                out[m[1]] = (int(m[2]) - 1, float(m[4]))
            elif m := re.search(r"equal with team (\w+): both valid", line):
                out[m[1]] = "eq"
            elif m := re.search(r"than team (\w+): valid solution against invalid", line):
                out[m[1]] = "invalid"
    return out


@cache
def published() -> dict[str, tuple[str, list[float]]]:
    """Best team and its truncated vector for each setX instance."""
    rows = load_vectors(fetch("qualification", False), "qualification")
    return {n: (t, [trunc6(x) for x in v]) for n, t, v in rows}


def standing(name: str, loads: list[float]) -> tuple[int | None, list[str], list[str]]:
    """First index where loads leaves the best vector (None on a tie), teams strictly better, teams undecided."""
    ours = [trunc6(x) for x in loads]
    best_team, best = published()[name]
    d = next((i for i, (x, y) in enumerate(zip(ours, best)) if x != y), None)
    if d is not None and ours[d] < best[d]:
        return d, [], []  # the best vector is lex-smallest of all teams, so beating it beats everyone
    better, unsure = [best_team] if d is not None else [], []
    for team, c in comparisons(best_team, int(name.split("-")[1])).items():
        if c == "invalid":
            continue
        if c == "eq" or d is None:
            if c == "eq" and d is not None:
                better.append(team)
            continue
        k, theirs = c
        if k > d or (k == d and trunc6(theirs) < ours[d]):
            better.append(team)
        elif k == d and trunc6(theirs) == ours[d]:
            unsure.append(team)
    return d, better, unsure


def placement(standings: dict[str, tuple], optimistic: bool) -> tuple[int, int]:
    """(our total points, our place) had we entered with these setX standings.

    Each team we beat on an instance drops one rank there, so loses a point if it had any.
    Undecided teams count as beaten when optimistic, as ahead of us otherwise.
    """
    scores = team_scores()
    totals = {t: sum(s.values()) for t, s in scores.items()}
    ours = 0
    for name, (d, better, unsure) in standings.items():
        inst = int(name.split("-")[1])
        ahead = set(better) if optimistic else set(better) | set(unsure)
        ours += max(0, R - len(ahead))
        tied = set()
        if d is None:  # tie with the best vector: ties with the best team and its equals
            best_team = published()[name][0]
            tied = {best_team} | {t for t, c in comparisons(best_team, inst).items() if c == "eq"}
        for t, s in scores.items():
            if t not in ahead and t not in tied and s.get(inst, 0) > 0:
                totals[t] -= 1
    return ours, 1 + sum(total > ours for total in totals.values())


def main() -> None:
    name, path = sys.argv[1], Path(sys.argv[2])
    result = check(f"setX/{name}", path)
    if not result.get("valid"):
        raise SystemExit("solution is not valid")
    ours = [trunc6(x) for x in load_vector(result)]
    best_team, best = published()[name]
    d, better, unsure = standing(name, ours)
    print(f"first difference from best ({best_team}): "
          + ("none, tie with the best" if d is None else f"load {d + 1}: ours {ours[d]:.6f}, best {best[d]:.6f}"))
    print(f"{len(better)} teams strictly better -> rank {len(better) + 1}, score {max(0, R - len(better))}")
    if unsure:
        print(f"undecided against {len(unsure)} teams (same value at the same load): {' '.join(unsure)}")


if __name__ == "__main__":
    main()
