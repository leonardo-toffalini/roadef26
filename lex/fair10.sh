#!/bin/bash
# Competition-fair run: every setX instance from scratch (--fresh, no warm start),
# 10 min wall per instance on all cores (1 seed x 10 threads), lex defaults for every
# instance plus -p 50 -m 50, the tested setup (first descent capped at 35% of the time, then kicks). Same settings for all
# instances: in the competition the instances are not known in advance.
# Results go to lex/out_fair/ so the stored lex/out/ bests are untouched and the rank is the fresh run.
# -t 570 leaves room for loading, the lower bounds and a MIP solve overrunning the limit.
cd "$(dirname "$0")/.." || exit 1
rm -rf lex/out_fair  # a leftover file would count as "existing" and could hide a worse fresh run
caffeinate -i bash -c '
for i in $(seq -w 1 12); do
  name=setX-$i
  echo "=== $(date +%T) $name"
  s=$(date +%s)
  python3 lex/multi.py "data/setX/$name" -n 1 -t 570 --fresh -o "lex/out_fair/$name-srpaths.json" -- -p 50 -m 50
  echo "wall $(( $(date +%s) - s )) s"
  python3 lex/rank.py "$name" "lex/out_fair/$name-srpaths.json"
done
echo "=== $(date +%T) done"
' >> lex/logs/fair10.log 2>&1
