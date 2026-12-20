#!/bin/sh
# Run in a writable directory containing the companion files.
set -eu
python3 -B check-omitted2.py
python3 -B enumerate-all-fill2.py
node pair.cjs
node refine.cjs --tight
node finish.cjs
node clauses.cjs refine-1.json
python3 -B replay-linear.py main
node shelf.cjs
node finish.cjs --finish
python3 -B replay-linear.py tight0
node clauses.cjs triple-weights.json
python3 -B replay-linear.py tight1
node clauses.cjs triple-step-1.json
python3 -B replay-linear.py final
echo 'PASS full E12 low-bridge ordinary comparison'
