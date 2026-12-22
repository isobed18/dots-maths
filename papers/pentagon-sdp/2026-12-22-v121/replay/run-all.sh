#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
for f in check-*.py; do
  case "$f" in
    check-e11-broad-strip.py|check-e11-pair.py|check-e11-projections-and-forced.py|check-e11-high-order.py|check-e11-exactly-two.py|check-e11-forbidden-triples.py|check-e38-full-ordinary.py)
      python3 -B -S "$f" eleven-cut-screen.py ;;
    *) python3 -B -S "$f" ;;
  esac
done
