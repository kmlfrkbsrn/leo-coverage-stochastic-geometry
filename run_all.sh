#!/usr/bin/env bash
# Regenerates every figure into figures/ (PNG + CSV). About 30-35 min on a laptop CPU.
set -e
cd "$(dirname "$0")"
for s in fig01_constellations.py fig03_coverage_vs_threshold.py fig04_rate_vs_K.py \
         fig05_coverage_vs_K.py fig06_07_walker_coverage.py fig08_11_latitude.py \
         fig09_10_walker_rate.py fig12_13_altitude.py \
         ext01_failures.py ext02_dimensioning.py; do
  echo "== $s"
  python3 "$s"
done
