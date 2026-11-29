#!/bin/bash
# DRAFT. Push-back dial in the Luo-Hou wall setup (wall_dial.py), three grids.
cd "$(dirname "$0")"
for g in "64 128" "128 256" "256 512"; do
  set -- $g
  for th in 0 0.5 0.8 0.9 0.95 1; do
    python3 -W ignore wall_dial.py $1 $2 $th 0.00355 runs/wall/d_m$1_n$2_th$th.json > runs/wall/d_m$1_n$2_th$th.log 2>&1
    echo "$1 $2 $th $(tail -1 runs/wall/d_m$1_n$2_th$th.log)"
  done
done
