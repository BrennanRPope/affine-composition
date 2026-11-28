#!/bin/bash
# DRAFT note: stopped after theta 1; the 512 run at theta 0.9 listed below was not done.
# DRAFT. Push-back dial in the wall setup on the 512 grid (one more doubling for the grid test).
cd "$(dirname "$0")"
for th in 0 0.5 0.8 1 0.9; do
  python3 -W ignore wall_dial.py 512 1024 $th 0.00355 runs/wall/d_m512_n1024_th$th.json > runs/wall/d_m512_n1024_th$th.log 2>&1
  echo "512 1024 $th $(tail -1 runs/wall/d_m512_n1024_th$th.log)"
done
