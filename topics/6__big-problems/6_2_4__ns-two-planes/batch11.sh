#!/bin/bash
# DRAFT. Luo-Hou wall setup, real flow, four grids (M Chebyshev points in r, Nz Fourier points in z).
cd "$(dirname "$0")"
for g in "64 128" "128 256" "256 512" "384 768"; do
  set -- $g
  python3 -W ignore wall.py $1 $2 0.00355 runs/wall/w_m$1_n$2_th1.json > runs/wall/w_m$1_n$2_th1.log 2>&1
  tail -1 runs/wall/w_m$1_n$2_th1.log
done
# added: one more doubling for the grid-closing test (256x512 -> 512x1024)
python3 -W ignore wall.py 512 1024 0.00355 runs/wall/w_m512_n1024_th1.json > runs/wall/w_m512_n1024_th1.log 2>&1
tail -1 runs/wall/w_m512_n1024_th1.log
