#!/bin/bash
# DRAFT round 9: parallel planes (layers.py). 128^3 main runs, 64^3 grid check, Euler, T = 3, every start scaled to top speed 1.
cd "$(dirname "$0")/runs/layers"; export OMP_NUM_THREADS=1 WORKERS=4
run() { python3 ../../../layers.py $1 $2 $3 $4 3 L_n$1_g$2_s$3_k$4.json > L_n$1_g$2_s$3_k$4.log 2>&1; tail -1 L_n$1_g$2_s$3_k$4.log; }
for g in -1 1.0 0.5 0.25 0; do run 64 $g -1 1; done
run 128 -1 1 1
for g in 1.0 0.5 0.25; do run 128 $g 1 1; done
for g in 1.0 0.5 0.25 0; do run 128 $g -1 1; done
for g in 1.0 0.25; do run 128 $g 1 0; run 128 $g -1 0; done
cd "$(dirname "$0")/runs/layers"; OMP_NUM_THREADS=1 WORKERS=4 python3 ../../../layers.py 256 0 -1 1 2 L_n256_g0_s-1_k1.json > L_n256_g0_s-1_k1.log 2>&1; tail -1 L_n256_g0_s-1_k1.log  # grid check of the zero-gap limit (added after batch17)
