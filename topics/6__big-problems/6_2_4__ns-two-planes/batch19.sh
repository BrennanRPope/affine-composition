#!/bin/bash
# DRAFT round 9c: plane -> volume dial (DIM 2 = plane plus a thin scatter of other modes, 3 = full volume), zero-gap mirror sheet, Euler, T = 2.4.
# DIM = 3 is the round 9b runs V_n128_g0_s-1.json / V_n64_g0_s-1.json (same code path).
cd "$(dirname "$0")/runs/layers"; export OMP_NUM_THREADS=1 WORKERS=4
for D in 2 2.25 2.5 2.75; do for n in 64 128; do
  DIM=$D python3 ../../../layers.py $n 0 -1 1 2.4 D_n${n}_d$D.json > D_n${n}_d$D.log 2>&1; tail -1 D_n${n}_d$D.log
done; done
# cross sections for the picture (frames to /tmp/snaps, not kept): same runs at 128 with frames at t = 0, 1.0, 1.6, 2.0
mkdir -p /tmp/snaps/dim; for D in 2 2.25 2.5 2.75 3; do
  DIM=$D SNAPS=0,1.0,1.6,2.0 SNAPDIR=/tmp/snaps/dim python3 ../../../layers.py 128 0 -1 1 2.05 /tmp/snaps/dim/run_d$D.json > /dev/null 2>&1
  for f in /tmp/snaps/dim/snap_n128_g0_s-1_t*.npz; do case "$f" in *_d*) ;; *) mv "$f" "${f%.npz}_d$D.npz";; esac; done
done
