#!/bin/bash
# DRAFT. Round 7 side check: does the stickiness threshold move with the width of the start's wall layer (eps)? 128 grid, viscosity 0.001.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for a in "0.01 0.005" "0.1 0.005" "0.03 0.02" "0.03 0.005"; do set -- $a
  python3 -W ignore wall_visc.py 128 256 1e-3 $1 0.006 runs/visc/e_m128_nu1e-3_ell$1_eps$2.json $2 > runs/visc/e_m128_nu1e-3_ell$1_eps$2.log 2>&1 &
done; wait
