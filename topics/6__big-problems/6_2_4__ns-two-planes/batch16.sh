#!/bin/bash
# DRAFT. Round 8: Hou's (2021) Navier-Stokes candidate (no-slip wall far away, action on the axis), viscosity 5e-4, grids 64-512.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for g in "64 128" "128 256" "256 512" "384 768"; do set -- $g
  python3 -W ignore wall_visc.py $1 $2 5e-4 0 0.0023 runs/hou/h_m$1.json hou > runs/hou/h_m$1.log 2>&1 &
done; wait
python3 -W ignore wall_visc.py 512 1024 5e-4 0 0.0023 runs/hou/h_m512.json hou > runs/hou/h_m512.log 2>&1
# note: stopped by hand after the 384 run reached t ~ 0.00227 (it had parted from the 256 grid at ~0.00221); its json was
# rebuilt from the log, and the 512 run was not done (kept lean).
