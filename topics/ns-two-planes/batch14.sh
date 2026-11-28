#!/bin/bash
# DRAFT. Round 7: viscosity and wall stickiness (slip length ell: 0 sticky ... inf slippery), Luo-Hou start, to t = 0.006.
# Grids 64 and 128 for every setting, then 256 for three stickiness settings. Four at a time, one thread each.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
job() { python3 -W ignore wall_visc.py $1 $2 $3 $4 0.006 runs/visc/v_m$1_nu$3_ell$4.json > runs/visc/v_m$1_nu$3_ell$4.log 2>&1; }
jobs_list=()
for nu in 1e-3 1e-4; do for ell in 0 0.001 0.01 0.1 inf; do for g in "64 128" "128 256"; do jobs_list+=("$g $nu $ell"); done; done; done
for nu in 1e-3 1e-4; do for ell in 0 0.01 inf; do jobs_list+=("256 512 $nu $ell"); done; done
for j in "${jobs_list[@]}"; do
  while [ $(jobs -r | wc -l) -ge 4 ]; do sleep 2; done
  job $j &
done
wait
echo all done
# note: the 256 512 1e-4 inf run was stopped by hand at t ~ 0.0046 (grid gave out at ~0.0037); its json was rebuilt from the log
