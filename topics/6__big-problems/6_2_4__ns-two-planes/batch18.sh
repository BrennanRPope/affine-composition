#!/bin/bash
# DRAFT round 9b: plane-by-plane video of the zero-gap mirror sheet, with the twist between neighbouring planes (layers.py). Frames go to /tmp/snaps (not kept).
cd "$(dirname "$0")/runs/layers"; export OMP_NUM_THREADS=1 WORKERS=4; mkdir -p /tmp/snaps
SNAPS=0,0.95,1.6,2.0 SNAPDIR=/tmp/snaps python3 ../../../layers.py 128 0 -1 1 2.4 V_n128_g0_s-1.json > V_n128_g0_s-1.log 2>&1; tail -1 V_n128_g0_s-1.log
python3 ../../../layers.py 64 0 -1 1 2.4 V_n64_g0_s-1.json > V_n64_g0_s-1.log 2>&1; tail -1 V_n64_g0_s-1.log
python3 ../../../layers.py 128 -1 1 1 2.4 V_n128_g-1_s1.json > V_n128_g-1_s1.log 2>&1; tail -1 V_n128_g-1_s1.log
