#!/bin/bash
# DRAFT round 10a: Miller's restricted Euler on our grid (miller.py). From runs/miller.
cd "$(dirname "$0")/runs/miller"
python3 ../../../miller.py coeffs 24 coeffs24.json
WORKERS=4 python3 ../../../miller.py grid 64 2.4 grid_n64.json > grid_n64.log 2>&1
# 128³ to t = 1 only (about 15 minutes); 64³ already covers the whole run to 2.4
WORKERS=4 python3 ../../../miller.py grid 128 1.0 grid_n128.json > grid_n128.log 2>&1
