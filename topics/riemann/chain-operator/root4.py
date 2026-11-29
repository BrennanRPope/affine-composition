"""Zero 4 again with a bigger matrix: does the miss shrink as the size grows?"""
import json, mpmath as mp
from mayer import matrix
mp.mp.dps = 45
t = mp.zetazero(4) / 2
out = {}
for N in (52,):
    r = mp.findroot(lambda s: mp.det(mp.eye(N) - matrix(s, N)), t + mp.mpc(0.001, 0.001), tol=1e-20)
    out[N] = float(abs(r - t)); print(N, out[N], flush=True)
json.dump(out, open("root4.json", "w"))
