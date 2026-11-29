"""|det(1 -/+ L_s)| along Re s = 1/4 (where rho/2 should sit) and Re s = 1/2 (Maass eigenvalues)."""
import json, mpmath as mp
from mayer import matrix
mp.mp.dps = 25
N = 32
res = {}
for sig, lo, hi, npts in ((0.25, 0.5, 16.5, 120), (0.5, 0.5, 16.0, 100)):
    rows = []
    for i in range(npts):
        t = lo + (hi - lo) * i / (npts - 1)
        M = matrix(mp.mpc(sig, t), N); I = mp.eye(N)
        rows.append([t, float(abs(mp.det(I - M))), float(abs(mp.det(I + M)))])
    res[str(sig)] = rows; print(sig, "done", flush=True)
res["gamma_half"] = [float(mp.im(mp.zetazero(n))) / 2 for n in range(1, 6)]
json.dump(res, open("scan.json", "w"))
