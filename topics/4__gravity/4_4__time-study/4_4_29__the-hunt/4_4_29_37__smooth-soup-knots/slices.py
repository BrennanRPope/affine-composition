"""4.4.29.37: cut the saved fields into the small pieces the pictures need -> knot_slices.npz.
Usage: python3 slices.py field_80_0.1_1.0_1.6.npy field_80_0.1_0.0_1.6.npy  (k4 = 1 knot, k4 = 0 collapse; h = 0.1)
For the first field it also keeps two preimage loops (where n points south, and where n points along +x):
for a Hopf charge of one, the two loops link once."""
import numpy as np, sys
from knots import *

h = 0.1
out = {}
for tag, path, k4 in [("knot", sys.argv[1], 1.0), ("bare", sys.argv[2], 0.0)]:
    n = np.load(path).astype(np.float64)
    N = n.shape[1]; m = N//2
    e = density(n, h, 1.0, k4)
    out[tag + "_n3_xz"] = n[2][:, m, :].astype(np.float32)
    out[tag + "_e_xz"] = e[:, m, :].astype(np.float32)
    out[tag + "_N"] = N
    if tag == "knot":
        X, Y, Z = grid(N, h)
        for name, target in [("south", (0, 0, -1)), ("east", (1, 0, 0))]:
            t = np.array(target, float)[:, None, None, None]
            sel = dot(n, t) > 0.97
            pts = np.stack([X[sel], Y[sel], Z[sel]], 1)
            out["loop_" + name] = pts[:: max(1, len(pts)//1500)].astype(np.float32)
np.savez_compressed("knot_slices.npz", **out)
print({k: np.shape(v) for k, v in out.items()})
