"""Adds the flat separation cost (straight strands, radius-12 box) to scan_results.json and saves side views (the x-z
plane through the strands) of the red strand pulled out 6 and of the whole bunch bent 6, as snapshots.npz. About 5 min."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import json, multiprocessing as mp, numpy as np, cube
on = lambda z: (0.0, 0.0)
XS = [0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
def view(kind):
    st = [((1, 0, 0), cube.bulge(6.0)), ((0, 1, 1), on)] if kind == "red out" else [((1, 1, 1), cube.bulge(6.0))]
    _, (B, psi, th) = cube.run(12, 24.0, st, 3000)
    j = B.N // 2
    return kind, abs(psi[:, :, j, :]).astype(np.float16), B.X[:, j].astype(np.float32), B.Z.astype(np.float32)
if __name__ == "__main__":
    with mp.Pool(3) as p:
        a = p.apply_async(cube.separation, (XS, 12)); views = p.map(view, ["red out", "bunch out"]); S = a.get()
    out = json.load(open("scan_results.json")); out["flat separation"] = dict(zip(map(str, XS), S))
    json.dump(out, open("scan_results.json", "w"), indent=1)
    np.savez_compressed("snapshots.npz", **{k: v for k, v, _, _ in views}, x=views[0][2], z=views[0][3])
    print({k: round(v, 4) for k, v in out["flat separation"].items()})
