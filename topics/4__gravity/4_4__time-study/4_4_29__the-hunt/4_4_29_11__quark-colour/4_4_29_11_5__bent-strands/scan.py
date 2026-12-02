"""Pulls a red strand out of a red + green + blue bunch in a bulge (out to distance d, along for 6, back), and bends
the whole bunch the same way, in a full 3D box (radius 12, length 24, periodic along the strands). Each run is paired
with a reference that has the same holes but no winding, so the holes' own cost drops out. About 20 minutes on four
cores; writes scan_results.json."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import json, multiprocessing as mp, cube
on = lambda z: (0.0, 0.0)
DS = (0.0, 2.0, 4.0, 6.0)
def job(args):
    kind, d, wind = args
    st = [((1, 0, 0), cube.bulge(d)), ((0, 1, 1), on)] if kind == "red out" else [((1, 1, 1), cube.bulge(d))]
    e, _ = cube.run(12, 24.0, st, 3000 if wind else 1000, wind)
    print(kind, d, wind, round(e, 4), flush=True)
    return kind, d, wind, e
if __name__ == "__main__":
    jobs = [(k, d, w) for d in DS for k in ("red out", "bunch out") for w in (True, False) if not (k == "bunch out" and d == 0)]
    with mp.Pool(4) as p: res = p.map(job, sorted(jobs, key=lambda j: -j[2]), chunksize=1)
    out = {}
    for k, d, w, e in res: out.setdefault(k, {}).setdefault(str(d), {})["wound" if w else "holes only"] = e
    out["bunch out"]["0.0"] = out["red out"]["0.0"]
    json.dump(out, open("scan_results.json", "w"), indent=1)
