"""Runs every configuration for the binding page and saves scan_results.json (about 10 minutes; run by hand).
Each entry is [energy per unit length, windings read back round each strand]."""
import json, binding as B
from grain import Grid
cfg = lambda R, strands: B.config(Grid("001", R), strands, B.STEPS)
odd, anti, full = (0, 1), (0, -1), (1, 1)
out = {"lone": {}, "qqbar": {}, "quark_pull": {}, "full_pull": {}}
for R in (8, 12, 18, 27):
    out["lone"][R] = {"odd": cfg(R, [(odd, (0.0, 0.0))]), "full": cfg(R, [(full, (0.0, 0.0))]),
                      "three_odd": cfg(R, [(odd, (-1.5, 0.0)), (odd, (0.0, 0.0)), (odd, (1.5, 0.0))])}
    print("lone", R, out["lone"][R], flush=True)
for R, ds in ((16, (2, 3, 4, 6, 8)), (24, (2, 3, 4, 6, 8, 12))):
    out["qqbar"][R] = {d: cfg(R, [(odd, (-d / 2, 0.0)), (anti, (d / 2, 0.0))]) for d in ds}
    out["quark_pull"][R] = {d: cfg(R, [(full, (-1.0, 0.0)), (full, (1.0, 0.0)), (odd, (0.0, d))]) for d in (1,) + ds}
    out["full_pull"][R] = {d: cfg(R, [(full, (-1.0, 0.0)), (full, (1.0, 0.0)), (full, (0.0, d))]) for d in (1,) + ds}
    print("R", R, {k: {d: round(v[0], 4) for d, v in out[k][R].items()} for k in ("qqbar", "quark_pull", "full_pull")}, flush=True)
json.dump(out, open("scan_results.json", "w"), indent=1)
