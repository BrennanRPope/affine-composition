"""The full scan behind scan_results.json (about 10 minutes; run by hand, not a check).
Row turned 0..165 degrees in 15-degree steps on all three grids at h = 0.5 (4000 steps each),
then the axis and diagonal grids at their best and worst angles for cell sizes h = 0.35, 0.5, 0.7."""
import json, grain
scan = {}
for k in ("001", "110", "111"):
    G = grain.Grid(k)
    scan[k] = [{kk: r[kk] for kk in ("start", "energy", "angle", "sep")}
               for r in (grain.run(k, a, 4000, G)[0] for a in range(0, 180, 15))]
hs = {}
for hh, steps in ((0.35, 8000), (0.5, 12000), (0.7, 6000)):
    grain.h = hh; out = {}
    for k, angs in (("001", (0.0, 45.0)), ("111", (0.0, 30.0))):
        G = grain.Grid(k)
        for a in angs:
            r = grain.run(k, a, steps, G)[0]; out[f"{k}@{a}"] = (r["energy"], r["angle"])
    hs[str(hh)] = out
grain.h = 0.5
json.dump({"note": "h = 0.5, 4000 relaxation steps per angle (scan); h scan: 0.35 (8000 steps), 0.5 (12000), 0.7 (6000)",
           "scan": scan, "h_scan": hs}, open("scan_results.json", "w"), indent=1)
