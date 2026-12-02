"""Runs every configuration for the three-coil page and saves scan_results.json (about 15 minutes; run by hand);
moves.py then adds the let-go snapshots. Nothing is held: strands move freely, the frozen edge fixes each bunch's total winding.
Lone entries are [energy per unit length, total winding read on a loop near the edge, flux in whole turns]."""
import json, numpy as np, tri
from tri import R_, G_, B_, bar, tri3, config, zeros
row = lambda cs, d=3.0: [(c, (d * (i - (len(cs) - 1) / 2), 0.0)) for i, c in enumerate(cs)]
BUNCH = {"quark r": [(R_, (0.0, 0.0))], "baryon rgb": list(zip((R_, G_, B_), tri3(4.0))),
         "three red": list(zip((R_, R_, R_), tri3(4.0))), "diquark rg": row((R_, G_)),
         "meson r rbar": row((R_, bar(R_))), "meson r gbar": row((R_, bar(G_)))}
out = {"lone": {}}
for R in (8, 12, 18, 27):
    out["lone"][R] = {k: config(R, v, hold=False) for k, v in BUNCH.items()}
    print("lone", R, {k: (round(v[0], 4), v[1], round(v[2], 3)) for k, v in out["lone"][R].items()}, flush=True)
json.dump(out, open("scan_results.json", "w"), indent=1)
# then run moves.py for the let-go snapshots
