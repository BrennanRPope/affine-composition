"""Let-go snapshots (strands free to move) for the three-coil page; adds "moves" to scan_results.json, writes snapshots.npz."""
import json, numpy as np, tri
from tri import R_, G_, B_, bar, tri3, config, zeros
BUNCH = {"baryon rgb": list(zip((R_, G_, B_), tri3(4.0))), "three red": list(zip((R_, R_, R_), tri3(4.0))),
         "meson r rbar": [(R_, (-3.0, 0.0)), (bar(R_), (3.0, 0.0))]}
S = json.load(open("scan_results.json")); S["moves"] = {}; snaps = {}
for k, st in BUNCH.items():
    G, psi, ph = config(14, st, 0, hold=False, out=True); S["moves"][k] = []; prev = 0
    for s in (0, 150, 600, 3000):
        if s: psi, ph = tri.relax_pinned(G, psi, ph, [], s - prev)
        prev = s; snaps[f"{k}|{s}"] = abs(psi).astype(np.float16)
        S["moves"][k].append({"step": s, "energy": G.energy(psi, ph), "zeros": [zeros(G, psi, a) for a in range(3)]})
    print(k, [(m["step"], round(m["energy"], 3), [[tuple(round(v, 1) for v in z) for z in zz] for zz in m["zeros"]]) for m in S["moves"][k]], flush=True)
snaps["X"], snaps["Y"] = G.X.astype(np.float32), G.Y.astype(np.float32)
np.savez_compressed("snapshots.npz", **snaps); json.dump(S, open("scan_results.json", "w"), indent=1)
