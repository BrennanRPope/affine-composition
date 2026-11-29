"""Robustness: our distance formulas give l_A 0.1% high for Planck's own LCDM best fit (301.79 vs 301.47).
Recalibrate l_A by that factor and refit LCDM and the horizon-sized dial (c = 1 and free c)."""
import sys, os, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import fits as f
Om, h, ob = 0.3153, 0.6736, 0.02237; om = Om * h * h
_, lA_p, _ = f.cmb_obs(f.E_lcdm(Om, f.Omr(Om, om)), Om, om, ob)
k = 301.471 / lA_p
orig = f.cmb_obs
f.cmb_obs = lambda E, Om, om, ob: (lambda r: (r[0], r[1] * k, r[2]))(orig(E, Om, om, ob))
base = [[0.31, 0.68, 0.0224], [0.29, 0.70, 0.0223]]
out = {"lA_factor": k,
       "lcdm": f.best("lcdm", base, fixed=0.0),
       "hde_c1": f.best("hde", base, fixed=1.0),
       "hde_free": f.best("hde", [x + [1.0] for x in base] + [x + [0.7] for x in base])}
for kk in ("lcdm", "hde_c1", "hde_free"):
    print(kk, round(out[kk]["total"], 2), out[kk]["extra"])
json.dump(out, open(os.path.join(HERE, "robust.json"), "w"), indent=1)
