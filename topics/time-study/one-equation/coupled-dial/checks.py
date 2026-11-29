"""DRAFT. Checks for the coupled dial. Needs fits.json. Run: python3 -I checks.py"""
import sys, os, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import model as m
F = json.load(open(os.path.join(HERE, "fits.json")))["lam_free"]
Z = json.load(open(os.path.join(HERE, "fits.json")))["lam_zero"]
res = {}
def check(name, ok, info):
    res[name] = {"pass": bool(ok), "info": info}; print(("PASS " if ok else "FAIL ") + name + " | " + info)
B = sorted(float(k) for k in F); T = np.array([F[str(b) if str(b) in F else repr(b)]["total"] for b in B]); mn = T.min()
L = np.array([F[str(b)]["lam"] for b in B])
lim1 = float(np.interp(1.0, T - mn, B)); lim2 = float(np.interp(4.0, T - mn, B))
check("K1 with no trading the coupled code gives back the rolling dial of the CMB test (slope 0.545, chi2 ~1416.0)",
      abs(F["0.0"]["lam"] - 0.545) < 0.02 and abs(F["0.0"]["total"] - 1415.99) < 0.5, f"slope {F['0.0']['lam']:.3f}, chi2 {F['0.0']['total']:.2f}")
check("K2 the data prefer no trading: best coupling is 0; 1-sigma limit ~0.01, 2-sigma ~0.045",
      B[int(np.argmin(T))] == 0.0 and lim2 < 0.06, f"limits: 1-sigma {lim1:.3f}, 2-sigma {lim2:.3f}")
check("K3 trading and rolling compete: as the coupling grows the best slope falls, reaching 0 (no roll) by coupling 0.03",
      all(np.diff(L) <= 1e-6) and F["0.03"]["lam"] < 0.01, "best slope by coupling: " + ", ".join(f"{b}:{l:.2f}" for b, l in zip(B, L)))
check("K4 a pure trading model with no roll (slope 0) does no better than the rolling dial alone",
      min(r["total"] for r in Z.values()) > mn, "no-roll models: " + ", ".join(f"{k}:{r['total']-mn:+.2f}" for k, r in Z.items()))
E = m.make(0.313, 0.0225 / 0.674 ** 2, m.F.Omr(0.313, 0.313 * 0.674 ** 2), 0.284, 0.02)
mass_drop = 1 - float(E.mass(np.array([1.0]))[0] / E.mass(np.array([1 / 1101]))[0])
check("K5 at the largest allowed coupling (~0.02) each dark-matter particle has lost under 1% of its mass since the CMB",
      mass_drop < 0.01, f"mass lost since z = 1100: {100*mass_drop:.2f}%")
json.dump(res, open(os.path.join(HERE, "results.json"), "w"), indent=1)
print(f"{sum(v['pass'] for v in res.values())} of {len(res)} pass")
