"""Profile the coupling beta (lam, Om, h, omega_b free at each beta) on SN + BAO + CMB. Run: python3 -I fits.py"""
import sys, os, json
import numpy as np
from scipy.optimize import minimize
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import model as m
BETAS = [0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.1, 0.15]
def fit_beta(beta, lam_fixed=None):
    def f(v):
        lam = v[3] if lam_fixed is None else lam_fixed
        return m.total([v[0], v[1], v[2], abs(lam), beta])[0]
    starts = [[0.313, 0.674, 0.0225, 0.55], [0.30, 0.69, 0.0224, 0.3], [0.32, 0.66, 0.0226, 0.8]]
    if lam_fixed is not None: starts = [s[:3] for s in starts]
    best = min((minimize(f, s, method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-3, "maxiter": 3000}) for s in starts), key=lambda r: r.fun)
    v = list(best.x); lam = abs(v[3]) if lam_fixed is None else lam_fixed
    return m.total([v[0], v[1], v[2], lam, beta])[1]
def job(args):
    beta, lf = args; return (beta, lf, fit_beta(beta, lf))
if __name__ == "__main__":
    tasks = [(b, None) for b in BETAS] + [(b, 1e-9) for b in [0.0, 0.03, 0.05, 0.08]]
    with ProcessPoolExecutor(8) as ex:
        out = list(ex.map(job, tasks))
    res = {"lam_free": {}, "lam_zero": {}}
    for b, lf, r in out:
        res["lam_free" if lf is None else "lam_zero"][str(b)] = r
    mn = min(r["total"] for r in res["lam_free"].values())
    for k, r in res["lam_free"].items(): print("beta", k, "lam", round(r["lam"], 3), "dchi2", round(r["total"] - mn, 2), "Om", round(r["Om"], 3), "h", round(r["h"], 3))
    for k, r in res["lam_zero"].items(): print("lam0 beta", k, "dchi2", round(r["total"] - mn, 2))
    json.dump(res, open(os.path.join(HERE, "fits.json"), "w"), indent=1)
