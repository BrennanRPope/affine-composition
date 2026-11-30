"""Profile chi-squared of the rolling dial's slope with SN + BAO + CMB (best Om, h, omega_b at each slope)."""
import sys, os, json
import numpy as np
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "4_4_2_10__cmb-test")); import fits as f
SL = [0.0, 0.2, 0.35, 0.45, 0.55, 0.65, 0.75, 0.816, 0.9, 1.0, 1.1]
def one(lam):
    r = f.best("roll", [[0.31, 0.68, 0.0224], [0.32, 0.67, 0.0225]], fixed=lam) if lam > 0 else f.best("lcdm", [[0.31, 0.68, 0.0224]], fixed=0.0)
    return lam, r["total"]
if __name__ == "__main__":
    with ProcessPoolExecutor(6) as ex:
        out = dict(ex.map(one, SL))
    mn = min(out.values())
    for k in SL: print(k, round(out[k] - mn, 2))
    json.dump({str(k): v for k, v in out.items()}, open(os.path.join(HERE, "slope_profile.json"), "w"), indent=1)
