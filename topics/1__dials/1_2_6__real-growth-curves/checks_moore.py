"""Checks: Moore's law and clock speed on the growth dial (tree 1.2.6), group M of the page.

Split from checks.py to keep each script under a second.
Run: python3 tools/run_checks.py topics/1__dials/1_2_6__real-growth-curves/checks_moore.py (numpy, scipy)
"""
import math

import numpy as np

from realgrowth import chips, fit, holdout, aic, MODELS

results = []


def check(name, ok, detail):
    results.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


# ---------------------------------------------------------------- Moore's law and clock speed
tt, Nt = chips("transistors")
ut = np.log(Nt)
tf, Nf = chips("frequency")
uf = np.log(Nf)

# M1 transistors per chip: k = 0 throughout, doubling every 2 years, no break through 2021
pf, _ = fit("fixed dial", tt, ut, 1995.0)
pe, _ = fit("exponential", tt, ut, 1995.0)
Hm = {nm: [holdout(nm, tt, ut, 1995.0, c)[2] for c in (2005, 2010)]
      for nm in ("exponential", "fixed dial", "turning dial", "slowing exponential")}
best = all(Hm["exponential"][i] <= min(v[i] for v in Hm.values()) for i in range(2))
check("M1 transistors: fixed k fits at |k| < 0.01, doubling every 2.0 years; plain k = 0 forecasts best",
      abs(pf[2]) < 0.01 and 1.9 < math.log(2) / pe[1] < 2.1 and best,
      f"k = {pf[2]:+.4f}; doubling {math.log(2) / pe[1]:.2f} years; error after 2005 / 2010: "
      + ", ".join(f"{nm} {v[0]:.2f} / {v[1]:.2f}" for nm, v in Hm.items()))

# M2 clock speed: on k = 0 until 2003, then flat; a fixed k can't level off, a turning k can, logistic best
pe2, _ = fit("exponential", tf[tf <= 2003], uf[tf <= 2003], 1995.0)
gap = math.exp(MODELS["exponential"][0](pe2, np.array([2021.0]), 1995.0)[0] - uf[-1])
Af = {nm: aic(fit(nm, tf, uf, 1995.0)[1], len(tf), MODELS[nm][1])
      for nm in ("exponential", "fixed dial", "turning dial", "logistic")}
check("M2 clock speed leaves k = 0 after 2003; logistic fits best, the turning dial second, any fixed k far behind",
      gap > 50 and Af["logistic"] < Af["turning dial"] < Af["fixed dial"] - 20,
      f"by 2021 the 1971-2003 line is {gap:.0f} times too high; AIC "
      + ", ".join(f"{nm} {v:.1f}" for nm, v in Af.items()))

n_pass = sum(ok for _, ok in results)
print(f"\n{n_pass}/{len(results)} pass")
assert n_pass == len(results)
