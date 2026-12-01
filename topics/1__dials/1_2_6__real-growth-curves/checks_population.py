"""Checks: world population on the growth dial (tree 1.2.6), group P of the page.

Split from checks.py to keep each script under a second.
Run: python3 tools/run_checks.py topics/1__dials/1_2_6__real-growth-curves/checks_population.py (numpy, scipy)
"""
import math

import numpy as np
from scipy.optimize import brentq

from realgrowth import population, fit, holdout, aic, local_dial, leaves_curve, MODELS

results = []


def check(name, ok, detail):
    results.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


# where Kapitza's k = 1 - 2x arccot x crosses zero (check D3 in checks.py)
x0 = brentq(lambda v: 1 - 2 * v * (math.pi / 2 - math.atan(v)), 0.1, 1.0)

# ---------------------------------------------------------------- world population
tp, Np = population()
up = np.log(Np)

# P1 1750-1960 sits on one fixed k near -1 (von Foerster's doomsday curve); the data leave it by 1965
when, miss, p1 = leaves_curve("fixed dial", tp, up, 1960.0, 1960, 0.05)
wall = 1960 - math.exp(-p1[1]) / p1[2]
check("P1 population 1750-1960: fixed k near -1, a wall this century, and the data leave by 1965",
      -1.1 < p1[2] < -0.9 and 2020 < wall < 2050 and when == 1965,
      f"k = {p1[2]:.3f}, wall {wall:.0f}; first 5% miss in {when:.0f} ({miss * 100:+.1f}%)")

# P2 the dial read off the data: negative before 1960, crossing zero in the late 1960s, positive since
ta, Na = population(annual=True)
ts, es, kt, kv = local_dial(ta, np.log(Na), 10)
emin = ts[int(np.nanargmin(es))]
early_E = np.diff(tp[tp <= 1960]) / np.diff(up[tp <= 1960])
early_k = (early_E[-1] - early_E[0]) / (0.5 * (tp[4] + tp[5]) - 0.5 * (tp[0] + tp[1]))
check("P2 k read off the data: about -1 to 1960, crosses 0 near 1967, positive in every decade since",
      -1.2 < early_k < -0.6 and 1962 <= emin <= 1972 and np.all(kv > 0),
      f"mean k 1775-1955 = {early_k:.2f}; shortest e-folding time {np.nanmin(es):.0f} years, centred on {emin:.0f}; "
      f"k since then {kv.min():.2f} to {kv.max():.2f}")

# P3 the whole record: a turning k earns its extra number against a fixed k, not against Kapitza
fits = {nm: fit(nm, tp, up, 1960.0) for nm in ("fixed dial", "turning dial", "logistic", "Kapitza")}
A = {nm: aic(rms, len(tp), MODELS[nm][1]) for nm, (_, rms) in fits.items()}
check("P3 whole record: turning k beats fixed k by far; Kapitza (3 numbers) edges the turning dial (4)",
      A["fixed dial"] - A["turning dial"] > 10 and A["Kapitza"] < A["turning dial"] and A["logistic"] > A["fixed dial"],
      "rms / AIC: " + ", ".join(f"{nm} {fits[nm][1] * 100:.1f}% / {A[nm]:.1f}" for nm in A))

# P4 held out: nothing sees the turn before it happens; once it has, the turning dial matches Kapitza
H = {(nm, c): holdout(nm, tp, up, 1960.0, c)[2] for nm in A for c in (1980, 2005)}
check("P4 hold-out: fitted to 1980 the dial curves hit their wall; fitted to 2005 the turning dial beats "
      "fixed k and logistic and trails Kapitza",
      math.isinf(H["fixed dial", 1980]) and math.isinf(H["turning dial", 1980])
      and H["turning dial", 2005] < min(H["fixed dial", 2005], H["logistic", 2005])
      and H["Kapitza", 2005] < H["turning dial", 2005],
      "error after 2005: " + ", ".join(f"{nm} {H[nm, 2005] * 100:.0f}%" for nm in A))

# P5 both fitted turns come late: fitted to levels, they put k = 0 decades after the data do
q = fits["turning dial"][0]
turn_year = 1960 - q[2] / q[3]
rk = fits["Kapitza"][0]
kap_year = rk[2] - x0 * math.exp(rk[1])
check("P5 fitted to the level of N, both turning models put the turn 15 to 30 years after the data's",
      turn_year - emin > 10 and kap_year - emin > 10,
      f"k = 0 in {turn_year:.0f} (turning dial), {kap_year:.0f} (Kapitza), {emin:.0f} (data)")

n_pass = sum(ok for _, ok in results)
print(f"\n{n_pass}/{len(results)} pass")
assert n_pass == len(results)
