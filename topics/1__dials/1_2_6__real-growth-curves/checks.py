"""Checks: real growth curves on the growth dial (tree 1.2.6).

The growth dial (1.2.5) is dN/dt = r N^(1 - k), the law a o_k b = a + b + k ab read as growth in time.
Write E = 1/(d ln N/dt), the e-folding time. Three groups, matching the page: the dial in the e-folding
plane (D). World population (P) is in checks_population.py and Moore's law with clock speed (M) in
checks_moore.py, so that each script runs in under a second.
Run: python3 tools/run_checks.py topics/1__dials/1_2_6__real-growth-curves/checks.py
(numpy, scipy, sympy; about a second)
"""
import math

import numpy as np
import sympy as sp

from realgrowth import turning_dial, turning_E

results = []


def check(name, ok, detail):
    results.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


t, k, r, a, x, tau = sp.symbols("t k r alpha x tau", real=True)

# ---------------------------------------------------------------- the dial in the e-folding plane
# D1 on the growth dial the e-folding time is a straight line with slope k
N = (1 + k * r * t) ** (1 / k)
E = sp.simplify(1 / sp.diff(sp.log(N), t))
check("D1 N = (1 + k r t)^(1/k) has E = 1/r + k t, so dE/dt = k", sp.simplify(E - (1 / r + k * t)) == 0
      and sp.simplify(sp.diff(E, t) - k) == 0, f"E = {E}")

# D2 k read off any curve is 1 - N N''/N'^2; a power law t^alpha reads k = 1/alpha (degree m at k = 1/m)
f = sp.Function("N")(t)
kform = sp.simplify(sp.diff(f / sp.diff(f, t), t))
same = sp.simplify(kform - (1 - f * sp.diff(f, t, 2) / sp.diff(f, t) ** 2)) == 0
pw = sp.simplify((1 - f * sp.diff(f, t, 2) / sp.diff(f, t) ** 2).subs(f, t ** a).doit())
check("D2 dE/dt = 1 - N N''/N'^2 for any curve; N = t^alpha gives k = 1/alpha", same and sp.simplify(pw - 1 / a) == 0,
      f"power law: k = {pw}")

# D3 Kapitza's model N = (C/tau) arccot((T - t)/tau) is a turning dial with k = 1 - 2x arccot x
C, T = sp.symbols("C T", positive=True)
acot = sp.pi / 2 - sp.atan((T - t) / tau)
Nk = C / tau * acot
kk = sp.simplify(sp.diff(Nk / sp.diff(Nk, t), t))
xs = (T - t) / tau
target = 1 - 2 * xs * acot
diff_ok = sp.simplify(kk - target) == 0
kf = lambda v: 1 - 2 * v * (math.pi / 2 - math.atan(v))
far_past = round(kf(1e4), 6)  # 1 - 2x arccot x = -1 + 2/(3x^2) + ...
lo, hi = 0.1, 1.0  # bisection: kf(0.1) > 0 > kf(1)
for _ in range(60):
    lo, hi = ((lo + hi) / 2, hi) if kf((lo + hi) / 2) > 0 else (lo, (lo + hi) / 2)
x0 = (lo + hi) / 2
late = [1 - 2 * v * (math.pi / 2 - math.atan(v)) for v in (-10.0, -20.0)]
check("D3 Kapitza 1996 is a turning dial: k = 1 - 2x arccot x, x = (T - t)/tau",
      diff_ok and far_past == -1 and abs(late[1] - late[0] - 20 * math.pi) < 0.01,
      f"k -> {far_past} long before T (von Foerster), k = 1 at T, k = 0 at x = {x0:.3f}, then k rises by "
      f"about 2 pi per tau: {late[0]:.2f} at x = -10, {late[1]:.2f} at x = -20")

# D4 the turning dial's closed form matches direct quadrature (both signs of the discriminant)
ok = True
for p in ([0.0, math.log(0.02), -0.4, 0.017], [0.0, math.log(0.3), 0.2, -0.002], [1.0, math.log(0.1), 0.5, 0.0]):
    xs_ = np.array([-60.0, -10.0, 15.0, 40.0])
    g = np.linspace(-60, 40, 200001)
    Eg = turning_E(p, g)
    if np.any(Eg <= 0):
        continue
    fg = 1 / Eg
    c = np.concatenate([[0], np.cumsum(0.5 * (fg[1:] + fg[:-1]) * np.diff(g))])
    c -= np.interp(0, g, c)
    ok &= np.allclose(turning_dial(p, xs_, 0.0), p[0] + np.interp(xs_, g, c), atol=1e-6)
check("D4 the turning dial u = u0 + integral of 1/E is computed exactly", ok,
      "closed form against trapezoid quadrature, three parameter sets")

# D5 a ceiling needs k without end: bounded k grows forever, k growing linearly levels off
grow = [math.log(1 + 0.5 * s / 2) / 0.5 for s in (1e2, 1e4, 1e6)]  # fixed k = 1/2, E0 = 2: u grows like ln t
a_, c_ = 0.137, 2.0
ceiling = math.pi / (2 * math.sqrt(a_ * c_))
u_turn = [2 / math.sqrt(4 * a_ * c_) * math.atan(2 * a_ * s / math.sqrt(4 * a_ * c_)) for s in (1e2, 1e4, 1e6)]
check("D5 bounded k: ln N grows without end; k turning without end: ln N levels off",
      grow[2] - grow[1] > 9 and abs(u_turn[2] - ceiling) < 1e-5,
      f"k = 1/2: ln N = {grow[0]:.1f}, {grow[1]:.1f}, {grow[2]:.1f} at t = 1e2, 1e4, 1e6; "
      f"E = 2 + 0.137 t^2 (k = 0.274 t): ln N -> {ceiling:.3f}, N -> {math.exp(ceiling):.1f}")

n_pass = sum(ok for _, ok in results)
print(f"\n{n_pass}/{len(results)} pass")
assert n_pass == len(results)
