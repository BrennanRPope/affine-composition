"""Checks: the growth dial, exponential growth as one turn of the law's dial k (tree 1.2.5).

The law a o_k b = a + b + k ab; as a map in x it is y = m x + b with m = 1 + k a, b = a. Its growth
curve is Z_k(t) = (1 + k t)^(1/k). Three groups, matching the page: the geometric view (G), the
dynamic view (D), where they meet (M), and what it explains that it wasn't built for (R).
Run: python3 tools/run_checks.py topics/1__dials/1_2_5__growth-dial/checks.py
(numpy, scipy, sympy; about 1 s)
"""
import math
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from growth import (law, wpow, wall, Z, rung, taylor, compound, fit_hyperbolic, local_k,
                    POP_YEARS, POP_BILLIONS)

rng = np.random.default_rng(125)
results = []
def check(name, ok, detail):
    results.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")

t, k, s = sp.symbols("t k s", real=True)
Zs = (1 + k * t) ** (1 / k)

# ---------------------------------------------------------------- geometric view
# G1 one step of the law is a stretch about the wall w = -1/k by the factor m = 1 + k a
ok = True
for _ in range(200):
    kk = rng.uniform(-3, 3); a = rng.uniform(-0.3, 2); x = rng.uniform(-5, 5)
    w = wall(kk)
    ok &= abs((law(a, x, kk) - w) - (1 + kk * a) * (x - w)) < 1e-9 * (1 + abs(w) + abs(x))
check("G1 a o_k x - w = (1 + k a)(x - w): every step stretches about the wall", ok,
      "200 random k, a, x (Lean: GrowthDial.stretch_about_wall)")

# G2 at k = 0 the stretch factor is 1 and the centre is at infinity: a translation by a
ok = all(abs(law(0.7, x, 0.0) - x - 0.7) < 1e-15 for x in (-3.0, 0.0, 2.5))
far = [abs(wall(kk)) for kk in (1e-1, 1e-3, 1e-6)]
check("G2 k = 0: every point moves by a (translation); the wall runs off as 1/|k|", ok and far[2] > 1e5,
      f"|wall| = {far[0]:.0f}, {far[1]:.0f}, {far[2]:.0e} at k = 0.1, 0.001, 1e-6 (Lean: translate_at_zero)")

# G3 the box picture at k = 1/m: Z = (1 + t/m)^m is an m-cube of side 1 + t/m, a polynomial of degree m
ok = True
for m in (1, 2, 3, 5):
    poly = sp.Poly(sp.expand((1 + t / m) ** m), t)
    ok &= poly.degree() == m and sp.simplify(Zs.subs(k, sp.Rational(1, m)) - (1 + t / m) ** m) == 0
check("G3 k = 1/m gives the m-cube (1 + t/m)^m: line, square, cube, ...", ok,
      "m = 1, 2, 3, 5 (the n slices of e on 0.3.1; the 1/k cells of 1.2.3)")

# G4 the rungs at t = 0 (height, slope, curvature, ...) are prod_{j<n}(1 - j k): Taylor coefficients
ser = sp.series(Zs, t, 0, 7).removeO()
ok = all(sp.simplify(ser.coeff(t, n) * sp.factorial(n) - sp.prod([1 - j * k for j in range(n)])) == 0
         for n in range(7))
stops = [rung(n, 1.0) for n in range(4)], [rung(n, 0.0) for n in range(4)], [rung(n, -1.0) for n in range(5)]
check("G4 n-th rung of Z_k at 0 is prod_{j<n}(1 - j k), for symbolic k", ok,
      f"k=1: {stops[0]} (line); k=0: {stops[1]} (e^t); k=-1: {stops[2]} = n! (Lean: rung_*)")

# ---------------------------------------------------------------- dynamic view
# D1 Z_k solves the flow y' = y^(1 - k), y(0) = 1: per-head rate y'/y = y^(-k)
kp, tp = sp.symbols("kp tp", positive=True)   # on 1 + k t > 0 the powers combine
Zp = Zs.subs({k: kp, t: tp})
ok = sp.simplify(sp.diff(Zp, tp) / Zp ** (1 - kp)) == 1 and Zs.subs(t, 0) == 1
Zn = Zs.subs(k, -kp)                           # and on the blow-up side, k < 0, before the wall
ok &= sp.simplify(sp.powdenest(sp.diff(Zn, t) / Zn ** (1 + kp), force=True)) == 1
check("D1 dZ/dt = Z^(1-k), Z(0) = 1 (symbolic k)", ok,
      "k = 1: constant speed; k = 0: speed = size; k = -1: speed = size^2")

# D2 n steps of the same a: distance from the wall multiplies by (1 + k a)^n (compounding); k = 0: n a
ok = True
for kk in (-0.8, -0.1, 0.25, 1.0, 3.0):
    a = 0.3; w = wall(kk)
    for n in (1, 5, 20):
        ok &= abs((wpow(a, n, kk) - w) - (1 + kk * a) ** n * (0 - w)) < 1e-9 * (1 + abs(w)) * (1 + kk * a) ** n
ok0 = all(abs(wpow(0.3, n, 0.0) - 0.3 * n) < 1e-12 for n in (1, 5, 20))
check("D2 n steps: wpow - w = (1 + k a)^n (0 - w); at k = 0, n a", ok and ok0,
      "k = -0.8 ... 3, n up to 20 (Lean: wpow_from_wall, wpow_at_zero)")

# D3 compounding more often: r in N slices at k = 1 tends to e^r - 1 (GitHub issue #20); the gap shrinks like 1/N
r = 0.05; gaps = []
for N in (12, 365, 10 ** 6):
    gaps.append((math.exp(r) - 1) - compound(r, N, 1.0))
pred = [r * r * math.exp(r) / (2 * N) for N in (12, 365, 10 ** 6)]
ok = all(g > 0 for g in gaps) and all(abs(g / p - 1) < 0.02 for g, p in zip(gaps, pred))
check("D3 (1 + r/N)^N - 1 -> e^r - 1, gap about r^2 e^r / (2N)", ok,
      f"r = 5%: gaps {gaps[0]:.2e}, {gaps[1]:.2e}, {gaps[2]:.2e} at N = 12, 365, 1e6")

# D4 the same limit at any dial k: N slices of a combine to (e^(k a) - 1)/k; at k = 0 the slicing changes nothing
ok = True
for kk in (-2.0, -0.5, 0.5, 2.0):
    ok &= abs(compound(0.4, 20000, kk) - math.expm1(kk * 0.4) / kk) < 1e-4
ok &= all(abs(compound(0.4, N, 0.0) - 0.4) < 1e-12 for N in (1, 7, 1000))
check("D4 slices of a at dial k -> (e^(ka) - 1)/k; at k = 0 every slicing gives a", ok, "k = -2 ... 2, N = 20000")

# D5 each curve is exponential in its own clock: Z(s o_k t) = Z(s) Z(t); only k = 0 also does this for s + t
ok = True; miss = []
for kk in (-0.7, -0.2, 0.3, 0.5, 1.0):
    for _ in range(20):
        a, b = rng.uniform(0, 0.9, 2)
        ok &= abs(Z(law(a, b, kk), kk) - Z(a, kk) * Z(b, kk)) < 1e-12
    miss.append(abs(Z(1.0, kk) - Z(0.5, kk) ** 2))
ok &= abs(Z(1.0, 0.0) - Z(0.5, 0.0) ** 2) < 1e-15
check("D5 Z(s o_k t) = Z(s) Z(t) at every k; Z(s + t) = Z(s) Z(t) only at k = 0", ok and min(miss) > 1e-3,
      f"plain-clock miss Z(1) - Z(1/2)^2 = {', '.join(f'{m:.3f}' for m in miss)} at k = -0.7 ... 1 (Lean: clock_pow)")

# ---------------------------------------------------------------- where the views meet
# M1 the derivative of the flow brings down 1 - n k: y' = y^(1-k) gives y^(n) = rung_n(k) y^(1 - n k)
y = sp.Function("y")(t)
expr = y; ok = True
for n in range(1, 6):
    expr = sp.diff(expr, t).subs(sp.Derivative(y, t), y ** (1 - k))
    ok &= sp.simplify(expr - sp.prod([1 - j * k for j in range(n)]) * y ** (1 - n * k)) == 0
check("M1 dynamics makes the geometric rungs: d^n y/dt^n = prod_{j<n}(1 - j k) y^(1 - n k)", ok, "n = 1 ... 5, symbolic k")

# M2 the series at t = 0 reaches exactly as far as the flow runs: radius of convergence = |wall| = 1/|k|
rows = []; ok = True
for kk in (-1.0, -0.5, 0.4, 2.0):
    n = 10 ** 4   # c_n / c_(n+1) = (n + 1)/(1 - n k), from the rung recurrence
    ratio = abs((n + 1) / (1 - n * kk))
    ok &= abs(ratio - abs(wall(kk))) / abs(wall(kk)) < 0.01
    rows.append(f"k={kk}: {ratio:.3f} vs {abs(wall(kk)):.3f}")
ok &= rung(4, 1 / 3) == 0 or abs(rung(4, 1 / 3)) < 1e-15
check("M2 Taylor radius at t = 0 equals the distance to the wall (k = 1/m: a polynomial, no limit)", ok, "; ".join(rows))

# M3 inside the wall the series rebuilds the curve, past it the series blows up (k = -1/2, wall at t = 2)
inside = abs(taylor(1.5, -0.5, 200) - Z(1.5, -0.5)); outside = abs(taylor(2.5, -0.5, 200))
check("M3 at k = -1/2 the series matches at t = 1.5 and diverges at t = 2.5", inside < 1e-12 and outside > 1e15,
      f"error {inside:.1e} inside, partial sum {outside:.1e} outside")

# M4 the flow, stepped by Euler with step h, is the law's power at k = 0 only in the limit; at each finite h the
# step multiplies by 1 + h (the law at dial h), so stepping is the discrete curve and the flow its limit
h = 1e-4; yv = 1.0
for _ in range(int(1 / h)):
    yv *= 1 + h
ok = abs(yv - (1 + wpow(1.0, int(1 / h), h) * h)) < 1e-9 and abs(yv - math.e) < 2e-4
check("M4 Euler steps of y' = y are the law's power at dial h, and close on e", ok, f"(1 + h)^(1/h) = {yv:.6f}, e = {math.e:.6f}")

# ---------------------------------------------------------------- what it explains that it wasn't built for
# R1 reaction order n: y' = -y^n is Z_k(-t) with k = 1 - n; orders below 1 empty at t = 1/k, the wall
rows = []; ok = True
for order in (0.0, 0.5, 1.0, 2.0):
    kk = 1 - order
    sol = solve_ivp(lambda tt, yy: -np.maximum(yy, 0) ** order, (0, 0.9), [1.0], rtol=1e-10, atol=1e-12,
                    dense_output=True)
    ok &= abs(sol.y[0, -1] - Z(-0.9, kk)) < 1e-6
    rows.append(f"order {order:g}: " + (f"empties at t = {1 / kk:g}" if kk > 0 else "never empties"))
ok &= Z(-1.0, 1.0) == 0.0 and Z(-2.0, 0.5) == 0.0 and Z(-50.0, 0.0) > 0 and Z(-50.0, -1.0) > 0
check("R1 order-n decay is the dial at k = 1 - n; run-out time = wall", ok, "; ".join(rows))

# R2 world population 1750-1960 sits on the blow-up side, k close to -1 (von Foerster et al. 1960); the curve
# then misses as growth slows, and the dial read off the data turns positive
T, p, C, rms = fit_hyperbolic(POP_YEARS, POP_BILLIONS, t_max=1960)
kfit = 1 / p
pred2010 = C * (T - 2010) ** p
lk = local_k(POP_YEARS, POP_BILLIONS)
before = [v for yr, v in lk if yr <= 1960]; after = [v for yr, v in lk if yr >= 1970]
ok = -1.1 < kfit < -0.9 and 2020 < T < 2060 and rms < 0.03 and pred2010 / 6.916 > 1.1 \
     and np.mean(before) < -0.5 and min(after) > 0
check("R2 population fit 1750-1960: k near -1, a wall this century; after 1970 the dial turns positive", ok,
      f"k = {kfit:.3f}, wall {T:.1f}, rms {rms:.1%}; 2010 predicted {pred2010:.2f} vs 6.92 bn; "
      f"local k mean {np.mean(before):.2f} to 1960, {min(after):.2f} to {max(after):.2f} since 1970")

n_pass = sum(ok for _, ok in results)
print(f"\n{n_pass}/{len(results)} checks pass")
if n_pass != len(results):
    raise SystemExit(1)
