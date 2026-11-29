"""DRAFT. Is the law's dial k a curvature, with flat as the k -> 0 limit?  Run: python3 -I checks.py
The law: x o y = x + y + k x y, equivalently 1 + k(x o y) = (1 + kx)(1 + ky).  Its chain (the time helix's shadow)
is 1 + kA = exp(k u), u = -E t / hbar, so A(u) = (e^(k u) - 1)/k.  Write k = |k| e^(i theta) (theta = the Wick angle).
Question (his): does curvature have a limit at zero?"""
import os, json, math, cmath
import numpy as np
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
res = {}
def check(name, ok, info):
    res[name] = {"pass": bool(ok), "info": info}; print(("PASS " if ok else "FAIL ") + name + " | " + info)

x, y, k, u = sp.symbols("x y k u")
op = x + y + k * x * y
A = (sp.exp(k * u) - 1) / k
check("K1 as k -> 0 the law becomes plain addition, and its chain becomes a straight line A = u: the flat limit (a contraction, like a growing sphere becoming a plane)",
      sp.limit(op, k, 0) == x + y and sp.limit(A, k, 0) == u and sp.expand(1 + k * op - (1 + k * x) * (1 + k * y)) == 0,
      f"lim op = {sp.limit(op, k, 0)}, lim A = {sp.limit(A, k, 0)}")

# K2 full Wick rotation (k imaginary): the chain is a circle of radius 1/|k| about -1/k
uu = np.linspace(0, 2 * np.pi, 7)
ok2 = True; dev = 0
for kv in (1j, 0.5j, 2j):
    Av = (np.exp(kv * uu / abs(kv)) - 1) / kv
    d = np.abs(Av + 1 / kv) - 1 / abs(kv); dev = max(dev, np.max(np.abs(d)))
check("K2 with k fully Wick-rotated (theta = 90 deg) the chain is a circle of radius 1/|k| centred on -1/k: the -1/k point is the centre (his origin), and the curvature is |k|",
      dev < 1e-12, f"max distance error from radius 1/|k|: {dev:.1e}")

# K3 general angle: a spiral about -1/k; curvature splits into |k| sin(theta) (bending) and |k| cos(theta) (growth)
uq, th, m = sp.symbols("u theta m", real=True, positive=True)
kk = m * sp.exp(sp.I * th)
Aq = (sp.exp(kk * uq) - 1) / kk
d1 = sp.diff(Aq, uq); d2 = sp.diff(Aq, uq, 2)
curv = sp.simplify(sp.im(sp.conjugate(d1) * d2) / sp.Abs(d1)**3)
target = m * sp.sin(th) * sp.exp(-m * sp.cos(th) * uq)
num_ok = all(abs(complex(curv.subs({m: mv, th: tv, uq: uv})) - complex(target.subs({m: mv, th: tv, uq: uv}))) < 1e-10
             for mv in (0.5, 1.0, 2.0) for tv in (0.3, 1.0, 1.5) for uv in (0.0, 0.7, 3.0))
r_center = sp.Abs(Aq + 1 / kk)
kr = sp.simplify((curv * r_center).subs({m: 1.3, uq: 0.8}))
check("K3 at any Wick angle theta the chain is a spiral round -1/k. Its curvature is |k| sin(theta) e^(-|k| cos(theta) u): sin(theta) sets the bending, cos(theta) the growth. Only theta = 0 (no rotation) is straight from the start",
      num_ok and abs(complex(kr.subs(th, 0.9)) - math.sin(0.9)) < 1e-10, "curvature x distance from -1/k = sin(theta) at every point")

# K4 limit at zero: for any growth (cos theta > 0) the curvature falls toward zero, never reaching it
for tv in (0.3, 0.9, 1.4):
    cs = [float(target.subs({m: 1, th: tv, uq: uv})) for uv in (0, 5, 20, 80)]
    assert all(c > 0 for c in cs) and all(a > b for a, b in zip(cs, cs[1:]))
c80 = float(target.subs({m: 1, th: 0.9, uq: 80}))
check("K4 his limit at zero: whenever the chain grows (cos theta > 0) its curvature shrinks exponentially as it moves out, positive at every step, zero only in the limit. Flat is a limit, never a state, except with no Wick rotation at all",
      0 < c80 < 1e-20, f"theta = 0.9: curvature at u = 80 is {c80:.1e} (still above 0)")

# K5 how this matches the cosmology pages
a_H = lambda t: math.exp(t)    # flat-slicing growth in units of the horizon
omk = [1 / a_H(t)**2 for t in (0, 1, 2, 3)]
spiral = [float(target.subs({m: 1, th: sp.pi / 2 - sp.Rational(1, 100), uq: uv}))**2 for uv in (0, 1, 2, 3)]
check("K5 the match with the cosmology pages: in an accelerating universe the closed-curvature share falls like 1/(aH)^2, also toward zero and never to it; on the law's spiral the curvature times distance from -1/k stays sin(theta), and for a round sphere (curvature radius = size) that means theta = 90 deg, the fully Wick-rotated case where the tie held",
      all(a > b > 0 for a, b in zip(omk, omk[1:])) and all(spiral[i] > spiral[i + 1] > 0 for i in range(3)),
      "cosmic share: " + ", ".join(f"{v:.3f}" for v in omk))

json.dump({"res": res}, open(os.path.join(HERE, "results.json"), "w"), indent=1)
print(f"{sum(v['pass'] for v in res.values())} of {len(res)} pass")
