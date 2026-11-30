"""Checks for 1.5.5.1, the Mandelbrot set through the law (round 2 of the fractals page).

The step tested: x -> (x o_k x) o_k' s, self-composition at dial k, then a shift s at a second dial k'.
Each check is small. Run through tools/run_checks.py.
"""
import math, sys, time
import numpy as np
import sympy as sp

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


def law(a, b, k):
    return a + b + k * a * b


t0 = time.time()
x, s, k, kp, u = sp.symbols("x s k kp u")

# ---- the two-dial step is the quadratic family ----
xn = law(law(x, x, k), s, kp)
U = (1 + kp * s) * (1 + k * x)          # chart: u = (1 + k's)(1 + kx)
Un = (1 + kp * s) * (1 + k * xn)
c_of_s = (k - kp) * s * (1 + kp * s)
check("M1 (x o_k x) o_k' s, in the chart u = (1 + k's)(1 + kx), is u -> u^2 + c with c = (k - k')s(1 + k's)",
      sp.expand(Un - (U ** 2 + c_of_s)) == 0)
check("M2 one dial for both moves (k' = k): c = 0 for every shift, so no Mandelbrot set (the round-1 bound again)",
      sp.simplify(c_of_s.subs(kp, k)) == 0)
check("M3 shift by plain addition (k' = 0): c = k s, round 1's result",
      sp.simplify(c_of_s.subs(kp, 0) - k * s) == 0)
check("M4 shifting by the k'-wall (s = -1/k') gives c = 0: the wall absorbs, and c = 0 is the main cardioid's centre",
      sp.simplify(c_of_s.subs(s, -1 / kp)) == 0)
check("M5 the critical points of the step are the k-wall (x = -1/k) and, for every x, the shift s = -1/k'",
      set(sp.solve(sp.diff(xn, x), x)) == {-1 / k} and sp.simplify(sp.diff(xn, x).subs(s, -1 / kp)) == 0)

# ---- the s-plane picture is M pulled back through s -> c(s) ----
rng = np.random.default_rng(5)
kv, kpv = 1.0, 0.5
S = rng.uniform(-3.2, 1.2, 3000) + 1j * rng.uniform(-1.6, 1.6, 3000)
X = np.full_like(S, -1 / kv)
C = (kv - kpv) * S * (1 + kpv * S)
Z = np.zeros_like(C)
for _ in range(60):
    with np.errstate(all="ignore"):
        X = np.where(np.abs(X) < 1e8, law(law(X, X, kv), S, kpv), X)
        Z = np.where(np.abs(Z) < 1e8, Z * Z + C, Z)
inX = np.abs((1 + kpv * S) * (1 + kv * X)) < 2
inZ = np.abs(Z) < 2
agree = np.mean(inX == inZ)
check("M6 two dials k = 1, k' = 1/2: the set of shifts is exactly M pulled back through c(s)",
      agree > 0.998, f"agree {agree:.4f}")

# ---- centres: the wall's orbit comes back to the wall ----
def centres(p):
    """Roots of f_c^p(0) = 0 (u = 0 is the k-wall), found to 60 digits, and their minimal periods."""
    import mpmath
    c = sp.symbols("c")
    P = sp.Integer(0)
    for _ in range(p):
        P = sp.expand(P ** 2 + c)
    mpmath.mp.dps = 60
    roots = mpmath.polyroots([int(a) for a in sp.Poly(P, c).all_coeffs()], maxsteps=200, extraprec=200) if p > 1 else [mpmath.mpf(0)]
    out = []
    for r in roots:
        z, per = 0, None
        for n in range(1, p + 1):
            z = z * z + r
            if abs(z) < 1e-20:
                per = n
                break
        out.append(per)
    return [complex(r) for r in roots], out


counts = []
for p in range(1, 7):
    roots, per = centres(p)
    counts.append(sum(1 for q in per if q == p))
check("M7 shifts where the wall returns to the wall after exactly p steps: 1, 1, 3, 6, 15, 27 (p = 1..6)",
      counts == [1, 1, 3, 6, 15, 27], f"{counts}")
roots, per = centres(3)
real3 = sorted(r.real for r, q in zip(roots, per) if q == 3 and abs(r.imag) < 1e-9)
check("M8 the real period-3 centre is the 'airplane' c = -1.7549, where the wall's orbit closes after 3 steps",
      len(real3) == 1 and abs(real3[0] + 1.754877666) < 1e-6, f"{real3}")

# ---- bulbs: composed slope (product of 2 * lift) under 1 ----
th = np.linspace(0, 2 * np.pi, 400)
cc = np.exp(1j * th) / 2 - np.exp(2j * th) / 4
wfix = (1 - np.sqrt(1 - 4 * cc + 0j)) / 2          # attracting-side fixed point of u^2 + c
check("M9 main cardioid edge: there |slope at the fixed point| = |2 * lift| = 1",
      np.allclose(np.abs(2 * wfix), 1, atol=1e-9))
cvals = rng.uniform(-2, 0.5, 2000) + 1j * rng.uniform(-1, 1, 2000)
w1 = (-1 + np.sqrt(-3 - 4 * cvals + 0j)) / 2        # the 2-cycle of u^2 + c
w2 = (-1 - np.sqrt(-3 - 4 * cvals + 0j)) / 2
check("M10 period-2 bulb: the composed slope 2w1 * 2w2 equals 4(c + 1), so the bulb is |c + 1| < 1/4",
      np.allclose(4 * w1 * w2, 4 * (cvals + 1)))
ins, ok = rng.uniform(-1.2, -0.8, 500) + 1j * rng.uniform(-0.2, 0.2, 500), True
for c in ins:
    z = 0j
    for _ in range(3000):
        z = z * z + c
        if abs(z) > 4:
            break
    zz = z
    for _ in range(2):
        zz = zz * zz + c
    attracted = abs(zz - z) < 1e-5 and abs(z) < 2
    ok &= attracted == (abs(c + 1) < 0.25 - 1e-3) or abs(abs(c + 1) - 0.25) < 2e-2
check("M11 ...and inside that disk the wall's orbit settles onto the 2-cycle, outside it doesn't", ok)

# ---- escape: the orbit reaches the wall of plain addition (infinity) ----
cs = rng.uniform(-2.5, 1, 2000) + 1j * rng.uniform(-1.5, 1.5, 2000)
z = np.zeros_like(cs)
first = np.full(cs.shape, -1)
for n in range(200):
    z = np.where(np.abs(z) < 1e6, z * z + cs, z)
    first = np.where((first < 0) & (np.abs(z) > 2), n, first)
later = np.abs(z) > 1e5
check("M12 once |lift| passes 2 the orbit always runs to infinity (escape radius 2)",
      np.all(later[first >= 0]))

print(f"\n{sum(results)} of {len(results)} checks pass  ({time.time() - t0:.1f} s)")
sys.exit(0 if all(results) else 1)
