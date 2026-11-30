"""Checks for 0.4.9.1, the conjugacy survey: every kind of view change, and the space of laws (k one way, d the other).

  A  inner views: the law cannot change its own view (it is abelian); outside views move the wall and rescale k
  E  the slope view: m = 1 + k*a turns the law into multiplication, so the law's squaring is u -> u^2
  F  semiconjugacy (a view that folds): z + 1/z carries z^2 onto z^2 - 2, the Mandelbrot tip
  P  the (k, d) plane: a 2x2 generator X with trace k and determinant d gives the plane law; d = 0 is the law;
     (k, d) is the full conjugacy invariant; the sign of k^2 - 4d is the kind; the same plane sorts homographies
  D  the dimension direction: past 2x2 one generator no longer closes on a line; the closed algebra splits into
     copies of the three kinds; how many kinds there are in each dimension
  T  time change (flow equivalence): orbits kept, timing lost, so it is not a conjugacy
  G  graphics readings that are exact (log-space blending is the law's mean)
Each check is small (well under a second). Run through tools/run_checks.py.
"""
import sys, time
from math import comb
import numpy as np
import sympy as sp

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


def law(a, b, k):
    return a + b + k * a * b


t0 = time.time()
rng = np.random.default_rng(491)
x, a, b, k, t, s = sp.symbols("x a b k t s")

# ======================================================================================
# A. Inner views and outside views
# ======================================================================================
# A1: on one dial the law is abelian, so conjugating one element by another changes nothing (inner views are trivial)
g = lambda X, aa: (1 + k * aa) * X + aa
ginv = lambda X, aa: (X - aa) / (1 + k * aa)
inner = sp.simplify(g(g(ginv(x, b), a), b) - g(x, a))
check("A1 inner views on one dial are trivial: b o a o b^-1 = a (the law is abelian)", inner == 0)

# A2: an outside view (affine) keeps the law but moves its dial: scaling by s sends dial k to k*s,
#     shifting by t sends dial k to k/(1+k t) (the wall -1/k moves to -1/k - t)
ok = True
for view, inv, newk, newa in [(lambda X: s * X, lambda X: X / s, k * s, a / s),
                              (lambda X: X + t, lambda X: X - t, k / (1 + k * t), a * (1 + k * t))]:
    conj = sp.expand(inv(g(view(x), a)))
    # conj must equal the dial-newk element with parameter newa
    ok &= sp.simplify(conj - ((1 + newk * newa) * x + newa)) == 0
check("A2 an affine view moves the dial: scale s gives k*s, shift t gives k/(1+kt); every k != 0 is one law", ok)

# ======================================================================================
# E. The slope view
# ======================================================================================
mm = lambda aa: 1 + k * aa
ok = sp.simplify(mm(law(a, b, k)) - mm(a) * mm(b)) == 0
sq = sp.expand(mm(law(a, a, k)) - mm(a) ** 2)
check("E1 the slope m = 1 + k a turns the law into multiplication, and the law's squaring a o a into u -> u^2",
      ok and sq == 0)
# E2: this view is not affine-in-the-law's-family (it is exp/log of the dial-0 law): the k = 0 law is reached by log m
av_, bv_, kv_ = rng.random(3) * 0.8
lg = np.log(1 + kv_ * law(av_, bv_, kv_)) - np.log(1 + kv_ * av_) - np.log(1 + kv_ * bv_)
check("E2 log m turns the law into plain addition (dial 0): the curved view that flattens a dial", abs(lg) < 1e-12)

# ======================================================================================
# F. Semiconjugacy: a view that folds
# ======================================================================================
zs = np.exp(2j * np.pi * rng.random(200)) * (0.5 + rng.random(200))
h = lambda z: z + 1 / z
f1 = np.max(np.abs(h(zs ** 2) - (h(zs) ** 2 - 2)))
check("F1 h(z) = z + 1/z carries z^2 onto z^2 - 2 (Mandelbrot tip c = -2): h(z^2) = h(z)^2 - 2", f1 < 1e-9,
      f"max err {f1:.1e}")
f2 = np.max(np.abs(h(zs) - h(1 / zs)))
check("F2 the fold: z and 1/z give the same point, so h is 2-to-1 and no inverse view exists", f2 < 1e-9)
# F3: on the unit circle the fold is the angle-doubling map seen as 2cos: chaos rate log 2 on [-2, 2]
xv, lyap, N = 0.3, 0.0, 4000
for _ in range(N):
    lyap += np.log(abs(2 * xv))
    xv = xv * xv - 2
lyap /= N
check("F3 z^2 - 2 on [-2, 2] is angle doubling folded: chaos rate = log 2", abs(lyap - np.log(2)) < 0.03,
      f"{lyap:.4f} vs {np.log(2):.4f}")

# ======================================================================================
# P. The (k, d) plane
# ======================================================================================
I2 = np.eye(2)
ok_ch, ok_law, ok_close = True, True, True
for _ in range(50):
    X = rng.normal(size=(2, 2))
    kk, dd = np.trace(X), np.linalg.det(X)
    ok_ch &= np.allclose(X @ X, kk * X - dd * I2)
    av, bv = rng.normal(size=2) * 0.3
    prod = (I2 + av * X) @ (I2 + bv * X)
    sc = 1 - dd * av * bv
    ok_close &= np.allclose(prod / sc, I2 + ((av + bv + kk * av * bv) / sc) * X)
# d = 0: X of rank one with trace k gives exactly the law
u, v = rng.normal(size=2), rng.normal(size=2)
X0 = np.outer(u, v)
kk = np.trace(X0)
for _ in range(20):
    av, bv = rng.normal(size=2)
    ok_law &= np.allclose((I2 + av * X0) @ (I2 + bv * X0), I2 + law(av, bv, kk) * X0)
check("P1 a 2x2 generator X with trace k, det d: X^2 = kX - dI, so I + aX composes by the plane law "
      "(a+b+kab)/(1-dab)", ok_ch and ok_close)
check("P2 d = 0 (X of rank one) is exactly the law a o_k b: the law is the k-axis of the (k, d) plane", ok_law)


def kind(X):
    ev = np.linalg.eigvals(X)
    if abs(ev[0].imag) > 1e-9:
        return "turn"
    return "repeat" if abs(ev[0] - ev[1]) < 1e-7 else "law"


ok = True
for _ in range(200):
    X = rng.normal(size=(2, 2))
    disc = np.trace(X) ** 2 - 4 * np.linalg.det(X)
    want = "law" if disc > 0 else "turn"
    ok &= kind(X) == want
    sX = rng.normal() * X
    ok &= np.sign(np.trace(sX) ** 2 - 4 * np.linalg.det(sX)) == np.sign(disc)
Xr = np.array([[1.0, 1.0], [0.0, 1.0]])
ok &= kind(Xr) == "repeat" and abs(np.trace(Xr) ** 2 - 4 * np.linalg.det(Xr)) < 1e-12
check("P3 the sign of k^2 - 4d is the kind (law / plain addition on the parabola / turning), and it survives "
      "rescaling the dial (k, d) -> (s k, s^2 d)", ok)

# P4: (k, d) is the whole conjugacy invariant of a non-scalar 2x2 generator: build the view P with P X P^-1 = Y
ok = True
for _ in range(50):
    X = rng.normal(size=(2, 2))
    Q = rng.normal(size=(2, 2))
    Y0 = Q @ X @ np.linalg.inv(Q)
    # forget Q; rebuild a view from (k, d) alone through the cyclic basis [w, X w]
    w = rng.normal(size=2)
    BX = np.column_stack([w, X @ w])
    BY = np.column_stack([w, Y0 @ w])
    P = BY @ np.linalg.inv(BX)
    ok &= np.allclose(P @ X @ np.linalg.inv(P), Y0, atol=1e-8)
check("P4 two non-scalar generators with the same (k, d) are one generator seen from two views "
      "(the view is built from (k, d) alone)", ok)

# P5: homographies of the line (perspective maps, 0.4.8) are sorted by the same plane: class = sign of tr^2 - 4 det
ok = True
for _ in range(200):
    H = rng.normal(size=(2, 2))
    if np.linalg.det(H) < 0:
        H[0] *= -1
    disc = np.trace(H) ** 2 - 4 * np.linalg.det(H)
    ev = np.linalg.eigvals(H)
    fixed_real = abs(ev[0].imag) < 1e-12
    ok &= (disc > 0) == fixed_real
    # the multiplier at a fixed point (the law's slope there) is ev0/ev1, a function of tr^2/det only
    mult = ev[0] / ev[1]
    r = np.trace(H) ** 2 / np.linalg.det(H)
    ok &= abs(mult + 1 / mult + 2 - r) < 1e-8
check("P5 perspective maps of the line sort by the same plane: two fixed points (law), one (addition) or "
      "none (turn); the multiplier m obeys m + 1/m + 2 = tr^2/det", ok)

# ======================================================================================
# D. The dimension direction
# ======================================================================================
X3 = rng.normal(size=(3, 3))
M = np.column_stack([np.eye(3).ravel(), X3.ravel()])
res = np.linalg.lstsq(M, (X3 @ X3).ravel(), rcond=None)[1]
check("D1 past 2x2 one generator no longer closes on a line: X^2 is outside span{I, X} for a 3x3 X",
      res.size and res[0] > 1e-6, f"residual {res[0]:.2e}")

ok = True
for n in (3, 4, 5, 6):
    Xn = rng.normal(size=(n, n))
    pows = [np.linalg.matrix_power(Xn, j) for j in range(n)]
    B = np.column_stack([p.ravel() for p in pows])
    # closure: X^n lies in span{I..X^(n-1)} (Cayley-Hamilton), so R[X] has dimension n and is closed
    coef, resid = np.linalg.lstsq(B, np.linalg.matrix_power(Xn, n).ravel(), rcond=None)[:2]
    ok &= np.linalg.matrix_rank(B) == n and (resid.size == 0 or resid[0] < 1e-8)
    # splitting: eigenvalues give r real factors (copies of the law) and c complex pairs (copies of turning)
    ev = np.linalg.eigvals(Xn)
    r = int(np.sum(np.abs(ev.imag) < 1e-9))
    c = (n - r) // 2
    ok &= r + 2 * c == n
    # on each factor, I + aX acts as the number 1 + a*lambda: the slope view of the law at dial lambda
    W = np.linalg.eig(Xn)[1]
    av = 0.3
    D = np.linalg.inv(W) @ (np.eye(n) + av * Xn) @ W
    ok &= np.allclose(D, np.diag(1 + av * ev), atol=1e-8)
check("D2 in n dimensions the closed algebra R[X] has dimension n and splits into r copies of the law "
      "(real eigenvalue = dial) and c copies of turning (complex pair), r + 2c = n", ok)


def partitions(nn):
    p = [1] + [0] * nn
    for part in range(1, nn + 1):
        for j in range(part, nn + 1):
            p[j] += p[j - part]
    return p


def kinds(nn):
    p = partitions(nn)
    return sum(p[nn - 2 * cc] * p[cc] for cc in range(nn // 2 + 1))


counts = [kinds(nn) for nn in range(1, 7)]
generic = [nn // 2 + 1 for nn in range(1, 7)]
check("D3 how many kinds of one-generator law in dimension n = 1..6 (blocks of real and complex roots with "
      "repeats): 1, 3, 4, 9, 12, 23; generic (no repeats) 1, 2, 2, 3, 3, 4",
      counts == [1, 3, 4, 9, 12, 23] and generic == [1, 2, 2, 3, 3, 4], f"{counts}, {generic}")

# ======================================================================================
# T. Time change: same orbits, different clock
# ======================================================================================
# turning flow z' = i w z has period 2 pi / w; a time change z' = i w q(z) z with q > 0 keeps the circles
# but changes the period, which a conjugacy (a view change in space only) would keep
w0 = 1.3
_trap = getattr(np, "trapezoid", None) or np.trapz
q = lambda th: 1 + 0.5 * np.cos(th)
th = np.linspace(0, 2 * np.pi, 20001)
period_tc = _trap(1 / (w0 * q(th)), th)
period = 2 * np.pi / w0
check("T1 a time change keeps every orbit (same circles) but changes the period, so it is flow "
      "equivalence, not conjugacy", abs(period_tc - period) > 0.1 and abs(period_tc - period / np.sqrt(0.75)) < 1e-6,
      f"{period:.4f} -> {period_tc:.4f}")
# T2: the law's own flow x' = 1 + kx is plain addition after the time change ds = dt (straightening, 0.4.9 S1)
#     and after the space view log(1+kx)/k: both views agree on orbits, only the space view keeps the clock
kp, tp = sp.symbols("kp tp", positive=True)
sol = (sp.exp(kp * tp) - 1) / kp
check("T2 the law's flow x(t) = (e^(kt) - 1)/k: the space view log(1 + kx)/k makes it x = t exactly (a conjugacy)",
      sp.simplify(sp.diff(sol, tp) - (1 + kp * sol)) == 0 and sp.simplify(sp.log(1 + kp * sol) / kp - tp) == 0)

# ======================================================================================
# G. Graphics readings that are exact
# ======================================================================================
# G1: exposure gains multiply; in stops (log2) they add. The law at k = 1 with m = gain: two exposure
#     changes compose by the law, and the law's halfway point is the geometric mean of the gains
ga, gb = 2.0, 8.0
aa, bb = ga - 1, gb - 1
mid = np.sqrt(ga * gb) - 1
check("G1 exposure: gains compose by the law (k = 1, m = gain); the law's halfway point c o c = a o b is the "
      "geometric mean of gains (log-space blending)", abs(law(mid, mid, 1) - law(aa, bb, 1)) < 1e-12)
# G2: re-expressing a transform in another frame (P M P^-1) keeps its kind (trace and det) but not its matrix
Mx = rng.normal(size=(2, 2))
Pm = rng.normal(size=(2, 2))
Mc = Pm @ Mx @ np.linalg.inv(Pm)
check("G2 a frame change P M P^-1 keeps (trace, det), so it keeps the kind of the transform (turn / shear / "
      "stretch) while changing every entry", np.allclose([np.trace(Mc), np.linalg.det(Mc)],
                                                         [np.trace(Mx), np.linalg.det(Mx)])
      and not np.allclose(Mc, Mx))

el = time.time() - t0
print(f"\n{sum(results)} of {len(results)} checks pass ({el:.1f} s)")
sys.exit(0 if all(results) else 1)
