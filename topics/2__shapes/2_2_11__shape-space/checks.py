"""Checks: the shape space (n, k, p) (tree 2.2.11).

One family holds the cube, simplex, sphere and cross-polytope, with three axes acting at once:
    R(n, k, p) = { x in [-1,1]^n :  |x_1|^p  o_k  |x_2|^p  o_k ... o_k  |x_n|^p  <= 1 }
  n = dimension, k = the law's dial (how the axes combine), p = roundness (how each axis is measured).
The law is a o_k b = a + b + k ab = m a' + b with m = 1 + k a ... read as y = m x + b.
Run: python3 checks.py > checks_output.txt   (numpy only, under 1 s)
"""
import math
import numpy as np

rng = np.random.default_rng(11)
results = []
def check(name, ok, detail):
    results.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")

def law(a, b, k):
    return a + b + k * a * b

def total(X, k, p):
    s = np.zeros(X.shape[0])
    for j in range(X.shape[1]):
        s = law(s, np.abs(X[:, j]) ** p, k)
    return s

def inside(X, k, p):
    return total(X, k, p) <= 1 + 1e-12

def ruler(x, k, p):
    y = np.abs(x) ** p
    return y if k == 0 else np.log1p(k * y) / np.log1p(k)

# P1 landmarks on the space, for n = 2, 3, 5
ok = True; X = {n: rng.uniform(-1, 1, (20000, n)) for n in (2, 3, 5)}
for n, Xn in X.items():
    ok &= np.array_equal(inside(Xn, 0, 1), np.abs(Xn).sum(1) <= 1)          # cross-polytope at (0, 1)
    ok &= np.array_equal(inside(Xn, 0, 2), (Xn ** 2).sum(1) <= 1)           # sphere at (0, 2)
    ok &= inside(Xn, -1, 1).all() and inside(Xn, -1, 3).all()              # cube on the face k = -1
    ok &= inside(Xn, 0.5, 400).mean() > 0.97                                # cube as p -> infinity
    pos = np.abs(Xn); ok &= np.array_equal(inside(pos, 0, 1), pos.sum(1) <= 1)   # corner simplex = cross-polytope's corner
check("P1 cross-polytope (0,1), sphere (0,2), corner simplex, cube on k=-1 and p->inf, in n = 2, 3, 5", ok, "20000 points each")

# P2 three axes, three jobs.  Adding a dimension is one law step on the running total s:
#    s -> (1 + k x^p) s + x^p, i.e. y = m s + b with m = 1 + k x^p, b = x^p.  So the n axis composes by the law.
x = rng.random(1000); s = rng.random(1000); k, p = -0.6, 1.7
check("P2 n axis: each new dimension is y = m s + b (the law)", np.allclose(law(s, x ** p, k), (1 + k * x ** p) * s + x ** p),
      "m = 1 + k x^p, b = x^p")

# P3 the dials are independent (not one dial in disguise): d/dk and d/dp of the ruler are independent functions
xs = np.linspace(0.05, 0.95, 19); h = 1e-6; ok = True; ranks = []
for k0, p0 in ((0.0, 1.0), (0.0, 2.0), (-0.5, 1.5), (2.0, 0.7)):
    dk = (ruler(xs, k0 + h, p0) - ruler(xs, k0 - h, p0)) / (2 * h)
    dp = (ruler(xs, k0, p0 + h) - ruler(xs, k0, p0 - h)) / (2 * h)
    sv = np.linalg.svd(np.stack([dk, dp]), compute_uv=False); ranks.append(sv[1] / sv[0]); ok &= sv[1] / sv[0] > 1e-2
check("P3 k and p move the shape in different directions everywhere tried", ok,
      "smallest/largest singular value: " + ", ".join(f"{r:.3f}" for r in ranks))

# P4 the space collapses on the cube faces: at k -> -1 the ruler goes flat (every x < 1 reads 0), so p stops mattering
r1 = ruler(np.array([0.3, 0.6, 0.9]), -1 + 1e-12, 1.0); r2 = ruler(np.array([0.3, 0.6, 0.9]), -1 + 1e-12, 3.0)
check("P4 on the cube face k = -1 the p axis does nothing", np.abs(r1).max() < 0.1 and np.abs(r2).max() < 0.1,
      f"rulers {np.round(r1, 3)} and {np.round(r2, 3)}")

# P5 how moves compose.  A move between two points is the per-axis map T = u_target^-1 o u_start.
#  (a) p moves are x -> x^r at every (n, k): one rule everywhere, they commute, r's multiply.
def Tk(x, k, k2, p):            # k move at fixed p
    y = x ** p
    lam = math.log1p(k2) / math.log1p(k); return (((1 + k * y) ** lam - 1) / k2) ** (1 / p)
def Tp(x, k, p, p2):            # p move at fixed k
    y = np.log1p(k * x ** p) / np.log1p(k)
    return (((1 + k) ** y - 1) / k) ** (1 / p2)
xs = np.linspace(0.02, 0.98, 49)
pa = all(np.allclose(Tp(xs, kk, 1.3, 2.6), xs ** (1.3 / 2.6)) for kk in (-0.8, -0.2, 0.7, 5.0))
#  (b) k moves depend on where they start, and two k moves don't commute, so no choice of coordinate makes the k axis
#      a one-parameter group of axis maps (all of whose members would commute).
A = lambda z: Tk(z, -0.3, -0.7, 1.0); B = lambda z: Tk(z, -0.5, -0.9, 1.0)
comm = np.abs(A(B(xs)) - B(A(xs))).max()
#  (c) any path between two points gives the same map (endpoints decide it): no twist from going round a loop.
loop = Tp(Tk(Tp(Tk(xs, -0.4, -0.8, 1.2), -0.8, 1.2, 2.0), -0.8, -0.4, 2.0), -0.4, 2.0, 1.2)
check("P5 p moves: x -> x^r everywhere; k moves: start-dependent, don't commute; any loop returns home",
      pa and comm > 1e-3 and np.allclose(loop, xs), f"k-move commutator {comm:.4f}; loop error {np.abs(loop - xs).max():.1e}")

# P6 the sphere is the single line (k, p) = (0, 2) along n, for n >= 3 (the ruler must be x^2 exactly:
#    sum u(x_i) = 1 on the whole sphere forces u(sqrt t) additive, so linear).  Nearest other ruler stays away.
grid = [(k0, p0) for k0 in np.linspace(-0.9, 2, 30) for p0 in np.linspace(1, 3, 41) if abs(k0) > 0.05 or abs(p0 - 2) > 0.05]
xs = np.linspace(0, 1, 201); best = min(np.abs(ruler(xs, k0, p0) - xs ** 2).max() for k0, p0 in grid)
check("P6 off (0, 2) no ruler equals x^2 (sphere sits on one line of the space)", best > 1e-3,
      f"closest ruler on a grid away from (0,2) is off by {best:.4f}")

# P7 the sphere miss along n, on lines of fixed p (k fitted so the diagonal touches the sphere), measured on the 2D slice
def kfit(n, p):
    target = (1 / math.sqrt(n)) ** p
    f = lambda k: ((1 + k) ** (1 / n) - 1) / k - target
    lo, hi = -0.999999999, -1e-12
    if f(lo) * f(hi) > 0: lo, hi = 1e-12, 1e6
    for _ in range(200):
        m = (lo + hi) / 2
        if f(lo) * f(m) <= 0: hi = m
        else: lo = m
    return m
def miss(n, p):
    k = kfit(n, p); t2 = (((1 + k) ** 0.5 - 1) / k) ** (1 / p); return t2 * math.sqrt(2) - 1
rows = []; ok = True
for p in (1.0, 1.5, 3.0):
    ms = [miss(n, p) for n in (2, 3, 10, 100)]; rows.append(f"p={p:g}: " + ", ".join(f"{100*m:+.1f}%" for m in ms))
    ok &= abs(ms[0]) < 1e-9 and abs(ms[-1]) > 0.05 and all(abs(a) <= abs(b) + 1e-12 for a, b in zip(ms, ms[1:]))
check("P7 off the p = 2 line the sphere miss grows with n (n = 2, 3, 10, 100)", ok, "; ".join(rows))

# P8 the plane law's d is not the roundness axis: in 2D it is the same knob as k (region uses k + d), and from 3D on it
#    is another way to combine axes (ruler arctan or artanh), still never x^2.
def plane(a, b, k, d):
    return (a + b + k * a * b) / (1 - d * a * b)
Y = rng.random((40000, 2)); kk, dd = -0.3, 0.4
two = np.array_equal(plane(Y[:, 0], Y[:, 1], kk, dd) <= 1, law(Y[:, 0], Y[:, 1], kk + dd) <= 1)
Z = rng.random((40000, 3)) * 0.9
def ptot(Z, k, d):
    s = np.zeros(len(Z))
    for j in range(Z.shape[1]): s = plane(s, Z[:, j], k, d)
    return s
three = (ptot(Z, 0, 0.5) <= 1).mean(), (ptot(Z, 0.5, 0) <= 1).mean()
check("P8 d = k in 2D (region uses k + d); differs from 3D on", two and abs(three[0] - three[1]) > 0.005,
      f"3D volume share, d=0.5: {three[0]:.4f} vs k=0.5: {three[1]:.4f}")

print()
npass = sum(ok for _, ok in results)
print(f"{npass}/{len(results)} checks pass")
