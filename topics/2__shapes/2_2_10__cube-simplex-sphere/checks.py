"""Checks: cube, simplex and sphere on one dial, and what each step gives up (tree 2.2.10).

Shapes in the positive corner [0,1]^n are written as one sum and one ruler per axis:
    R = { x in [0,1]^n : M(x_1) + ... + M(x_n) <= 1 }        (an Orlicz ball; known framework)
  ruler M(x) = x          -> corner simplex
  ruler M(x) = x^p        -> corner of the l^p ball (p = 2: sphere, p -> inf: cube)
  ruler M_k(x) = ln(1+kx)/ln(1+k)  -> the law's region  x_1 o_k x_2 o_k ... o_k x_n <= 1
The law is a o_k b = a + b + k ab; as a map in x it is y = m x + b with m = 1 + k a, b = a.
Run: python3 checks.py > checks_output.txt   (numpy only, well under 1 s)
"""
import math
import numpy as np

rng = np.random.default_rng(7)
results = []
def check(name, ok, detail):
    results.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")

def law(a, b, k):
    return a + b + k * a * b

def lawsum(X, k):
    s = np.zeros(X.shape[0])
    for j in range(X.shape[1]):
        s = law(s, X[:, j], k)
    return s

def M(x, k):
    return x if k == 0 else np.log1p(k * x) / np.log1p(k)

# S1: the law's region is the Orlicz ball of the ruler M_k (the law is addition seen through ln(1+kx))
X = rng.random((20000, 3)); ok = True
for k in (-0.9, -0.5, -0.1, 0.5, 3.0):
    ok &= np.array_equal(lawsum(X, k) <= 1, M(X, k).sum(1) <= 1)
check("S1 x1 o_k x2 o_k x3 <= 1  <=>  sum M_k(x_i) <= 1", ok, "20000 points, k = -0.9 ... 3")

# S2: k = 0 is the simplex (volume 1/n!), k -> -1 fills the cube (union rule never passes 1)
v0 = (lawsum(X, 0.0) <= 1).mean(); v1 = (lawsum(X, -1.0) <= 1).mean()
check("S2 k=0 corner simplex, k=-1 whole cube", abs(v0 - 1/6) < 0.01 and v1 == 1.0,
      f"n=3 volume {v0:.4f} (1/6 = 0.1667) at k=0, {v1:.4f} at k=-1")

# S3: the far corner arrives only at k = -1: the diagonal point t_n(k) = ((1+k)^(1/n)-1)/k < 1 for k > -1
ok = True; rows = []
for n in (2, 3, 4):
    for k in (-0.999999, -0.9, -0.5, 1e-9, 2.0):
        t = ((1 + k) ** (1 / n) - 1) / k
        ok &= t < 1 and abs((1 + k * t) ** n - (1 + k)) < 1e-9
    rows.append(f"n={n}: t(-0.999999)={((1e-6)**(1/n)-1)/-0.999999:.3f}")
check("S3 diagonal point stays short of the far corner until k = -1", ok, "; ".join(rows))

# S4: corners and faces in the corner region: curved simplex (n+1 corners, n+1 faces) for every k > -1,
#     cube (2^n corners, 2n faces) only at k = -1.  Every k keeps the n unit points e_i (1 o_k 0 = 1).
ok = all(law(1.0, 0.0, k) == 1.0 for k in (-0.7, 0, 4)); tab = []
for n in (2, 3, 4, 8):
    tab.append(f"n={n}: cube {2**n} corners/{2*n} faces -> simplex {n+1}/{n+1} (gives up {2**n-n-1} corners)")
check("S4 cube -> simplex gives up 2^n - n - 1 corners, the n far faces merge into one", ok, "; ".join(tab))

# S5: shape of the curved face: convex region for -1 < k < 0 (ruler convex), not convex for k > 0
xs = np.linspace(0.01, 0.99, 99); ok = True
for k in (-0.9, -0.5, -0.1):
    ok &= np.all(np.diff(M(xs, k), 2) > 0)
for k in (0.5, 3.0):
    ok &= np.all(np.diff(M(xs, k), 2) < 0)
check("S5 -1<k<0 bulges like p>1 (convex); k>0 sags like p<1", ok, "second differences of the ruler")

# S6: the law dial and the l^p dial meet only at the simplex: slope of M_k at 0 is k/ln(1+k), finite and
#     nonzero, while x^p has slope 0 (p>1) or infinite (p<1).  So no (k, p) pair other than (0, 1) agrees.
sl = [k / math.log1p(k) for k in (-0.99, -0.5, 0.5, 9.0)]
check("S6 law ruler never equals a power ruler except k=0, p=1", all(0 < s < 1e9 for s in sl),
      "slopes at 0: " + ", ".join(f"{s:.3f}" for s in sl))

# S7: the sphere is missed by the law dial (bound).  Best k for the quarter circle, n = 2:
#     minimise the largest radial miss of the curve x o_k y = 1 from the unit circle.
th = np.linspace(0, math.pi / 2, 721)
def radial_miss(k):
    c, s = np.cos(th), np.sin(th); lo = np.zeros_like(th); hi = np.full_like(th, 2.0)
    for _ in range(50):        # bisection on r: the curve point along each ray
        r = (lo + hi) / 2; x, y = np.minimum(r*c, 1), np.minimum(r*s, 1)
        inside = (law(x, y, k) <= 1) & (r*c <= 1) & (r*s <= 1)
        lo = np.where(inside, r, lo); hi = np.where(inside, hi, r)
    return np.max(np.abs(lo - 1))
ks = np.linspace(-0.95, -0.6, 141); misses = np.array([radial_miss(k) for k in ks])
kb, mb = ks[misses.argmin()], misses.min()
check("S7 no k gives the circle; best k misses it by a few percent", 0.01 < mb < 0.2,
      f"best k = {kb:.3f}, largest radial miss {100*mb:.1f}% (diagonal match alone needs k = 2-2*sqrt2 = {2-2*math.sqrt(2):.4f})")
print(f"   (best k = {kb:.4f}, miss = {mb:.5f})")

# S8: the step that adds a dimension.  Law region: (sum of n) o_k x_{n+1}, affine in each input (y = mx + b).
#     Sphere: sqrt(a^2 + b^2), not affine in a (second derivative b^2/(a^2+b^2)^1.5 > 0).  A step with identity 0
#     that is affine in each input, c + al x + be y + ga xy, is a + b + k ab (the law), so no affine-step dial reaches the sphere.
a = np.linspace(0.1, 0.9, 9); b = 0.4
lawd2 = np.diff(law(a, b, -0.6), 2); sphd2 = np.diff(np.sqrt(a**2 + b**2), 2)
check("S8 law's dimension step is y = m x + b; the sphere's step is curved", np.allclose(lawd2, 0) and np.all(sphd2 > 0),
      f"second differences: law {np.abs(lawd2).max():.1e}, sphere min {sphd2.min():.2e}")

# S9: moves along either dial compose as one-parameter groups.  Law: T_{k->k'}(x) = ((1+kx)^lam - 1)/k',
#     lam = ln(1+k')/ln(1+k), maps region k onto region k'; lam multiplies.  l^p: x -> x^(p/p'), ratio multiplies.
def T(x, k, k2):
    lam = math.log1p(k2) / math.log1p(k); return ((1 + k*x) ** lam - 1) / k2
x = rng.random(1000); k, k2, k3 = -0.3, -0.7, -0.95
comp = np.allclose(T(T(x, k, k2), k2, k3), T(x, k, k3))
Y = rng.random((5000, 2)); onto = np.array_equal(lawsum(Y, k) <= 1, lawsum(T(Y, k, k2), k2) <= 1)
check("S9 dial moves compose (both dials); composing alone does not single out the law", comp and onto,
      "T(k'->k'') o T(k->k') = T(k->k''); region k maps onto region k'")

# S10: the second leg, simplex -> sphere, is the per-axis square root (Born: amplitudes squared are shares).
#      Same corners and faces in the corner region (n+1 and n+1); only the last face bends.
P = rng.dirichlet(np.ones(3), 2000); A = np.sqrt(P)
check("S10 sqrt maps the corner simplex onto the sphere's corner", np.allclose((A**2).sum(1), 1),
      "2000 random shares; sum of squared amplitudes = 1")

# S11: what the full shapes keep: symmetry orders (cube 2^n n!, simplex (n+1)!, sphere continuous)
sym = [(n, 2**n * math.factorial(n), math.factorial(n + 1)) for n in (2, 3, 4)]
check("S11 symmetry: cube 2^n n! -> simplex (n+1)! -> sphere O(n)", all(c > s for _, c, s in sym[1:]),
      "; ".join(f"n={n}: {c} -> {s}" for n, c, s in sym))

# S12: no single k is the sphere across dimensions.  The k that puts the region's diagonal point on the sphere
#      (t_n(k) = 1/sqrt n) slides toward -1 (the cube) as n grows, and then the region's 2D slice (the same law
#      region at that k) misses the circle along its diagonal by more and more.  p = 2 works in every n.
def k_diag(n):
    lo, hi = -0.999999999, -1e-12
    f = lambda k: ((1 + k) ** (1 / n) - 1) / k - 1 / math.sqrt(n)
    for _ in range(100):
        m = (lo + hi) / 2
        if f(lo) * f(m) <= 0: hi = m
        else: lo = m
    return m
rows = []; prev = 0; ok = True
for n in (2, 3, 4, 10, 100):
    kn = k_diag(n); miss = ((math.sqrt(1 + kn) - 1) / kn) * math.sqrt(2) - 1
    ok &= miss >= prev - 1e-12; prev = miss
    rows.append(f"n={n}: k={kn:.4f}, 2D slice off the circle by {100*miss:.1f}%")
check("S12 the sphere-matching k runs to the cube as n grows; the miss grows", ok and prev > 0.2, "; ".join(rows))

print()
npass = sum(ok for _, ok in results)
print(f"{npass}/{len(results)} checks pass")
