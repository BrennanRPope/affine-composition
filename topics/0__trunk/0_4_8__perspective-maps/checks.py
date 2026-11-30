"""Checks for 0.4.8, perspective (projective) maps and the law.

Three groups:
  P  the law inside perspective maps (central collineations, the plane law, cameras, the celestial sphere)
  L  the ladder of view-change families that close up (Lie's line: 1, 2, 3; the plane: 6, 8; nothing finite above)
  Q  where squaring and the vortex ovals sit
Each check is small (well under a second). Run through tools/run_checks.py.
"""
import sys, time
import numpy as np
import sympy as sp

results = []
T = {}


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


def law(a, b, k):
    return a + b + k * a * b


t0 = time.time()
rng = np.random.default_rng(48)
a, b, k, d, p, q = sp.symbols("a b k d p q")

# ======================================================================================
# P. The law inside perspective maps
# ======================================================================================

# P1 perspective collineations with a shared centre v and axis w compose by the law, k = w.v, in every dimension
ok = True
for n in (1, 2, 3):
    v = sp.Matrix(sp.symbols(f"v0:{n + 1}"))
    w = sp.Matrix(sp.symbols(f"w0:{n + 1}"))
    kk = (w.T * v)[0]
    M = lambda t: sp.eye(n + 1) + t * v * w.T
    ok &= sp.expand(M(a) * M(b) - M(law(a, b, kk))) == sp.zeros(n + 1, n + 1)
check("P1 perspective collineations I + a v w^T sharing a centre v and an axis w compose by the law, with k = w.v "
      "(projective line, plane and space)", ok)

# P2 the law's own element is one of them: centre at infinity, axis at the wall
el = sp.Matrix([[1 + k * a, a], [0, 1]])
v1, w1 = sp.Matrix([1, 0]), sp.Matrix([k, 1])
check("P2 the law's element y = (1 + ka)x + a is I + a v w^T with centre v = infinity and axis w = the wall -1/k, "
      "w.v = k", sp.expand(el - (sp.eye(2) + a * v1 * w1.T)) == sp.zeros(2, 2) and (w1.T * v1)[0] == k)

# P3 the wall a = -1/k is a central projection: idempotent, kills the centre, lands on the axis (a perspective drawing)
v = sp.Matrix(sp.symbols("v0:3")); w = sp.Matrix(sp.symbols("w0:3")); kk = (w.T * v)[0]
Pw = sp.eye(3) - v * w.T / kk
check("P3 at the wall (a = -1/k) the collineation is a central projection: P^2 = P, P(centre) = 0, image inside the "
      "axis", sp.simplify(Pw * Pw - Pw) == sp.zeros(3, 3) and sp.simplify(Pw * v) == sp.zeros(3, 1)
      and sp.simplify(w.T * Pw) == sp.zeros(1, 3))

# P4 a = -2/k (lift -1) is the harmonic homology, an involution (projective reflection)
H2 = sp.eye(3) - 2 * v * w.T / kk
check("P4 a = -2/k, lift -1, is the harmonic homology: it undoes itself", sp.simplify(H2 * H2) == sp.eye(3))

# P5 the dial k = w.v does not change under a change of view: centre moves like a vertex, axis like a normal
ok = True
for _ in range(20):
    V = rng.normal(size=3); W = rng.normal(size=3); Hm = rng.normal(size=(3, 3))
    X = np.outer(V, W); Xc = Hm @ X @ np.linalg.inv(Hm)
    V2, W2 = Hm @ V, np.linalg.inv(Hm).T @ W
    ok &= np.allclose(Xc, np.outer(V2, W2)) and abs(W2 @ V2 - W @ V) < 1e-9
check("P5 under any change of view H the centre goes to H v (like a vertex), the axis to H^-T w (like a normal), and "
      "k = w.v stays put", ok)

# P6 lift = the cross-ratio (image, point; axis, centre), kept by every perspective change of view
def cr(z1, z2, z3, z4):
    return (z1 - z3) * (z2 - z4) / ((z1 - z4) * (z2 - z3))


ok = True
for _ in range(30):
    kv, av = rng.normal(), rng.normal()
    m = 1 + kv * av; wall = -1 / kv
    A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    g = lambda z: (A[0, 0] * z + A[0, 1]) / (A[1, 0] * z + A[1, 1])
    Ai = np.linalg.inv(A)
    gi = lambda z: (Ai[0, 0] * z + Ai[0, 1]) / (Ai[1, 0] * z + Ai[1, 1])
    F = lambda z: g(m * gi(z) + av)            # the law's element seen through the view g
    x = rng.normal() + 1j * rng.normal()
    ok &= abs(cr(F(x), x, g(wall), A[0, 0] / A[1, 0]) - m) < 1e-8
check("P6 the lift 1 + ka is the cross-ratio (image, point; axis, centre); a perspective change of view keeps it", ok)

# P7 the plane law F_{k,d} = (a + b + kab)/(1 - dab) is the law at k' = p - q seen through the perspective chart
#    u = a/(1 + q a), where p, q are the roots of x^2 - kx + d (k = p + q, d = pq)
F = (a + b + (p + q) * a * b) / (1 - p * q * a * b)
phi = lambda t: t / (1 + q * t)
check("P7 the plane law (a + b + kab)/(1 - dab) is the law at dial k' = sqrt(k^2 - 4d) seen through the perspective "
      "chart u = a/(1 + q a)", sp.simplify(phi(F) - law(phi(a), phi(b), p - q)) == 0)

# P8 three real kinds, by the sign of k^2 - 4d: law (two walls), plain addition (one), turning (none real)
ok = True
for kv, dv, kind in [(1.0, -2.0, "law"), (2.0, 1.0, "add"), (0.0, 1.0, "turn")]:
    disc = kv * kv - 4 * dv
    al, be = 0.3, 0.45
    Fv = (al + be + kv * al * be) / (1 - dv * al * be)
    pp = (kv + np.sqrt(complex(disc))) / 2; qq = (kv - np.sqrt(complex(disc))) / 2
    ph = lambda t: t / (1 + qq * t)
    ok &= abs(ph(Fv) - law(ph(al), ph(be), pp - qq)) < 1e-12
    if kind == "turn":   # tan addition: the lift sits on the unit circle
        ok &= abs(abs(1 + (pp - qq) * ph(al)) - 1) < 1e-12
        ok &= abs(np.arctan(Fv) - np.arctan(al) - np.arctan(be)) < 1e-12
check("P8 the sign of k^2 - 4d sorts every perspective dial: >0 the law, =0 plain addition, <0 turning (tan addition, "
      "lift on the unit circle)", ok)

# P9 a camera stepping toward a slanted wall: each step as a fraction of the current distance composes by the law,
#    k = n.t, lift = ratio of distances, wall = the camera reaching the plane
ok = True
for _ in range(10):
    nrm = rng.normal(size=3); nrm /= np.linalg.norm(nrm)
    if nrm[2] < 0:
        nrm = -nrm
    d0 = 5.0
    t = rng.normal(size=3); t /= np.linalg.norm(t)
    kc = nrm @ t
    pts = rng.normal(size=(40, 3)); pts -= np.outer(pts @ nrm - d0, nrm)       # points on the plane n.X = d0
    pts = pts[(pts[:, 2] > 0.5)]
    proj = lambda P, c: (P - c) / (P - c)[:, 2:3]
    s1, s2 = 0.7, 1.1
    c1, c2 = s1 * t, (s1 + s2) * t
    dist = lambda c: d0 - nrm @ c
    a1, a2 = -s1 / dist(0 * t), -s2 / dist(c1)
    H = lambda aa: np.eye(3) + aa * np.outer(t, nrm)
    Htot = H(a2) @ H(a1)
    x0 = proj(pts, 0 * t); x2 = proj(pts, c2)
    y = (Htot @ x0.T).T; y = y / y[:, 2:3]
    good = (pts - c2)[:, 2] > 0.2
    ok &= np.allclose(y[good], x2[good], atol=1e-8)
    at = law(a1, a2, kc)
    ok &= np.allclose(Htot, H(at)) and abs((1 + kc * at) - dist(c2) / d0) < 1e-12
check("P9 a camera stepping toward a slanted wall: steps measured as a fraction of the current distance compose by "
      "the law (k = n.t), and the lift is the ratio of distances to the wall", ok)

# P10 the celestial sphere: SL(2,C) acts on light directions by perspective maps; the law's maps (upper triangular)
#     are exactly the Lorentz transformations that keep one light ray
sig = [np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]


def herm(x):
    return x[0] * sig[0] + x[1] * sig[1] + x[2] * sig[2] + x[3] * sig[3]


def unherm(X):
    return np.real(np.array([np.trace(X @ s) / 2 for s in sig]))


ok = True
for _ in range(20):
    A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)); A /= np.sqrt(np.linalg.det(A))
    x = rng.normal(size=4)
    y = unherm(A @ herm(x) @ A.conj().T)
    ok &= abs((x[0] ** 2 - x[1:] @ x[1:]) - (y[0] ** 2 - y[1:] @ y[1:])) < 1e-8   # Minkowski length kept
    zeta = rng.normal() + 1j * rng.normal()
    spin = np.array([zeta, 1.0])
    null = unherm(np.outer(spin, spin.conj()))
    null2 = unherm(A @ herm(null) @ A.conj().T)
    zeta2 = (null2[1] - 1j * null2[2]) / (null2[0] - null2[3])
    ok &= abs(zeta2 - (A[0, 0] * zeta + A[0, 1]) / (A[1, 0] * zeta + A[1, 1])) < 1e-7
U = np.array([[1.3 * np.exp(0.4j), 0.7 - 0.2j], [0, 1 / (1.3 * np.exp(0.4j))]])
ray = np.array([1.0, 0, 0, 1.0])
ray2 = unherm(U @ herm(ray) @ U.conj().T)
ok &= np.allclose(np.cross(ray2[1:], ray[1:]), 0) and ray2[0] > 0
eta = 0.8
B = np.diag([np.exp(eta / 2), np.exp(-eta / 2)])
ok &= np.allclose(unherm(B @ herm(ray) @ B.conj().T), np.exp(eta) * ray)
check("P10 Lorentz transformations act on the sky as perspective maps; the law's maps zeta -> m zeta + b are exactly "
      "those that keep one light ray, and a boost's lift is its Doppler factor e^rapidity", ok)

# P11 perspective-correct texture interpolation: u/w and 1/w are affine in screen space, u alone is not
P1, P2 = np.array([-1.0, 0.0, 2.0]), np.array([1.5, 0.3, 7.0])   # a segment in camera space, u = 0 .. 1
ts = np.linspace(0, 1, 11)
pts3 = P1 + np.outer(ts, P2 - P1)
sx = pts3[:, 0] / pts3[:, 2]
s_lin = (sx - sx[0]) / (sx[-1] - sx[0])           # screen-space fraction
u_naive = s_lin
inv_w = (1 - s_lin) / P1[2] + s_lin / P2[2]
u_over_w = (1 - s_lin) * 0 / P1[2] + s_lin * 1 / P2[2]
u_correct = u_over_w / inv_w
check("P11 graphics: interpolating u/w and 1/w linearly on screen gives the true texture coordinate, interpolating u "
      "does not (perspective is affine only in homogeneous coordinates)",
      np.allclose(u_correct, ts) and np.max(np.abs(u_naive - ts)) > 0.2,
      f"naive error {np.max(np.abs(u_naive - ts)):.2f}")

# ======================================================================================
# L. The ladder of families that close up
# ======================================================================================
x, y = sp.symbols("x y")
br = lambda f, g: sp.expand(f * sp.diff(g, x) - g * sp.diff(f, x))
proj1 = [sp.Integer(1), x, x ** 2]
ok = all(sp.Poly(br(f, g), x).degree() <= 2 for f in proj1 for g in proj1)
check("L1 on the line, the fields 1, x, x^2 (translation, the law's scaling, perspective) close under the bracket: a "
      "3-parameter family", ok)
pq = [(i, j) for i in range(5) for j in range(5) if i != j]
ok = all(sp.expand(br(x ** i, x ** j) - (j - i) * x ** (i + j - 1)) == 0 for i, j in pq)
ok &= br(x ** 2, x ** 3) == x ** 4 and br(x ** 3, x ** 4) == x ** 6
check("L2 any field of degree 3 or more forces higher ones ([x^2, x^3] = x^4, [x^3, x^4] = x^6, ...): nothing finite "
      "above perspective on the line (the easy half of Lie's theorem)", ok)


def vbr(F, G):
    return [sp.expand(sum(F[j] * sp.diff(G[i], v) - G[j] * sp.diff(F[i], v) for j, v in enumerate((x, y))))
            for i in range(2)]


E = x * x + 0, x * y
fields = [(1, 0), (0, 1), (x, 0), (y, 0), (0, x), (0, y), (x * x, x * y), (x * y, y * y)]
fields = [tuple(sp.sympify(c) for c in f) for f in fields]
cs = sp.symbols("c0:8")
ok = True
for i in range(8):
    for j in range(i + 1, 8):
        Bv = vbr(fields[i], fields[j])
        comb = [sum(cs[m] * fields[m][r] for m in range(8)) for r in range(2)]
        eqs = []
        for r in range(2):
            eqs += sp.Poly(sp.expand(Bv[r] - comb[r]), x, y).coeffs()
        ok &= bool(sp.solve(eqs, cs, dict=True))
check("L3 in the plane, the 8 perspective fields (6 affine + 2 quadratic) close under the bracket: PGL(3), the largest "
      "finite family of view changes of the plane", ok)

h = sp.symbols("h0:9")
Hs = sp.Matrix(3, 3, h)
den = Hs[2, 0] * x + Hs[2, 1] * y + Hs[2, 2]
X1 = (Hs[0, 0] * x + Hs[0, 1] * y + Hs[0, 2]) / den
Y1 = (Hs[1, 0] * x + Hs[1, 1] * y + Hs[1, 2]) / den
Jac = sp.simplify(sp.Matrix([[sp.diff(X1, x), sp.diff(X1, y)], [sp.diff(Y1, x), sp.diff(Y1, y)]]).det())
check("L4 a perspective map's area factor is det H/(c.x + e)^3: it keeps area only if c = 0, so the area-keeping "
      "perspective maps are the area-keeping affine maps", sp.simplify(Jac - Hs.det() / den ** 3) == 0
      and sp.simplify(sp.diff(Jac, x)).subs({h[6]: 0, h[7]: 0}) == 0
      and sp.simplify(sp.diff(Jac, x) + 3 * h[6] * Hs.det() / den ** 4) == 0)

# ======================================================================================
# Q. Where squaring and the vortex ovals sit
# ======================================================================================
check("Q1 the law's self-composition is squaring in lift units: 1 + k(x o x) = (1 + kx)^2",
      sp.expand(1 + k * law(x, x, k) - (1 + k * x) ** 2) == 0)
check("Q2 squaring is 2-to-1: x and its mirror through the wall, -2/k - x, square to the same thing (it forgets the "
      "side of the wall), so it is no change of view", sp.simplify(law(x, x, k) - law(-2 / k - x, -2 / k - x, k)) == 0)
z, c, c1, c2 = sp.symbols("z c c1 c2")
it = z
degs = []
for cc in (c1, c2, c):
    it = sp.expand(it ** 2 + cc)
    degs.append(sp.Poly(it, z).degree())
check("Q3 the squaring step u -> u^2 + c does not close: two steps have degree 4, three degree 8 (no finite family "
      "holds it)", degs == [2, 4, 8])
al, be, ga = sp.symbols("alpha beta gamma")
pz = al * z ** 2 + be * z + ga
wv = al * z + be / 2
check("Q4 a change of view by the law (affine) turns every quadratic az^2 + bz + e into u^2 + c, c = ae + b/2 - b^2/4: "
      "that is why the Mandelbrot plane has one complex parameter",
      sp.expand((al * pz + be / 2) - (wv ** 2 + al * ga + be / 2 - be ** 2 / 4)) == 0)
zt = sp.symbols("zeta")
fz = sp.simplify(1 / ((1 / zt) ** 2 + c))
check("Q5 seen through the perspective chart zeta = 1/z, z^2 + c fixes zeta = 0 with slope 0: the Mandelbrot family is "
      "the slice of quadratic rational maps with a critical point fixed at the k = 0 wall",
      sp.simplify(fz.subs(zt, 0)) == 0 and sp.simplify(sp.diff(fz, zt).subs(zt, 0)) == 0)

ok = True
for _ in range(20):
    m1, n1, b1, m2, n2, b2, xx = rng.normal(size=7) + 1j * rng.normal(size=7)
    f1 = lambda t: m1 * t + n1 * np.conj(t) + b1
    f2 = lambda t: m2 * t + n2 * np.conj(t) + b2
    m3, n3 = m2 * m1 + n2 * np.conj(n1), m2 * n1 + n2 * np.conj(m1)
    b3 = m2 * b1 + n2 * np.conj(b1) + b2
    ok &= abs(f2(f1(xx)) - (m3 * xx + n3 * np.conj(xx) + b3)) < 1e-10
check("Q6 the oval maps y = mx + n conj(x) + b close up (all real-affine maps of the plane, 6 parameters); the law's "
      "maps are the slice n = 0", ok)

Xs = sp.Matrix(2, 2, sp.symbols("x0:4"))
lhs = (sp.eye(2) + a * Xs) * (sp.eye(2) + b * Xs)
rhs = (1 - Xs.det() * a * b) * (sp.eye(2) + ((a + b + Xs.trace() * a * b) / (1 - Xs.det() * a * b)) * Xs)
check("Q7 a dial of oval maps I + aX composes by the plane law with k = tr X, d = det X (so by the law through a "
      "perspective chart, P7)", sp.simplify(lhs - rhs) == sp.zeros(2, 2))
st = lambda X: (sp.simplify((a + b + X.trace() * a * b) / (1 - X.det() * a * b)))
check("Q8 a pure stretch composes by velocity addition (a + b)/(1 + ab), a turn by tan addition, a shear by plain "
      "addition: the three kinds of P8",
      st(sp.diag(1, -1)) == sp.simplify((a + b) / (1 + a * b)) and st(sp.Matrix([[0, -1], [1, 0]])) ==
      sp.simplify((a + b) / (1 - a * b)) and st(sp.Matrix([[0, 1], [0, 0]])) == a + b)

print(f"\n{sum(results)} of {len(results)} checks pass  ({time.time() - t0:.1f} s)")
sys.exit(0 if all(results) else 1)
