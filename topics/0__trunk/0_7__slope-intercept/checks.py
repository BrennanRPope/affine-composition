"""The law in the letters of y = m·x + b, and its polar view.
Run: python3 checks.py  (needs sympy, numpy). Each line is one claim on README.md; it fails by assert."""
import json, math
import numpy as np
import sympy as sp

results = []
def check(name, ok):
    results.append((name, bool(ok)))
    print(("PASS " if ok else "FAIL ") + name)

z = lambda e: sp.simplify(sp.expand(e)) == 0
m1, b1, m2, b2, x, k, k1, k2, a, b, c, d, s = sp.symbols('m1 b1 m2 b2 x k k1 k2 a b c d s')
law = lambda u, v, kk=k: u + v + kk*u*v
comp = lambda f, g: (f[0]*g[0], f[0]*g[1] + f[1])           # do g first, then f
app = lambda f, t: f[0]*t + f[1]
T = lambda u, kk=k: (1 + kk*u, u)                            # the law's element u as y = m x + b

# ---------- A. y = m x + b as a thing you do and stack ----------
f, g = (m1, b1), (m2, b2)
check("A1 doing (m2, b2) then (m1, b1) is y = (m1 m2) x + (m1 b2 + b1)", z(app(f, app(g, x)) - app(comp(f, g), x)))
h = (sp.Symbol('m3'), sp.Symbol('b3'))
check("A2 stacking is associative", all(z(p - q) for p, q in zip(comp(comp(f, g), h), comp(f, comp(g, h)))))
check("A3 y = 1 x + 0 is the identity", comp((1, 0), f) == f and all(z(p - q) for p, q in zip(comp(f, (1, 0)), f)))
inv = (1/m1, -b1/m1)
check("A4 undoing y = m x + b is y = x/m - b/m (needs m != 0)", all(z(p - q) for p, q in zip(comp(f, inv), (1, 0))))
check("A5 order matters: doubling then adding 1 is not adding 1 then doubling", comp((2, 0), (1, 1)) != comp((1, 1), (2, 0)))
gap = comp(f, g)[1] - comp(g, f)[1]
check("A6 the slopes always agree; the order gap is in the intercept: (m1 - 1) b2 - (m2 - 1) b1",
      z(comp(f, g)[0] - comp(g, f)[0]) and z(gap - ((m1 - 1)*b2 - (m2 - 1)*b1)))

# ---------- B. The law is one line in the (b, m) plane ----------
check("B1 element a is the map with slope m = 1 + k a (the lift) and intercept b = a: T_a o T_b = T_(a o_k b)",
      all(z(p - q) for p, q in zip(comp(T(a), T(b)), T(law(a, b)))))
check("B2 slopes multiply; intercepts combine by the law itself",
      z(comp(T(a), T(b))[0] - T(a)[0]*T(b)[0]) and z(comp(T(a), T(b))[1] - law(a, b)))
check("B3 every law map sits on the dial line m = k b + 1 (itself a y = m x + b line, slope k, through (0, 1))",
      z(T(a)[0] - (k*T(a)[1] + 1)))
check("B4 the dial line meets m = 0 at b = -1/k: the wall is its b-intercept", sp.solve(sp.Eq(k*b + 1, 0), b) == [-1/k])
check("B5 every law map fixes x = -1/k, so every graph y = (1 + k a) x + a passes through (-1/k, -1/k)",
      z(app(T(a), -1/k) + 1/k))
check("B6 at the wall the slope is 0: the map squashes the whole line onto -1/k", z(T(-1/k)[0]) and z(app(T(-1/k), x) + 1/k))
check("B7 undoing T_a is T of the way back -a/(1 + k a)",
      all(z(p - q) for p, q in zip((1/T(a)[0], -T(a)[1]/T(a)[0]), T(-a/(1 + k*a)))))
check("B8 dial 0 is the translations y = x + b, and the law is plain adding", T(a, 0) == (1, a) and law(a, b, 0) == a + b)
cc = sp.Symbol('cc')
lim = [sp.limit(e, k, sp.oo) for e in T(cc/k)]
check("B9 at large k with k a held fixed, maps tend to y = (1 + c) x: pure scaling about 0, the multiplying end",
      lim == [1 + cc, 0])

# ---------- C. Order matters exactly when the dials differ ----------
gd = comp(T(a, k1), T(b, k2))[1] - comp(T(b, k2), T(a, k1))[1]
check("C1 for maps on dial lines k1 and k2 the order gap is a b (k1 - k2)", z(gd - a*b*(k1 - k2)))
check("C2 so two maps that move (b1, b2 != 0) commute exactly when (m1 - 1)/b1 = (m2 - 1)/b2: the same dial",
      z(gap.subs({m1: 1 + k*b1, m2: 1 + k*b2})))
check("C3 the full y = m x + b group is the 2D plane of (b, m), m != 0; the law is the 1D slice through the identity on one line",
      sp.Matrix([[sp.diff(T(a)[1], a)], [sp.diff(T(a)[0], a)]]).rank() == 1)

# ---------- D. Where the letters keep working: the second dial adds a bottom row ----------
M = lambda u: sp.Matrix([[1 + k*u, u], [-d*u, 1]])           # x -> (m x + b)/(c x + 1), c = -d u
F = (a + b + k*a*b)/(1 - d*a*b)
P = M(a)*M(b)
check("D1 the plane law (a + b + k a b)/(1 - d a b) is x -> (m x + b)/(c x + 1) with m = 1 + k a, b = a, c = -d a, at x = b",
      z((M(a)[0, 0]*b + M(a)[0, 1])/(M(a)[1, 0]*b + 1) - F))
check("D2 and those maps stack: M_a M_b = (1 - d a b) M_(a +plane b)", z((P - (1 - d*a*b)*M(F)).applyfunc(sp.simplify).norm()))

rng = np.random.default_rng(7)
I3 = np.eye(3)
A, B = rng.normal(size=(3, 3)), rng.normal(size=(3, 3))
kn = 0.7
lawM = lambda X, Y: X + Y + kn*X@Y
mapM = lambda X: (I3 + kn*X, X)
compM = lambda F_, G_: (F_[0]@G_[0], F_[0]@G_[1] + F_[1])
L = compM(mapM(A), mapM(B))
check("D3 matrices: X -> (I + k A) X + A keeps the letters; m is a matrix, b is a matrix, and T_A o T_B = T_(A o_k B)",
      np.allclose(L[0], I3 + kn*lawM(A, B)) and np.allclose(L[1], lawM(A, B)))
check("D4 matrices: the order gap is k [A, B], not zero", np.allclose(lawM(A, B) - lawM(B, A), kn*(A@B - B@A))
      and not np.allclose(A@B, B@A))
check("D5 matrices: every map fixes -I/k", np.allclose((I3 + kn*A)@(-I3/kn) + A, -I3/kn))
def qmat(q):                                                  # quaternion as a 4x4 real matrix (left multiplication)
    w_, x_, y_, z_ = q
    return np.array([[w_, -x_, -y_, -z_], [x_, w_, -z_, y_], [y_, z_, w_, -x_], [z_, -y_, x_, w_]])
qa, qb = qmat(rng.normal(size=4)), qmat(rng.normal(size=4))
I4 = np.eye(4)
Lq = compM((I4 + kn*qa, qa), (I4 + kn*qb, qb))
check("D6 quaternions: the same letters work, and order matters", np.allclose(Lq[1], qa + qb + kn*qa@qb)
      and not np.allclose(qa@qb, qb@qa))

# ---------- E. The polar view: radius and angle of the slope ----------
# On the line the slope m = 1 + k a is a radius |m| and a sign (angle 0 or pi); with complex a it is r e^(i theta).
kc = 0.8
av = rng.normal(size=6) + 1j*rng.normal(size=6)
ok_r = ok_t = True
for u, v in zip(av[:3], av[3:]):
    mu, mv, mw = 1 + kc*u, 1 + kc*v, 1 + kc*(u + v + kc*u*v)
    ok_r &= math.isclose(abs(mw), abs(mu)*abs(mv), rel_tol=1e-12)
    ok_t &= math.isclose(math.remainder(np.angle(mw) - np.angle(mu) - np.angle(mv), 2*math.pi), 0, abs_tol=1e-12)
check("E1 polar: composing multiplies the radii |m|", ok_r)
check("E2 polar: composing adds the angles arg m (mod 2 pi)", ok_t)
Lg = lambda u, kk=k: sp.log(1 + kk*u)/kk
ap, bp, kp = sp.symbols('ap bp kp', positive=True)          # on the identity's side of the wall, where ln is real
check("E3 log view: L(a) = ln(1 + k a)/k turns the law into plain adding (on the identity's side of the wall)",
      z(sp.expand_log(Lg(law(ap, bp, kp), kp) - Lg(ap, kp) - Lg(bp, kp), force=True)))
check("E4 and L(a) -> a as k -> 0: the log view of dial 0 is the identity", sp.limit(Lg(a), k, 0) == a)
check("E5 the wall is the polar origin r = 0, the one point with no angle and no log", z((1 + k*(-1/k))))
neg = [1 + kc*u for u in (-2.0, -3.0)]                          # two slopes past the wall: angle pi each
check("E6 on the real line, a slope past the wall has angle pi; two of them make angle 2 pi = 0, back on the identity's side",
      all(mm < 0 for mm in neg) and neg[0]*neg[1] > 0)

# ---------- F. Three root families of angle, from the second dial s = eps^2 ----------
U1, V1, U2, V2 = sp.symbols('U1 V1 U2 V2')
mul = lambda p, q: (p[0]*q[0] + s*p[1]*q[1], p[0]*q[1] + p[1]*q[0])   # (U + V eps)(U' + V' eps), eps^2 = s
N = lambda p: p[0]**2 - s*p[1]**2
pq = mul((U1, V1), (U2, V2))
check("F1 for every s the size N = U^2 - s V^2 of a lift multiplies (the radius)", z(N(pq) - N((U1, V1))*N((U2, V2))))
v1, v2 = V1/U1, V2/U2
check("F2 for every s the slope v = V/U composes by (v1 + v2)/(1 + s v1 v2)", z(pq[1]/pq[0] - (v1 + v2)/(1 + s*v1*v2)))
t1, t2 = sp.symbols('t1 t2', real=True)
check("F3 s = -1: v = tan theta, so the angles add (circular, polar)",
      z(sp.expand_trig(sp.tan(t1 + t2)) - ((sp.tan(t1) + sp.tan(t2))/(1 - sp.tan(t1)*sp.tan(t2)))))
check("F4 s = 0: v adds plainly (dual numbers, a shear; the angle is a slope, rectilinear)",
      z(((v1 + v2)/(1 + 0*v1*v2)) - (v1 + v2)))
check("F5 s = +1: v = tanh phi, so the rapidities add (hyperbolic angle)",
      z(sp.expand_trig(sp.tanh(t1 + t2)) - ((sp.tanh(t1) + sp.tanh(t2))/(1 + sp.tanh(t1)*sp.tanh(t2)))))
check("F6 the unit sizes N = 1 are a circle (s = -1), two lines U = +-1 (s = 0) and a hyperbola (s = +1)",
      N((sp.cos(t1), sp.sin(t1))).subs(s, -1).simplify() == 1 and N((1, t1)).subs(s, 0) == 1
      and N((sp.cosh(t1), sp.sinh(t1))).subs(s, 1).simplify() == 1)

passed = sum(ok for _, ok in results)
print(f"\n{passed} of {len(results)} pass")
json.dump({"pass": passed, "total": len(results), "checks": [n for n, _ in results]},
          open("results.json", "w"), indent=1)
assert passed == len(results)
