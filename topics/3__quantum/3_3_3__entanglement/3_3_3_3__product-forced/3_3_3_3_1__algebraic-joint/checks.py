"""3.3.3.3.1 checks: can a frame or a chart remove the tear at the wall, and is the tear map really a model?
Pure numpy, under a second, fixed seed. Prints checks_output.txt-style lines.

Lean (Lean_3_3_3_3_1__AlgebraicJoint.lean) proves the algebra on integer cells; these checks run the same maps on real
and complex cells, where "near the wall" can be made small:
  A. the real tear map P(m) = (m, sign(det m)·m): multiplies, keeps numbers, and jumps by 2 at the wall however close;
  B. the complex impostor of 3.3.3.3 round 4, M(m) = m ⊕ conj(m)·det m/|det m|: it commutes with the second chart
     (M(1/m) = 1/M(m)), so the chart sees the same map; and its copy, compared up to scale (projectively, so no choice
     of frame or units can matter), still depends on the direction of approach at the wall;
  C. a change of units moves the wall's value -1/k but never its slope 0."""
import numpy as np

rng = np.random.default_rng(20261203)
ok_all = True

def check(name, ok, detail):
    global ok_all
    ok_all &= bool(ok)
    print(f"  {'PASS' if ok else 'FAIL'}: {name}")
    print(f"        {detail}")

print("A. The real tear map: everything but adding and smoothness holds")
tw = lambda m: np.sign(np.linalg.det(m)) * m
err = max(np.abs(tw(a @ b) - tw(a) @ tw(b)).max() for a, b in
          ((rng.normal(size=(2, 2)), rng.normal(size=(2, 2))) for _ in range(200)))
check("the twisted copy multiplies (200 random real pairs)", err < 1e-12, f"largest error {err:.1e}")
nums = [-3.0, -0.5, 0.7, 2.0]
check("numbers stay numbers: t goes to t", all(np.allclose(tw(t * np.eye(2)), t * np.eye(2)) for t in nums),
      f"t = {nums}")
I, F = np.eye(2), np.diag([1.0, -1.0])
gap_add = np.abs(tw(I + F) - (tw(I) + tw(F))).max()
check("it doesn't add: I and diag(1, -1)", gap_add > 1, f"|P(I + F) - P(I) - P(F)| = {gap_add:.1f}")
eps = [1e-1, 1e-4, 1e-8, 1e-12]
jumps = [float(np.abs(tw(np.diag([1, e])) - tw(np.diag([1, -e]))).max()) for e in eps]
check("the tear: copies of diag(1, e) and diag(1, -e) differ by 2 however small e", np.allclose(jumps, 2),
      f"e = {eps}: jumps {jumps}")

print()
print("B. The complex impostor under the second chart and up to scale")
def M(m):
    d = np.linalg.det(m)
    z = np.zeros((2, 2), complex)
    return np.block([[m, z], [z, np.conj(m) * d / abs(d)]])
cm = lambda: rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
err = max(np.abs(M(a @ b) - M(a) @ M(b)).max() for a, b in ((cm(), cm()) for _ in range(200)))
check("it multiplies (200 random complex pairs)", err < 1e-12, f"largest error {err:.1e}")
err = max(np.abs(M(np.linalg.inv(a)) - np.linalg.inv(M(a))).max() for a in (cm() for _ in range(200)))
check("the second chart y = 1/m sees the same map: M(1/m) = 1/M(m)", err < 1e-12,
      f"largest error {err:.1e}; so it tears at both walls, m = 0 and m = infinity, the same way")
def cls(m):
    v = M(m).ravel(); return v / np.linalg.norm(v)
def pdist(u, v): return np.sqrt(max(0.0, 1 - abs(np.vdot(u, v)) ** 2))
rows = []
for t in [1e-1, 1e-4, 1e-8]:
    c0, c1 = cls(np.diag([1, t])), cls(np.diag([1, t * np.exp(1j * np.pi / 2)]))
    rows.append(float(pdist(c0, c1)))
check("up to scale (any frame or units) the copy near the wall still depends on the direction of approach",
      min(rows) > 0.4, f"distance between the classes for phase 0 and phase pi/2 at t = 0.1, 1e-4, 1e-8: "
      f"{[round(r, 3) for r in rows]}; the product's copy m ⊕ m gives 0 at every t")

print()
print("C. Units move the wall's value, not its slope")
ks = [0.5, 1.0, 2.0, -3.0]
check("the wall's value is -1/k, its slope 1 + k·(-1/k) is 0 on every dial",
      all(abs(1 + k * (-1 / k)) < 1e-15 for k in ks), f"k = {ks}: values {[-1 / k for k in ks]}")

print()
print("D. The append-only log: a log whose entries wrap round (mod 5) breaks the algebraic reading")
p5 = 5
def mm(x, y): return (x @ y) % p5
def tw(x): return (int(round(np.linalg.det(x))) % p5) ** 2 % p5 * x % p5
X = rng.integers(0, p5, size=(400, 2, 2)); Y = rng.integers(0, p5, size=(400, 2, 2))
mult_ok = all((tw(mm(a, b)) == mm(tw(a), tw(b))).all() for a, b in zip(X, Y))
keep_ok = all((tw(t * np.eye(2, dtype=int) % p5) == t * np.eye(2, dtype=int) % p5).all() for t in range(p5))
gaps = sum(not (tw((a + b) % p5) == (tw(a) + tw(b)) % p5).all() for a, b in zip(X, Y))
check("mod 5, m -> det(m)^2 m is a polynomial that multiplies and keeps numbers, yet doesn't add", mult_ok and keep_ok and gaps > 0,
      f"multiplies on 400 random pairs: {mult_ok}; keeps all 5 numbers: {keep_ok}; adds wrongly on {gaps} of 400 pairs; 2 - 2^5 mod 5 = {(2 - 32) % 5}")
t2 = 2 * np.eye(2); moved = np.abs(np.linalg.det(t2) ** 2 * t2 - t2).max()
check("over the reals the same map moves numbers, so the reading still rules it out there", moved > 0, f"det(2I)^2 . 2I - 2I = {moved:.0f} per diagonal entry")
print()
print("E. Adding and multiplying are the operation's own dials")
def circ(k, a, b): return a + b + k * a * b
def times(a, b): return circ(0, circ(1, circ(0, a, -1), circ(0, b, -1)), 1)
A = rng.integers(-50, 50, size=1000); B = rng.integers(-50, 50, size=1000)
err = max(abs(times(a, b) - a * b) + abs(circ(0, a, b) - (a + b)) for a, b in zip(A, B))
check("dial 0 adds, and ((a o0 -1) o1 (b o0 -1)) o0 1 = a.b", err == 0, f"largest miss over 1000 integer pairs: {err}")
# one dial: every dial-1 term built from x, y and numbers, up to depth 3, is the wall whenever x or y is -1
import itertools
terms = [("x",), ("y",)] + [("n", c) for c in (-2, -1, 0, 1, 2)]
def ev(t, x, y):
    if t[0] == "x": return x
    if t[0] == "y": return y
    if t[0] == "n": return t[1]
    return circ(1, ev(t[1], x, y), ev(t[2], x, y))
def has(t, v): return t[0] == v or (t[0] == "o" and (has(t[1], v) or has(t[2], v)))
layer = terms
for _ in range(2):
    layer = layer + [("o", s_, t_) for s_ in layer for t_ in layer][:4000]
absorb = all(ev(t, -1, 3) == -1 for t in layer if has(t, "x")) and all(ev(t, 3, -1) == -1 for t in layer if has(t, "y"))
sums = sum(all(ev(t, a, b) == a + b for a in range(-3, 4) for b in range(-3, 4)) for t in layer)
check("on one dial the wall absorbs every term that touches it, so no one-dial term adds", absorb and sums == 0,
      f"{len(layer)} dial-1 terms: every term with x is -1 at x = -1, every term with y is -1 at y = -1; terms equal to x + y: {sums}")
print()
print("F. One dial plus a log; equating two frames' dials")
ell = lambda a: np.log1p(a)          # log(1 + a): dial 1 to plain adding
ellinv = lambda y: np.expm1(y)
inv1 = lambda a: -a / (1 + a)          # the operation's own inverse on dial 1
xs = rng.uniform(-0.9, 3, 500); ys = rng.uniform(-0.9, 3, 500)
e_add = np.abs(ell(circ(1, xs, ys)) - ell(xs) - ell(ys)).max()
plus = lambda a, b: ell(circ(1, ellinv(a), ellinv(b)))      # a + b from dial 1 and the log
e_plus = np.abs(plus(xs, ys) - (xs + ys)).max()
check("the log turns dial 1 into adding, so dial 1 with the log and its inverse gives plain adding too", max(e_add, e_plus) < 1e-12,
      f"log(1 + a o1 b) - log(1 + a) - log(1 + b): {e_add:.0e}; log(1 + (e^a - 1) o1 (e^b - 1)) - (a + b): {e_plus:.0e}")
# the log lets the tear back in: sign(x) from dial 1, the log, its inverse, numbers and the operation's inverse
recip = lambda w: 1 + inv1(w - 1)                       # 1/w
absx = lambda x: ellinv(0.5 * ell(x * x - 1)) + 1      # |x| = exp(log(x^2)/2)
sgn = lambda x: x * recip(absx(x))
pts = np.array([1e-1, 1e-2, 1e-3])
jump = np.abs(sgn(pts) - sgn(-pts))
check("with the log the impostor's ingredient is buildable: sign(x), which jumps by 2 at the wall", np.allclose(jump, 2, atol=1e-6),
      f"sign(e) - sign(-e) for e = 1e-1, 1e-2, 1e-3 (rounding in log(x^2) grows closer in): {[round(float(v), 12) for v in jump]}; undefined at x = 0, where log(x^2) blows up")
# equating dials: log translator k -> k' is m -> m^(k'/k) on slopes
k, kp = 0.7, 1.3
L = lambda a, kk: np.log1p(kk * a) / kk
Linv = lambda y, kk: np.expm1(kk * y) / kk
T = lambda a: Linv(L(a, k), kp)
a = rng.uniform(-1 / k + 0.05, 2, 500); b = rng.uniform(-1 / k + 0.05, 2, 500)
e_T = np.abs(T(circ(k, a, b)) - circ(kp, T(a), T(b))).max()
e_pow = np.abs((1 + kp * T(a)) - (1 + k * a) ** (kp / k)).max()
near = 1 + kp * T(np.array([-1 / k + 1e-3, -1 / k + 1e-6]))
check("the log equates dial 0.7 with dial 1.3: it carries one operation to the other, and on slopes it is m -> m^(k'/k)",
      e_T < 1e-9 and e_pow < 1e-9, f"carry error {e_T:.0e}; slope power error {e_pow:.0e}; near the wall the copy's slope is {near[0]:.1e}, {near[1]:.1e}, so the walls line up (a negative ratio would send the wall to infinity instead)")
to_flat = L(np.array([-1 / k + 1e-3, -1 / k + 1e-9]), k)
check("to the flat dial the wall goes to minus infinity: the flat dial has no wall to receive it", to_flat[1] < to_flat[0] < -5,
      f"log(1 + k a)/k at 1e-3 and 1e-9 from the wall: {to_flat[0]:.1f}, {to_flat[1]:.1f}")
print()
print("ALL PASS" if ok_all else "SOME FAIL")
