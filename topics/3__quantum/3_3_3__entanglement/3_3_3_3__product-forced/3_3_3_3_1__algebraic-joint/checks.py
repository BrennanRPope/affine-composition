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
print("ALL PASS" if ok_all else "SOME FAIL")
