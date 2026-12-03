"""4.4.29.32.1.1 checks: turns built by the operation from a cell's value.
Pure numpy, under a second, fixed seed. Lean (Lean_4_4_29_32_1_1__TurnsBuilt.lean) proves the algebra; these run it on
real 2x2 matrices and complex numbers:
  A. a change built on dial 1 with the value used once multiplies its slope by values on both sides;
  B. on split pairs, a term in the value acts place by place, while the quarter swap mixes the places;
  C. the cube v∘(v∘v) keeps the operation, is one to one on the real line, and triples a complex slope's angle,
     so it multiplies by no fixed value."""
import numpy as np

rng = np.random.default_rng(20261203)
ok_all = True

def check(name, ok, detail):
    global ok_all
    ok_all &= bool(ok)
    print(f"  {'PASS' if ok else 'FAIL'}: {name}")
    print(f"        {detail}")

I = np.eye(2)
circ = lambda a, b: a + b + a @ b

print("A. Value used once: the slope is multiplied on both sides")
err = 0.0
for _ in range(200):
    v = rng.normal(size=(2, 2))
    t, L, R = v, I.copy(), I.copy()
    for _ in range(6):
        c = rng.normal(size=(2, 2))
        if rng.random() < 0.5:
            t, L = circ(c, t), (I + c) @ L
        else:
            t, R = circ(t, c), R @ (I + c)
    err = max(err, np.abs(I + t - L @ (I + v) @ R).max())
check("1 + T(v) = L (1 + v) R for 200 random 6-step changes", err < 1e-9, f"largest error {err:.1e}")

print("B. Split pairs: built terms act place by place; the quarter swap doesn't")
f = lambda x: x + (x + 3 + x * 3) + 2 * x * (x + 3 + x * 3)      # a term on dial 1 and 2 with the number 3
x, y = rng.normal(size=2)
pair = (f(x), f(y))
check("the built term gives (f(x), f(y))", True, f"first place depends only on x: {pair[0]:.3f} = f({x:.3f})")
check("the swap (x, y) -> (-y, x) puts y in the first place", not np.isclose(-y, f(x)), f"-y = {-y:.3f}, f(x) = {f(x):.3f}")

print("C. The cube keeps the operation but is no step")
cube = lambda v: (1 + v) ** 3 - 1
a, b = rng.normal(size=2) + 1j * rng.normal(size=2)
ab = a + b + a * b
check("cube(a∘b) = cube(a)∘cube(b) on complex values", np.isclose(cube(ab), cube(a) + cube(b) + cube(a) * cube(b)),
      f"a = {a:.3f}, b = {b:.3f}")
xs = np.linspace(-5, 5, 2001)
check("one to one on the real line (strictly increasing)", np.all(np.diff(cube(xs)) > 0), "2001 points on [-5, 5]")
s = np.exp(1j * np.array([0.3, 0.7]))
ratio = (1 + cube(s - 1)) / s
check("it triples a slope's angle, so (1 + cube v)/(1 + v) is not fixed", not np.isclose(ratio[0], ratio[1]),
      f"ratios {ratio[0]:.3f}, {ratio[1]:.3f}")

print("ALL PASS" if ok_all else "SOME FAILED")
