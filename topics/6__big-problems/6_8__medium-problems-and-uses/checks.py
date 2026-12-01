"""Checks for 6.8, medium open problems and real-world uses the law fits.

Four quick tries, picked because they sat at the top of the fit ranking:
  A. Union-closed sets (open problem): on 0/1 bits the law stays a bit only at k = -1 (union) and
     k = -2 (symmetric difference); brute force over every family on 4 points; the entropy method's
     (3 - sqrt 5)/2 barrier as the law's own equation p o p = 1 - p.
  B. Alpha compositing (graphics): "over" is a move y = mx + b, coverage rides the k = -1 dial,
     and the order error of two layers is the README's commutator b1*b2*(k1 - k2).
  C. Floating-point rounding (numerics): relative errors compose by the law at k = 1; worst case
     gamma_n, and real float32 sums grow like sqrt(n)*u, which the law's log explains.
  D. Performance attribution (finance): Carino's linking coefficient is the law's log over the
     plain difference, and it makes per-period effects add up to the compounded total.
Each check well under 1 s, the whole file well under 10 s. Run through tools/run_checks.py.
"""
import math, time
import numpy as np

T0 = time.time()
passed = failed = 0
slowest = 0.0


def check(name, ok, t_start):
    global passed, failed, slowest
    dt = time.time() - t_start
    slowest = max(slowest, dt)
    ok = bool(ok) and dt < 1.0
    print(("PASS " if ok else "FAIL ") + name)
    passed += ok
    failed += not ok


def law(a, b, k):
    return a + b + k * a * b


rng = np.random.default_rng(20261201)

# --- A. Union-closed sets ------------------------------------------------------------------------
t = time.time()
bit_ks = [k / 4 for k in range(-16, 9) if all(law(a, b, k / 4) in (0, 1) for a in (0, 1) for b in (0, 1))]
or_ok = all(law(a, b, -1) == (a | b) for a in (0, 1) for b in (0, 1))
xor_ok = all(law(a, b, -2) == (a ^ b) for a in (0, 1) for b in (0, 1))
check(f"A1 bits stay bits only at k = -1 (union, OR) and k = -2 (symmetric difference, XOR): found {bit_ks}",
      bit_ks == [-2.0, -1.0] and or_ok and xor_ok, t)

t = time.time()
# 1 o_k 1 = 2 + k, so a bit stays a bit exactly when 2 + k is 0 or 1: the reason, for every real k
check("A2 the reason: 1 o_k 1 = 2 + k, which is a bit only for k = -2 or k = -1",
      all((law(1, 1, k) in (0, 1)) == (k in (-2, -1)) for k in np.linspace(-5, 5, 401).round(6).tolist() + [-2, -1]), t)

# Every family of subsets of {0,1,2,3}: a 16-bit mask, bit s set when subset s is a member.
N = 4
S = 1 << N
fam = np.arange(1 << S, dtype=np.uint32)
member = ((fam[:, None] >> np.arange(S, dtype=np.uint32)) & 1).astype(np.int32)   # (65536, 16)
contains = np.array([[(s >> x) & 1 for x in range(N)] for s in range(S)], dtype=np.int32)  # (16, 4)
size = member.sum(1)
freq = member @ contains                                                             # members holding x


def closed_under(op):
    ok = np.ones(fam.shape, bool)
    for i in range(S):
        for j in range(i, S):
            u = op(i, j)
            ok &= ~((member[:, i] == 1) & (member[:, j] == 1) & (member[:, u] == 0))
    return ok


t = time.time()
uc = closed_under(lambda i, j: i | j)
nonempty_member = member[:, 1:].sum(1) > 0
test = uc & nonempty_member
frankl = (2 * freq.max(1) >= size)
n_uc = int(uc.sum())
check(f"A3 Frankl holds for all {int(test.sum())} union-closed families on 4 points with a nonempty member "
      f"({n_uc} union-closed families in all)", bool(frankl[test].all()), t)

t = time.time()
xc = closed_under(lambda i, j: i ^ j)
xs = xc & (size > 0)
half = np.all((freq == 0) | (2 * freq == size[:, None]), axis=1)
check(f"A4 at k = -2 the same question has an exact answer: in all {int(xs.sum())} XOR-closed families "
      f"every point is in exactly half the members or in none", bool(half[xs].all()) and int(xs.sum()) == 67, t)

t = time.time()
# the barrier: q = 1 - p is the lift on the k = -1 dial (the chance a point is missing);
# union with an independent copy squares it: p o p = 1 - (1 - p)^2.
pstar = (3 - math.sqrt(5)) / 2
phi = (1 + math.sqrt(5)) / 2
eq_ok = abs(law(pstar, pstar, -1) - (1 - pstar)) < 1e-15 and abs((1 - pstar) - 1 / phi) < 1e-15
best = 0.3828852549667978   # Costa and Sadhu 2026, arXiv:2610.02295
check(f"A5 the barrier p* = (3 - sqrt 5)/2 = {pstar:.6f} solves p o p = 1 - p; its lift is 1/phi = {1/phi:.6f}; "
      f"best known {best} sits just past it and below 1/2", eq_ok and pstar < best < 0.5, t)

t = time.time()
H = lambda x: 0.0 if x in (0.0, 1.0) else -x * math.log2(x) - (1 - x) * math.log2(1 - x)
gain = lambda p: H(law(p, p, -1)) - H(p)
grid = np.linspace(0.01, 0.49, 481)
sign_change = [p for p, q in zip(grid[:-1], grid[1:]) if gain(p) > 0 >= gain(q)]
check(f"A6 why it is a barrier: the union's entropy gain H(p o p) - H(p) is positive below p* and turns at "
      f"{sign_change[0]:.3f} (the mirror H(x) = H(1 - x) brings p o p back to H(p) when p o p = 1 - p)",
      len(sign_change) == 1 and abs(sign_change[0] - pstar) < 0.002, t)

# --- B. Alpha compositing ------------------------------------------------------------------------
def over(layer, x):
    """Paint a layer (alpha a, straight colour s) over a background value x: y = (1 - a) x + a s."""
    a, s = layer
    return (1 - a) * x + a * s


t = time.time()
L = rng.uniform(0.05, 0.95, (2000, 2, 2))   # 2000 random pairs of (alpha, colour)
x = rng.uniform(0, 1, 2000)
ab = over(tuple(L[:, 0].T), over(tuple(L[:, 1].T), x))   # layer 1 on top of layer 2
m = (1 - L[:, 0, 0]) * (1 - L[:, 1, 0])
b = over(tuple(L[:, 0].T), L[:, 1, 0] * L[:, 1, 1])
cov = 1 - m
check("B1 'over' is the move y = mx + b with m = 1 - alpha and b = alpha*colour; stacking multiplies slopes, "
      "so coverage composes by the law at k = -1 in either order",
      np.allclose(ab, m * x + b) and np.allclose(cov, law(L[:, 0, 0], L[:, 1, 0], -1)), t)

t = time.time()
a1, s1, a2, s2 = L[:, 0, 0], L[:, 0, 1], L[:, 1, 0], L[:, 1, 1]
ba = over((a2, s2), over((a1, s1), x))     # the other order
err = ab - ba
b1, b2, k1, k2 = a1 * s1, a2 * s2, -1 / s1, -1 / s2   # each layer's dial: centre at its colour
check("B2 the order error is a1*a2*(s1 - s2), the README's commutator b1*b2*(k1 - k2) with k = -1/colour",
      np.allclose(err, a1 * a2 * (s1 - s2)) and np.allclose(err, b1 * b2 * (k1 - k2)), t)

t = time.time()
same = over((a1, s1), over((a2, s1), x)) - over((a2, s1), over((a1, s1), x))
check("B3 two layers commute exactly when they share a colour (one dial line through (0, 1))",
      np.allclose(same, 0) and np.all(np.abs(err[np.abs(s1 - s2) > 0.01]) > 0), t)

t = time.time()


def wboit(alphas, colours, bg, w=None):
    """Weighted blended order-independent transparency (McGuire and Bavoil 2013), weights w."""
    w = np.ones_like(alphas) if w is None else w
    num = (alphas * w * colours).sum(-1)
    den = (alphas * w).sum(-1)
    T = np.prod(1 - alphas, -1)
    return num / den * (1 - T) + bg * T


def exact(alphas, colours, bg):
    y = bg
    for i in range(alphas.shape[-1] - 1, -1, -1):  # back to front
        y = over((alphas[..., i], colours[..., i]), y)
    return y


A = rng.uniform(0.1, 0.9, (500, 6))
Csame = np.repeat(rng.uniform(0, 1, (500, 1)), 6, 1)
Cmix = rng.uniform(0, 1, (500, 6))
bg = rng.uniform(0, 1, 500)
e_same = np.abs(wboit(A, Csame, bg) - exact(A, Csame, bg)).max()
e_mix = np.abs(wboit(A, Cmix, bg) - exact(A, Cmix, bg)).mean()
check(f"B4 blended OIT is exact on one dial (6 layers, one colour: error {e_same:.1e}) and only approximate "
      f"off it (mixed colours: mean error {e_mix:.3f})", e_same < 1e-12 and e_mix > 0.01, t)

# --- C. Floating-point rounding ------------------------------------------------------------------
t = time.time()
ok = True
for u in (2.0 ** -24, 2.0 ** -53):
    for n in (10, 1000, 10 ** 5, 10 ** 6):
        if n * u >= 1:
            continue
        worst = math.expm1(n * math.log1p(u))     # u o u o ... o u, n times, at k = 1
        gamma = n * u / (1 - n * u)
        ok &= worst <= gamma
check("C1 n relative errors of size u compose at k = 1 to (1 + u)^n - 1, never above Higham's gamma_n = nu/(1 - nu)", ok, t)

t = time.time()
d = rng.uniform(-2.0 ** -24, 2.0 ** -24, (200, 1000))
theta = np.expm1(np.log1p(d).sum(1))
prod = np.prod(1 + d, 1) - 1
check("C2 the law's log turns the n-fold composition into a sum: log(1 + theta_n) = sum of log(1 + delta_i)",
      np.allclose(theta, prod, rtol=1e-6, atol=1e-12), t)

t = time.time()
u32 = 2.0 ** -24
rows = []
for n in (10 ** 2, 10 ** 3, 10 ** 4, 10 ** 5):
    xs = rng.uniform(0, 1, (8, n))
    s32 = np.cumsum(xs.astype(np.float32), axis=1)[:, -1].astype(np.float64)   # sequential float32 sum
    s64 = xs.astype(np.float32).astype(np.float64).sum(1)
    rel = np.median(np.abs(s32 - s64) / s64)
    rows.append((n, rel / (math.sqrt(n) * u32), rel / ((n - 1) * u32 / (1 - (n - 1) * u32))))
sqrt_ratio = [r[1] for r in rows]
worst_ratio = [r[2] for r in rows]
check("C3 real float32 sums (n = 1e2 to 1e5): error / (sqrt(n) u) stays between 0.05 and 5 "
      f"({', '.join(f'{v:.2f}' for v in sqrt_ratio)}), while error / gamma_n falls "
      f"({', '.join(f'{v:.4f}' for v in worst_ratio)})",
      all(0.05 < v < 5 for v in sqrt_ratio) and worst_ratio[-1] < worst_ratio[0] / 10, t)

# --- D. Performance attribution ------------------------------------------------------------------
t = time.time()
ok = True
gap_seen = 0.0
for trial in range(200):
    T = 12
    Rt = rng.normal(0.01, 0.04, T)      # monthly portfolio returns
    Bt = Rt - rng.normal(0.002, 0.01, T)  # benchmark
    R = np.expm1(np.log1p(Rt).sum())    # R1 o R2 o ... at k = 1
    B = np.expm1(np.log1p(Bt).sum())
    kt = (np.log1p(Rt) - np.log1p(Bt)) / (Rt - Bt)
    K = (math.log1p(R) - math.log1p(B)) / (R - B)
    linked = (kt / K * (Rt - Bt)).sum()
    ok &= abs(linked - (R - B)) < 1e-12
    gap_seen = max(gap_seen, abs((Rt - Bt).sum() - (R - B)))
check(f"D1 Carino's coefficients (the law's log over the plain difference) make 12 monthly excess returns add up "
      f"to the compounded excess exactly; plain adding misses by up to {gap_seen:.4f} (the corner terms)",
      ok and gap_seen > 1e-3, t)

total = time.time() - T0
print(f"slowest check under 1 s: {'yes' if slowest < 1 else 'no'}; whole file under 10 s: {'yes' if total < 10 else 'no'}")
print(f"{passed} of {passed + failed} checks pass")
