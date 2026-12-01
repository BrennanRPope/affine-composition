"""Checks: why only one complex dial? (tree 4.5.5.1)

The law a o_k b = a + b + k ab; as a map y = m x + b with slope (lift) m = 1 + k a. On the sky over a number
system, the motions that keep one axis fixed are z -> p z q^-1. Groups, matching the page: the axis motions on each
number system (A), requirement 1: one law per axis (R1), requirement 2: one wall, so time can be oriented (R2),
requirement 3: a turn about the axis (R3), and the sieve (S).
Run: python3 tools/run_checks.py topics/4__gravity/4_5_5__spin-networks/4_5_5_1__one-dial/checks.py
(numpy only; well under a second in all)
"""
import math
import numpy as np
import onedial as od


def expm(X, terms=30, squarings=10):
    Y = X / 2 ** squarings; E = np.eye(len(X)); T = np.eye(len(X))
    for n in range(1, terms):
        T = T @ Y / n; E = E + T
    for _ in range(squarings):
        E = E @ E
    return E

rng = np.random.default_rng(4551)
results = []
def check(name, ok, detail):
    results.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")

# ---------------------------------------------------------------- A: the axis motions on each number system
table = {n: (len(B), od.is_abelian(B), od.turn_count(B)) for n in od.SYSTEMS for B in [od.axis_algebra(n)]}
want = {"R": (1, True, 0), "C": (2, True, 1), "split": (2, True, 0), "dual": (2, True, 0), "H": (7, False, 6)}
check("A1 motions fixing one axis (0 and ∞ on the sky), generators z -> x z - z y: (size, commute?, turns)",
      table == want, "  ".join(f"{n}: {table[n]}" for n in od.SYSTEMS))

# A2: over C those motions are z -> m z, and composing them is the law: m(a) m(b) = m(a o_k b), m = 1 + k a
err = 0.0
for _ in range(200):
    k, a, b = (complex(*rng.normal(size=2)) for _ in range(3))
    err = max(err, abs((1 + k * a) * (1 + k * b) - (1 + k * (a + b + k * a * b))))
m = 1.7 * np.exp(0.6j)
check("A2 over C an axis motion is z -> m z: multiplying by one lift m = e^(η + iθ), so composing two is the law",
      err < 1e-12, f"max |m(a)m(b) - m(a∘b)| = {err:.1e} over 200 random complex k, a, b; m = {m:.3f}: boost "
      f"|m| = {abs(m):.2f} (η = {math.log(abs(m)):.3f}), turn arg m = {np.angle(m):.2f} rad")

# A3: the spacetime each number system gives: det [[t+z, w], [w*, t-z]] = t² - z² - N(w); signature of that form
def det_signature(name):
    _, T = od.algebra(name)
    n = T.shape[0]
    conj = np.diag([1] + [-1] * (n - 1))
    N = np.array([[0.5 * (od.mul(T, ei, conj @ ej) + od.mul(T, ej, conj @ ei))[0]
                   for ej in np.eye(n)] for ei in np.eye(n)])
    G = np.zeros((n + 2, n + 2)); G[0, 0] = 1; G[1, 1] = -1; G[2:, 2:] = -N
    ev = np.linalg.eigvalsh(G)
    return int(np.sum(ev > 1e-9)), int(np.sum(ev < -1e-9)), int(np.sum(np.abs(ev) < 1e-9))
sig = {n: det_signature(n) for n in od.SYSTEMS}
want = {"R": (1, 2, 0), "C": (1, 3, 0), "split": (2, 2, 0), "dual": (1, 2, 1), "H": (1, 5, 0)}
check("A3 spacetime from 2×2 Hermitian values over each (det = t² - z² - |w|²): (time, space, null) directions",
      sig == want, "  ".join(f"{n}: {sig[n]}" for n in od.SYSTEMS) + "  (octonions give (1, 9): Kugo–Townsend)")

# ---------------------------------------------------------------- R1: one law per axis
# R1a: the turns about one axis in d space directions are SO(d - 1); they commute only when d - 1 <= 2
comm = {}
for m in (2, 3, 4):
    c = 0.0
    for _ in range(50):
        i, j = rng.choice(m, 2, replace=False); p, q = rng.choice(m, 2, replace=False)
        A = od.rot(m, i, j, rng.uniform(0.2, 3)); B = od.rot(m, p, q, rng.uniform(0.2, 3))
        c = max(c, np.abs(A @ B - B @ A).max())
    comm[m] = c
dims = {n: od.turn_count(od.axis_algebra(n)) for n in ("R", "C", "H")}
check("R1a turns about an axis are SO(d - 1), d = space directions; they compose by one commuting law only for d ≤ 3",
      comm[2] < 1e-12 and comm[3] > 0.1 and comm[4] > 0.1 and dims == {"R": 0, "C": 1, "H": 6},
      f"max |AB - BA|: SO(2) {comm[2]:.0e}, SO(3) {comm[3]:.2f}, SO(4) {comm[4]:.2f}; turns in A1 = dim SO(dim A): "
      f"R {dims['R']} = 0, C {dims['C']} = 1, H {dims['H']} = 6")

# R1b: a quaternion dial breaks the law's grouping by exactly k (k a - a k) b c; a real dial keeps it
_, TH = od.algebra("H")
def qm(x, y): return od.mul(TH, x, y)
gap_err = 0.0; gap_size = 0.0; real_gap = 0.0
for _ in range(200):
    k, a, b, c = rng.normal(size=(4, 4))
    lhs = od.law(TH, k, od.law(TH, k, a, b), c); rhs = od.law(TH, k, a, od.law(TH, k, b, c))
    pred = qm(qm(qm(k, qm(k, a) - qm(a, k)), b), c)
    gap_err = max(gap_err, np.abs((lhs - rhs) - pred).max()); gap_size = max(gap_size, np.abs(lhs - rhs).max())
    kr = np.array([rng.normal(), 0, 0, 0])
    real_gap = max(real_gap, np.abs(od.law(TH, kr, od.law(TH, kr, a, b), c) - od.law(TH, kr, a, od.law(TH, kr, b, c))).max())
check("R1b with quaternion values the law groups only if the dial commutes with everything: (a∘b)∘c - a∘(b∘c) = k(ka - ak)bc",
      gap_err < 1e-12 and gap_size > 1 and real_gap < 1e-12,
      f"identity miss {gap_err:.1e}, largest gap {gap_size:.1f}, gap with a real dial {real_gap:.1e} (200 random quaternions)")

# R1c: the concrete witness the Lean file proves: k = i, a = j, b = c = 1 gives a gap of -2j
i_, j_, one = np.eye(4)[1], np.eye(4)[2], np.eye(4)[0]
g = od.law(TH, i_, od.law(TH, i_, j_, one), one) - od.law(TH, i_, j_, od.law(TH, i_, one, one))
check("R1c witness: k = i, a = j, b = c = 1: (a∘b)∘c - a∘(b∘c) = -2j (Lean: quat_law_not_grouped)",
      np.allclose(g, [0, 0, -2, 0]), f"gap = {g}")

# ---------------------------------------------------------------- R2: one wall, so time can be oriented
# R2a: the split law is two plain laws side by side, in u = x + y and v = x - y
_, TS = od.algebra("split")
err = 0.0
for _ in range(200):
    k = np.array([rng.normal(), 0.0]); a, b = rng.normal(size=(2, 2))
    r = od.law(TS, k, a, b)
    circ = lambda kk, p, q: p + q + kk * p * q
    err = max(err, abs((r[0] + r[1]) - circ(k[0], a[0] + a[1], b[0] + b[1])),
              abs((r[0] - r[1]) - circ(k[0], a[0] - a[1], b[0] - b[1])))
check("R2a the split-complex law is two independent plain laws in u = x + y, v = x - y (Lean: split_law_u, split_law_v)",
      err < 1e-12, f"max miss {err:.1e} over 200 random values; idempotents e = (1 ± u)/2: {[tuple(float(x) for x in e) for e in od.idempotents('split')]}")

# R2b: the law's walls (values whose lift has no inverse) on the dial plane
walls = {n: od.zero_divisor_directions(n) for n in ("C", "split", "dual")}
hdet = min(np.linalg.det(od.left(TH, x / np.linalg.norm(x))) for x in rng.normal(size=(500, 4)))
check("R2b walls through -1/k: C a single point, split-complex two crossing lines, dual one line, quaternions a single point",
      walls == {"C": 0, "split": 2, "dual": 1} and hdet > 0.99,
      f"lines of non-invertible lifts: {walls}; smallest det of a unit quaternion's multiplication = {hdet:.3f}")

# R2c: time can be oriented (past and future apart) only with one time direction
ok = True; detail = []
for p in (1, 2, 3, 4):
    q = 4 - p
    v = rng.normal(size=(20000, 4)); Q = (v[:, :p] ** 2).sum(1) - (v[:, p:] ** 2).sum(1)
    tl = v[Q > 0]
    if p == 1:
        sep = np.min(np.abs(tl[:, 0])) > 0
        ok &= sep and od.timelike_components(p, q) == 2
        detail.append(f"({p},{q}): t never 0 on {len(tl)} timelike samples, so past and future are apart")
    else:
        th = np.linspace(0, math.pi, 181); path = np.zeros((181, 4)); path[:, 0] = np.cos(th); path[:, 1] = np.sin(th)
        Qp = (path[:, :p] ** 2).sum(1) - (path[:, p:] ** 2).sum(1)
        ok &= Qp.min() > 0.99 and od.timelike_components(p, q) == 1
        detail.append(f"({p},{q}): a timelike circle joins future to past")
check("R2c past and future come apart only with exactly one time direction (the arrow needs one; round 21's no time loops, 0.4.4's convexity)",
      ok, "; ".join(detail))

# ---------------------------------------------------------------- R3: a turn about the axis
L_i = od.left(od.algebra("C")[1], np.array([0.0, 1.0]))
back = np.abs(expm(2 * math.pi * L_i) - np.eye(2)).max()
J = [np.array(x) / 2 for x in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])]
su2 = np.abs(J[0] @ J[1] - J[1] @ J[0] - 1j * J[2]).max()
check("R3 a turn about the axis: none over R (2 + 1, boosts only), one over C (comes home after 2π); spin ½ needs SU(2), three turns",
      od.turn_count(od.axis_algebra("R")) == 0 and back < 1e-12 and su2 < 1e-15,
      f"exp(2π·i) - 1 = {back:.0e}; [J_x, J_y] = iJ_z miss {su2:.0e}; the plane's turns SO(2) are one generator, too few for spin networks")

# ---------------------------------------------------------------- S: the sieve
req = {}
for n in od.SYSTEMS:
    B = od.axis_algebra(n)
    req[n] = (od.is_abelian(B), not od.idempotents(n) and not od.nilpotents(n), od.turn_count(B) > 0)
passing = [n for n, r in req.items() if all(r)]
check("S1 the sieve: one law per axis, one wall, a turn; only C passes, and C gives 3 + 1",
      passing == ["C"] and sig["C"] == (1, 3, 0),
      "  ".join(f"{n}: {''.join('✓' if x else '✗' for x in r)} -> {od.SPACETIME[n]}" for n, r in req.items()))

# S2: the other route already in the repo (0.4.4 round 4, local tomography) picks the same number system
herm = lambda n, d: n + d * n * (n - 1) // 2
parts = {F: herm(2, d) ** 2 for F, d in (("R", 1), ("C", 2), ("H", 4))}
joint = {F: herm(4, d) for F, d in (("R", 1), ("C", 2), ("H", 4))}
check("S2 0.4.4's route (two systems read from their parts) picks the same C: parts² vs joint parameters",
      [F for F in parts if parts[F] == joint[F]] == ["C"], f"parts² {parts}, joint {joint}")

n_pass = sum(ok for _, ok in results)
print(f"\n{n_pass}/{len(results)} checks pass")
if n_pass != len(results):
    raise SystemExit(1)
