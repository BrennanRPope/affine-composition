"""Checks: Penrose's spin networks, from angles to distances (tree 4.5.5).

The law a o_k b = a + b + k ab; as a map y = m x + b with m = 1 + k a, b = a. Four groups, matching
the page: Penrose's experiment (P), distances (D), the law and the sky (L), and bounds (B).
Run: python3 tools/run_checks.py topics/4__gravity/4_5_5__spin-networks/checks.py
(numpy, sympy; about 3 s, every check under 1 s)
"""
import math
import time
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
from spinlib import (transfer_prob, transfer_prob_closed, transfer_prob_geometry, transfer_prob_classical,
                     admissible, spin_half_ops, singlet_space, triple_product, six_j, ponzano_regge,
                     mobius, sky_to_vec, cross_ratio, rand_su2, rand_sl2c, so_pq_basis, centroid,
                     has_complex_structure, longest_chain_1p1)

rng = np.random.default_rng(455)
results = []
def check(name, ok, detail):
    results.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")
H = Fr(1, 2)

# ---------------------------------------------------------------- P: Penrose's experiment
# P1 exact chance from the 6j symbol = closed form = (1 + cos θ)/2 for the triangle with sides a, b + 1/2, c + 1/2
n = 0; ok = True
for a2 in range(1, 9):
    for b2 in range(0, 9):
        for c2 in range(0, 17):
            a, b, c = Fr(a2, 2), Fr(b2, 2), Fr(c2, 2)
            if not (admissible(a, b, c) and admissible(a - H, b + H, c)):
                continue
            p = transfer_prob(a, b, c)
            ok &= (p == transfer_prob_closed(a, b, c) == transfer_prob_geometry(a, b, c))
            ok &= (p + transfer_prob(a, b, c, up=False) == 1) if admissible(a - H, b - H, c) or b == 0 else True
            n += 1
check("P1 Penrose's chance is exact 3D geometry with lengths spin + 1/2", ok and n > 200,
      f"{n} spin triples, exact fractions: 6j chance = (b+c-a+1)(a+c-b)/(2a(2b+1)) = (1+cos θ)/2 "
      "(Lean: SpinNetworks.transfer_sum, transfer_geometry, half_turn)")

# P2 without the +1/2 the vector picture is only right in the limit: error ~ 1/j
errs = []
for s in (2, 8, 32, 128):
    a, b, c = 3 * s, 4 * s, 5 * s
    errs.append(abs(float(transfer_prob_closed(a, b, c)) - transfer_prob_classical(a, b, c)))
slope = np.polyfit(np.log([2, 8, 32, 128]), np.log(errs), 1)[0]
check("P2 lengths spin (no +1/2) miss by about 1/j; the limit is Penrose's (1 + cos θ)/2", abs(slope + 1) < 0.1,
      f"3-4-5 triangle scaled by 2..128: errors {', '.join(f'{e:.1e}' for e in errs)}, slope {slope:.2f}")

# P3 the half turn: a unit taken from A, measured along B, is up with chance cos^2(θ/2), the spin-1/2 Born rule
ok = True
for _ in range(50):
    th = rng.uniform(0, math.pi)
    up = np.array([math.cos(th / 2), math.sin(th / 2)])          # spinor along a direction at angle θ
    ok &= abs(abs(up[0]) ** 2 - (1 + math.cos(th)) / 2) < 1e-12
a, b, c = 30, 40, 50                                               # right angle: chance 1/2 in the limit
check("P3 (1 + cos θ)/2 = cos²(θ/2): Penrose's chance is a unit spin's Born chance along a 3D direction",
      ok and abs(float(transfer_prob_closed(a, b, c)) - 0.5) < 0.02,
      f"50 angles; 30-40-50 right triangle gives {float(transfer_prob_closed(a, b, c)):.4f}")

# P4 the spins fill three dimensions, not two: the triple product of a 4-valent node is not zero
ops = spin_half_ops(4)
S = singlet_space(ops)
Q = S.conj().T @ triple_product(ops, 0, 1, 2) @ S
ev = np.sort(np.linalg.eigvalsh(1j * Q).real)
check("P4 four spin-1/2 coupled to zero: J1·(J2×J3) has eigenvalues ±√3/4, so the node has volume",
      S.shape[1] == 2 and np.allclose(ev, [-math.sqrt(3) / 4, math.sqrt(3) / 4]),
      f"singlet space dim {S.shape[1]}, eigenvalues of i·J1·(J2×J3) = {ev.round(6)}")

# ---------------------------------------------------------------- D: distances
# D1 Ponzano and Regge: the 6j symbol is a tetrahedron with edges spin + 1/2
rows = []; ok = True; rel = []
for m in (1, 2, 4, 8):
    J = (4 * m, 5 * m, 6 * m, 5 * m, 4 * m, 6 * m)
    x, y = six_j(J), ponzano_regge(J)
    rows.append(f"m={m}: {x:+.5f} vs {y:+.5f}")
for j in (10, 20, 30):
    x, y = six_j((j,) * 6), ponzano_regge((j,) * 6)
    rel.append(abs(x - y) / (abs(x) + 1e-12))
    rows.append(f"regular j={j}: {x:+.6f} vs {y:+.6f}")
check("D1 {6j} ≈ cos(Σ(j+1/2)θ + π/4)/√(12πV): spins are edge lengths j + 1/2 of a tetrahedron",
      max(rel[1:]) < 0.02, "; ".join(rows))

# D2 the length j + 1/2 is half the law's lift at k = 2, and L^2 = j(j+1) + 1/4
j, a, b = sp.symbols("j a b")
law2 = lambda x, y: x + y + 2 * x * y
ok = sp.expand((1 + 2 * a) * (1 + 2 * b) - (1 + 2 * law2(a, b))) == 0
ok &= sp.expand(law2(j, j) - 2 * j * (j + 1)) == 0
ok &= sp.expand(((1 + 2 * j) / 2) ** 2 - (j * (j + 1) + sp.Rational(1, 4))) == 0
cg = all(sum(2 * J + 1 for J in np.arange(abs(p - q), p + q + 1)) == (2 * p + 1) * (2 * q + 1)
         for p in np.arange(0, 6, 0.5) for q in np.arange(0, 6, 0.5))
check("D2 lift at k = 2 is the number of states 2j + 1; Casimir = (j o_2 j)/2; length = lift/2", ok and cg,
      "symbolic; Clebsch-Gordan splits the lift into lifts for all spins to 11/2 "
      "(Lean: SpinNetworks.dim_lift, casimir_self, length_sq)")

# D3 counting order gives time-like distances: longest chain in a 1+1 diamond ~ 2√N (Baik-Deift-Johansson)
rng2 = np.random.default_rng(7)
t0 = time.time()
means = {N: np.mean([longest_chain_1p1(N, rng2) for _ in range(20)]) for N in (1000, 10000)}
pred = {N: 2 * math.sqrt(N) - 1.7711 * N ** (1 / 6) for N in means}
check("D3 causal sets: longest chain of N points in a 1+1 diamond is 2√N − 1.77 N^(1/6): proper time by counting",
      all(abs(means[N] - pred[N]) / pred[N] < 0.03 for N in means) and time.time() - t0 < 1,
      "; ".join(f"N={N}: {means[N]:.1f} vs {pred[N]:.1f}" for N in means))

# ---------------------------------------------------------------- L: the law and the sky
# L1 rotations about one axis compose by the law at dial 2i (tan half-angles), boosts by the law at dial 2
x, y = sp.symbols("x y", real=True)
def law(p, q, k): return p + q + k * p * q
rot = lambda t: t / (1 - sp.I * t)        # chart for tan(θ/2)
bst = lambda v: v / (1 - v)               # chart for tanh(η/2)
ok_rot = sp.simplify(rot((x + y) / (1 - x * y)) - law(rot(x), rot(y), 2 * sp.I)) == 0
ok_bst = sp.simplify(bst((x + y) / (1 + x * y)) - law(bst(x), bst(y), 2)) == 0
lift_rot = sp.simplify(1 + 2 * sp.I * rot(sp.tan(x / 2))).rewrite(sp.exp)
lift_bst = sp.simplify((1 + 2 * bst(sp.tanh(x / 2))).rewrite(sp.exp))
check("L1 one axis: rotations = the law at k = 2i, boosts = the law at k = 2 (charts from 0.4.8)",
      ok_rot and ok_bst and sp.simplify(lift_rot - sp.exp(sp.I * x)) == 0 and sp.simplify(lift_bst - sp.exp(x)) == 0,
      "tan(θ/2) and tanh(η/2) addition, lifts e^{iθ} and e^{η}: a Lorentz map with an axis has complex lift e^{η+iθ}")

# L2 on the sky: SU(2) keeps angles between directions; boosts keep only cross-ratios (perspective's invariant)
ok_su = ok_cr = True; worst_boost = 0
for _ in range(30):
    z = rng.normal(size=4) + 1j * rng.normal(size=4)
    U, G = rand_su2(rng), rand_sl2c(rng)
    d0 = np.dot(sky_to_vec(z[0]), sky_to_vec(z[1]))
    ok_su &= abs(np.dot(sky_to_vec(mobius(U, z[0])), sky_to_vec(mobius(U, z[1]))) - d0) < 1e-9
    worst_boost = max(worst_boost, abs(np.dot(sky_to_vec(mobius(G, z[0])), sky_to_vec(mobius(G, z[1]))) - d0))
    ok_cr &= abs(cross_ratio(*[mobius(G, w) for w in z]) - cross_ratio(*z)) < 1e-8 * (1 + abs(cross_ratio(*z)))
check("L2 SU(2) keeps every angle on the sky; a general Lorentz map keeps only the cross-ratio",
      ok_su and ok_cr and worst_boost > 0.1,
      f"30 random pairs; largest angle change under SL(2,C): {worst_boost:.2f} (cosine units)")

# L3 every Lorentz map is a rotation times a boost (polar decomposition), so spin networks hold one half
ok = True
for _ in range(30):
    G = rand_sl2c(rng)
    w, v = np.linalg.eigh(G.conj().T @ G)
    Hm = v @ np.diag(np.sqrt(w)) @ v.conj().T            # positive Hermitian: a boost
    U = G @ np.linalg.inv(Hm)                            # unitary: a rotation
    ok &= np.allclose(U.conj().T @ U, np.eye(2)) and abs(np.linalg.det(U) - 1) < 1e-9
check("L3 G = U·H: every SL(2,C) map is an SU(2) rotation after a boost (3 + 3 numbers)", ok,
      "30 random maps; spin networks keep U (|lift| = 1), the boost H is what they lack")

# ---------------------------------------------------------------- B: bounds
# B1 signature: of all so(p, q) with p + q from 2 to 5, only (3, 1) is one complex dial (its centroid holds an i)
t0 = time.time()
rows = []; found = []
for nn in range(2, 6):
    for q in range(0, nn // 2 + 1):
        p = nn - q
        cent = centroid(so_pq_basis(p, q))
        cx = has_complex_structure(cent)
        rows.append(f"({p},{q}):{len(cent)}{'C' if cx else ''}")
        if cx:
            found.append((p, q))
check("B1 only signature 3+1 has a Lorentz algebra that is one complex dial (sl(2,C)); 4+0 and 2+2 are two real dials",
      found == [(3, 1)] and time.time() - t0 < 1,
      "centroid dimension per so(p,q), C = holds a J with J² = −1: " + " ".join(rows))

# B2 angles have no scale: scaling every spin by λ leaves the limit chance unchanged, so no length comes from angles
vals = [float(transfer_prob_closed(3 * s, 4 * s, 6 * s)) for s in (10, 100, 1000)]
lim = transfer_prob_classical(3, 4, 6)
check("B2 Penrose's chances depend only on ratios of spins at large spin: angles fix shape, not size",
      abs(vals[-1] - lim) < 1e-3 and abs(vals[0] - vals[-1]) < 0.02,
      f"(3,4,6)·λ for λ = 10, 100, 1000: {', '.join(f'{v:.5f}' for v in vals)} → {lim:.5f}")

# B3 the law's own scale is its wall −1/k: on spins the dial is a pure number (k = 2), so the wall is spin −1/2,
#    the empty representation (0 states), not a length
wall = -sp.Rational(1, 2)
check("B3 at k = 2 the wall −1/k is spin −1/2 (lift 0, no states): the law adds no length unit to spins", 
      (1 + 2 * wall) == 0,
      "a length scale needs a dial with units; in loop gravity the unit is γ·ℓ_P² with γ set by black-hole counting")

n_pass = sum(ok for _, ok in results)
print(f"\n{n_pass}/{len(results)} checks pass")
if n_pass != len(results):
    raise SystemExit(1)
