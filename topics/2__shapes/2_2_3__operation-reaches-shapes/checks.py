"""DRAFT checks: can the law a + b + k*ab reach the shapes the five knobs missed (Q^5, K3), and does it force the knobs?
Writes checks_output.txt and results.json. Exact integer / fraction arithmetic throughout."""
import os, json, itertools
from fractions import Fraction as F
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT, PASS, RES = [], [], {}
def log(s=""): print(s); OUT.append(s)
def check(name, ok, detail): PASS.append(bool(ok)); log(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")

def law(a, b, k): return a + b + k * a * b
def law_power(a, k, m):                      # a o a o ... o a, m times, by repeated composition
    x = 0
    for _ in range(m): x = law(x, a, k)
    return x

# ---- series helpers: coefficients of polynomials / power series in h ----
def series_mul(p, q, N):
    r = [0] * (N + 1)
    for i, a in enumerate(p[:N + 1]):
        for j, b in enumerate(q[:N + 1 - i]): r[i + j] += a * b
    return r
def binom_series(e, N): from math import comb; return [comb(e, i) for i in range(N + 1)]
def inv_linear(d, N): return [(-d) ** i for i in range(N + 1)]          # 1 / (1 + d h)
def chern_hyper(n, degs):
    """total Chern class of a complete intersection of the given degrees, dimension n, in CP^(n+len(degs)), up to h^n"""
    c = binom_series(n + len(degs) + 1, n)
    for d in degs: c = series_mul(c, inv_linear(d, n), n)
    return c
def chi_hyper_chern(n, degs):
    deg = 1
    for d in degs: deg *= d
    return deg * chern_hyper(n, degs)[n]
def chi_hyper_law(n, d):
    m = n + 2
    return law_power(-1, d, m) - law_power(-1, 0, m)

# L1 ---------------------------------------------------------------
ok = all(law_power(F(a), F(k), m) == ((1 + F(k) * F(a)) ** m - 1) / F(k)
         for a in (-2, -1, F(-1, 2), 0, F(1, 3), 1, 3) for k in (1, 2, 3, 4, 5, F(1, 2), -1) for m in range(0, 9))
check("L1 composing a with itself m times under the law gives ((1 + k a)^m - 1) / k (the law turns into multiplication via x -> 1 + kx)",
      ok, "checked exactly for 7 values of a, 7 of k, m = 0 .. 8")

# L2 ---------------------------------------------------------------
grid = {(n, d): (chi_hyper_law(n, d), chi_hyper_chern(n, [d])) for n in range(1, 9) for d in range(1, 9)}
ok = all(a == b for a, b in grid.values())
textbook = {"conic (n=1, d=2)": ((1, 2), 2), "cubic curve = doughnut (n=1, d=3)": ((1, 3), 0), "quartic curve, 3 holes (n=1, d=4)": ((1, 4), -4),
            "CP^2 (n=2, d=1)": ((2, 1), 3), "quadric surface = S^2 x S^2 (n=2, d=2)": ((2, 2), 4), "cubic surface (n=2, d=3)": ((2, 3), 9),
            "K3 = quartic surface (n=2, d=4)": ((2, 4), 24), "CP^5 (n=5, d=1)": ((5, 1), 6), "quadric Q^5 (n=5, d=2)": ((5, 2), 6),
            "cubic threefold (n=3, d=3)": ((3, 3), -6), "quintic threefold (n=3, d=5)": ((3, 5), -200)}
ok2 = all(grid[nd][0] == v for nd, v in textbook.values())
check("L2 the law's k as a degree: a shape cut out by one equation of degree d in projective space has Euler number "
      "[-1 composed n+2 times at k = d] - [-1 composed n+2 times at k = 0]", ok and ok2,
      f"matches the Chern-class count for all n, d = 1 .. 8 (64 shapes); textbook values: " + ", ".join(f"{k} {v}" for k, (_, v) in textbook.items()))
RES["chi_grid"] = {f"{n},{d}": v[0] for (n, d), v in grid.items()}

# L3 ---------------------------------------------------------------
genus = {d: (2 - chi_hyper_law(1, d)) // 2 for d in range(1, 9)}
check("L3 curves (n = 1): degree d gives a surface with (d - 1)(d - 2)/2 holes", all(genus[d] == (d - 1) * (d - 2) // 2 for d in genus),
      ", ".join(f"d={d}: {g}" for d, g in genus.items()) + "  (only these hole counts; the rest need the quotient knob, L7)")

# L4 ---------------------------------------------------------------
def twist_list(n, d):
    """multipliers m_j with h * g_j = m_j * g_(j+1), j = 0 .. n-1, for n odd (every even cohomology group is Z).
    Below the middle g_j = h^j (Lefschetz); above it h^j = d g_j (Poincare duality, since h^n = d points)."""
    c = [1 if 2 * j < n else d for j in range(n + 1)]
    return [c[j + 1] // c[j] for j in range(n)]
known_rings = {(3, 2): [1, 2, 1], (5, 2): [1, 1, 2, 1, 1], (5, 1): [1, 1, 1, 1, 1], (7, 2): [1, 1, 1, 2, 1, 1, 1]}
ok = all(twist_list(n, d) == v for (n, d), v in known_rings.items())
ok_prod = all(np.prod(twist_list(n, d)) == d for n in (1, 3, 5, 7, 9) for d in range(1, 7))
# odd-dimensional quadrics have only even cells: chi = n + 1
ok_cells = all(chi_hyper_law(n, 2) == n + 1 for n in (1, 3, 5, 7, 9))
b3_cubic = 4 - chi_hyper_law(3, 3)
check("L4 Q^5's twist list comes from one number: (1, 1, d, 1, 1) with d = 2, the law's k; CP^5 is d = 1",
      ok and ok_prod and ok_cells and b3_cubic == 10,
      "Q^3 (1,2,1), Q^5 (1,1,2,1,1), Q^7 (1,1,1,2,1,1,1) match the known rings (h^((n+1)/2) = 2e); the list multiplies to d for every odd n and d <= 6; "
      f"odd quadrics have chi = n + 1 (only even cells); cubic threefold b3 = {b3_cubic} (known 10) shows d >= 3 adds middle cells")
RES["twist_lists"] = {f"{n},{d}": twist_list(n, d) for (n, d) in known_rings}

# L5 ---------------------------------------------------------------
E8 = np.array([[2, -1, 0, 0, 0, 0, 0, 0], [-1, 2, -1, 0, 0, 0, 0, 0], [0, -1, 2, -1, 0, 0, 0, -1], [0, 0, -1, 2, -1, 0, 0, 0],
               [0, 0, 0, -1, 2, -1, 0, 0], [0, 0, 0, 0, -1, 2, -1, 0], [0, 0, 0, 0, 0, -1, 2, 0], [0, 0, -1, 0, 0, 0, 0, 2]])
H = np.array([[0, 1], [1, 0]])
def block(*Ms):
    n = sum(M.shape[0] for M in Ms); out = np.zeros((n, n), dtype=int); i = 0
    for M in Ms: s = M.shape[0]; out[i:i + s, i:i + s] = M; i += s
    return out
def surface_invariants(d):
    c = chern_hyper(2, [d]); c1, c2 = c[1], c[2]
    chi = d * c2; sig = F(d * (c1 * c1 - 2 * c2), 3)          # Hirzebruch: signature = p1 / 3, p1 = c1^2 - 2 c2
    return chi, int(sig), (d % 2 == 0)                          # even form iff w2 = c1 mod 2 = (4 - d) mod 2 = 0
def form_from(rank, sig, even):
    if rank == 1: return np.array([[1 if sig > 0 else -1]])
    if not even:
        bp, bm = (rank + sig) // 2, (rank - sig) // 2
        return np.diag([1] * bp + [-1] * bm)
    a = sig // 8; hs = (rank - abs(sig)) // 2
    return block(*([E8 if a > 0 else -E8] * abs(a) + [H] * hs))
def inv(M):
    ev = np.linalg.eigvalsh(M.astype(float))
    return dict(rank=M.shape[0], sig=int((ev > 0).sum() - (ev < 0).sum()), det=int(round(np.linalg.det(M.astype(float)))),
                even=bool(all(M[i, i] % 2 == 0 for i in range(M.shape[0]))))
rows, forms, ok = [], {}, True
for d in range(1, 7):
    chi, sig, even = surface_invariants(d)
    assert chi == chi_hyper_law(2, d)
    M = form_from(chi - 2, sig, even); I = inv(M); forms[d] = M
    ok &= (I["rank"] == chi - 2 and I["sig"] == sig and abs(I["det"]) == 1 and I["even"] == even and sig == (4 - d * d) * d // 3)
    rows.append(f"d={d}: rank {chi - 2}, signature {sig}, {'even' if even else 'odd'}")
K3_old = np.load(os.path.join(HERE, "..", "2_2_1__shape-knobs", "k3_form.npy"), allow_pickle=True).astype(int)
same = inv(forms[4]) == inv(K3_old)
known = inv(forms[1]) == inv(np.array([[1]])) and inv(forms[2]) == inv(H) and inv(forms[3]) == inv(np.diag([1] + [-1] * 6))
check("L5 K3's 22 x 22 grid from (n = 2, d = 4): rank = chi - 2, signature = (4 - d^2) d / 3, even because d is even; "
      "the classification of indefinite unimodular grids (Serre) then leaves exactly one grid", ok and same and known,
      "; ".join(rows) + f". d = 4 gives -E8 + -E8 + 3H, the same invariants as the hand-built K3 grid: {same}. "
      "d = 1, 2, 3 give CP^2's [1], S^2 x S^2's H, and the cubic surface's [1] + 6[-1], as known")
np.save(os.path.join(HERE, "forms_d1_to_d4.npy"), np.array([forms[d] for d in (1, 2, 3, 4)], dtype=object), allow_pickle=True)

# L6 ---------------------------------------------------------------
fixed = 2 ** 4                                   # half-periods of the 4-torus fixed by x -> -x
chi_T4 = 0
chi_quot = F(chi_T4 - fixed, 2) + fixed          # orbit count: non-fixed cells pair up
chi_orb = F(chi_T4, 2)                           # orbifold count
chi_orb_from_cones = chi_quot - fixed * (1 - F(1, 2))
chi_kummer = chi_quot + fixed * (2 - 1)          # swap each cone point (1) for a sphere (2)
b2 = 6 + fixed                                   # x -> -x keeps all 6 two-dimensional classes of the 4-torus
check("L6 the Kummer route reaches K3's count with knobs we already have: 4-torus (rungs 1,1,1,1), fold by x -> -x (16 cone points), "
      "then swap each cone point for a sphere", chi_quot == 8 and chi_orb == chi_orb_from_cones == 0 and chi_kummer == 24 and b2 == 22,
      f"folded count {chi_quot}, orbifold count {chi_orb} (= {chi_quot} - 16 x 1/2), after swapping in spheres {chi_kummer}, b2 = {b2}. "
      "The count comes out, but the grid needs an extra gluing of the 16 spheres to the torus classes, so this route alone doesn't give the grid; L5's does")

# L7 ---------------------------------------------------------------
gen = {g: 2 * (2 - (2 * g + 2) * (1 - F(1, 2))) for g in range(0, 7)}
quot = {"Klein bottle = doughnut / flip": (F(0, 2), 0), "projective plane = sphere / antipodes": (F(2, 2), 1),
        "real projective 3-space = S^3 / +-1": (F(0, 2), 0)}
tw = json.load(open(os.path.join(HERE, "..", "2_2_1__shape-knobs", "results.json")))["twist"]
lens_ok = all(tw[str(e)][1] == ("0" if e == 1 else f"Z/{e}") for e in (1, 2, 3, 5))  # S^3 / Z_e has loops Z/e (pi1 of a free quotient of S^3 is the group)
# Poincare space = S^3 / binary icosahedral group = SL(2, 5). Its loops are the group made abelian: trivial iff the group is perfect.
p = 5
G = [np.array([[a, b], [c, d]]) for a, b, c, d in itertools.product(range(p), repeat=4) if (a * d - b * c) % p == 1]
key = lambda M: tuple((M % p).flatten())
def minv(M): a, b, c, d = M.flatten(); return np.array([[d, -b], [-c, a]]) % p
comms = {key(A @ B @ minv(A) @ minv(B)) for A in G for B in G}
closure, frontier = set(comms), set(comms)
while frontier:
    new = {key(np.array(x).reshape(2, 2) @ np.array(y).reshape(2, 2)) for x in frontier for y in comms} - closure
    closure |= new; frontier = new
check("L7 holes, one-sided twists, lens spaces and Poincare's space are all quotients, so knobs 2, 3 and 4 (for 3D) fold into one quotient knob",
      all(gen[g] == 2 - 2 * g for g in gen) and all(a == b for a, b in quot.values()) and lens_ok and len(G) == 120 and len(closure) == 120,
      "g holes = sphere doubled over 2g + 2 cone points of angle 1/2 (g = 0 .. 6); Klein bottle, projective plane, RP^3 are free quotients by 2; "
      f"S^3 / Z_e gives loops Z/e, matching the gluing twist; Poincare: SL(2,5) has {len(G)} elements and its commutators fill all {len(closure)}, so no loops survive")

# L8 ---------------------------------------------------------------
ok = all(law(F(c) - 1, F(1, g) - 1, 1) == F(c, g) - 1 for c in range(-4, 7) for g in range(1, 13))
ok_foot = all(law(F(1), F(1, n) - 1, 1) + 1 == F(2, n) for n in range(1, 13))
check("L8 a quotient by a group of size |G| is the law with a fractional factor: chi(X / G) - 1 = law(chi(X) - 1, 1/|G| - 1) at k = 1",
      ok and ok_foot, "exact for chi = -4 .. 6 and |G| = 1 .. 12; the football S^2 / Z_n gives 2/n. "
      "The factor 1/|G| - 1 is a 'fractional point'; an infinite group sends it to -1, the law's absorber")

# L9 ---------------------------------------------------------------
both = (chi_hyper_chern(2, [2, 3]), chi_hyper_chern(2, [2, 2, 2]), chi_hyper_chern(2, [4]))
check("L9 limit: K3 is also cut out by two equations (degrees 2, 3) or three (2, 2, 2); then the degree knob is a short list of k's, not one",
      both == (24, 24, 24), f"Euler numbers {both}; one k suffices for the single-equation shapes above, several k's at once aren't built here")

# L10 --------------------------------------------------------------
def brieskorn_sig(a):
    sp = sm = 0
    for j in itertools.product(*[range(1, x) for x in a]):
        t = sum(F(ji, ai) for ji, ai in zip(j, a)) % 2
        if 0 < t < 1: sp += 1
        elif 1 < t < 2: sm += 1
    return sp - sm
def alexander_at_1(a):                        # the link is a homology sphere iff this is +-1 (Milnor / Brieskorn)
    roots = [[np.exp(2j * np.pi * r / x) for r in range(1, x)] for x in a]
    val = 1
    for w in itertools.product(*roots): val *= (1 - np.prod(w))
    return val
cls, sph = [], []
for k in range(1, 29):
    a = (6 * k - 1, 3, 2, 2, 2); s8 = brieskorn_sig(a); cls.append((s8 // 8) % 28 if s8 % 8 == 0 else None)
    v = alexander_at_1(a); sph.append(abs(abs(v) - 1) < 1e-6 and abs(v.imag) < 1e-6)
check("L10 the exotic 7-spheres are reachable after all, by a list of degrees: z1^(6k-1) + z2^3 + z3^2 + z4^2 + z5^2 = 0 cut by a small 9-sphere "
      "(Brieskorn 1966) gives smooth class k mod 28", all(sph) and sorted(cls) == list(range(28)),
      "all 28 are homotopy spheres (Alexander value +-1) and signature / 8 = k hits every class 0 .. 27 once; k = 28 is the ordinary 7-sphere. "
      "The Euler number can't see the class; the signature can")
RES["brieskorn_classes"] = cls

log(); log(f"{sum(PASS)} / {len(PASS)} pass")
RES["pass"] = f"{sum(PASS)}/{len(PASS)}"
open(os.path.join(HERE, "checks_output.txt"), "w").write("\n".join(OUT) + "\n")
json.dump(RES, open(os.path.join(HERE, "results.json"), "w"), indent=1)
