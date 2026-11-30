"""0.4.5.1 The law on SU(3), the strong-force symmetry: small checks.

Each check is a few 3x3 or 4x4 matrix products (numpy), well under a second in all. Writes results.json for
figures.py. Run: python3 -I checks.py
"""
import json
import numpy as np

rng = np.random.default_rng(451)
results, summary = [], {}
I3 = np.eye(3)


def check(name, ok, detail=""):
    results.append((name, bool(ok)))
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  ({detail})" if detail else ""))


# ---- the Gell-Mann matrices (Gell-Mann 1962) ---------------------------------------------------------------
L = np.zeros((8, 3, 3), complex)
L[0][0, 1] = L[0][1, 0] = 1
L[1][0, 1], L[1][1, 0] = -1j, 1j
L[2][0, 0], L[2][1, 1] = 1, -1
L[3][0, 2] = L[3][2, 0] = 1
L[4][0, 2], L[4][2, 0] = -1j, 1j
L[5][1, 2] = L[5][2, 1] = 1
L[6][1, 2], L[6][2, 1] = -1j, 1j
L[7] = np.diag([1, 1, -2]) / np.sqrt(3)

f = np.einsum("aij,bjk,cki->abc", L, L, L)  # tr(la lb lc)
F = ((f - np.transpose(f, (1, 0, 2))) / 4j).real  # f_abc = tr([la,lb] lc) / 4i
D = ((f + np.transpose(f, (1, 0, 2))) / 4).real  # d_abc = tr({la,lb} lc) / 4
s3 = np.sqrt(3)

# 1. the basis and its tables
gram = np.einsum("aij,bji->ab", L, L).real
table_f = {(0, 1, 2): 1, (0, 3, 6): .5, (0, 4, 5): -.5, (1, 3, 5): .5, (1, 4, 6): .5, (2, 3, 4): .5,
           (2, 5, 6): -.5, (3, 4, 7): s3 / 2, (5, 6, 7): s3 / 2}
table_d = {(0, 0, 7): 1 / s3, (1, 1, 7): 1 / s3, (2, 2, 7): 1 / s3, (7, 7, 7): -1 / s3, (0, 3, 5): .5,
           (0, 4, 6): .5, (1, 3, 6): -.5, (1, 4, 5): .5, (2, 3, 3): .5, (2, 4, 4): .5, (2, 5, 5): -.5,
           (2, 6, 6): -.5, (3, 3, 7): -1 / (2 * s3), (4, 4, 7): -1 / (2 * s3), (5, 5, 7): -1 / (2 * s3),
           (6, 6, 7): -1 / (2 * s3)}
ok_tab = all(abs(F[a, b, c] - v) < 1e-12 for (a, b, c), v in table_f.items()) and \
         all(abs(D[a, b, c] - v) < 1e-12 for (a, b, c), v in table_d.items())
check("Gell-Mann basis: tr(la lb) = 2 delta, f and d match the textbook tables",
      np.allclose(gram, 2 * np.eye(8)) and ok_tab)

# 2. the law's product term k*ab on two Gell-Mann matrices splits into f (antisymmetric) and d (symmetric)
prod_ok = all(np.allclose(L[a] @ L[b], (2 / 3) * (a == b) * I3 + np.einsum("c,cij->ij", D[a, b] + 1j * F[a, b], L))
              for a in range(8) for b in range(8))
check("law product: la lb = (2/3) delta I + (d_abc + i f_abc) lc for all 64 pairs", prod_ok)
summary["F_pair"] = np.sqrt((F ** 2).sum(2)).tolist()
summary["D_pair"] = np.sqrt((D ** 2).sum(2)).tolist()


def from_x(x):  # Hermitian traceless H = sum x_a la; the su(3) element is A = iH
    return np.einsum("a,aij->ij", x, L)


def cayley(A, k):
    return (I3 + k * A) @ np.linalg.inv(I3 - k * A)


k = 0.7
xs = rng.normal(size=(300, 8)) * 0.8
Hs = np.array([from_x(x) for x in xs])

# 3. slopes commute up to k^2 [A, B], and that commutator is the f table
A, B = 1j * L[0] / 2, 1j * L[1] / 2
comm = (I3 + k * A) @ (I3 + k * B) - (I3 + k * B) @ (I3 + k * A)
check("slopes: (I+kA)(I+kB) - (I+kB)(I+kA) = k^2 [A,B] = -k^2 f_12c T_c (T_c = i lc/2)",
      np.allclose(comm, k ** 2 * (A @ B - B @ A)) and np.allclose(A @ B - B @ A, -np.einsum("c,cij->ij", F[0, 1], 1j * L / 2)))

# 4. the bare slope leaves U(3): miss is exactly -k^2 A^2
A = 1j * Hs[0]
m = I3 + k * A
check("bare slope I + kA is not unitary; m^dagger m = I - k^2 A^2 exactly",
      np.allclose(m.conj().T @ m, I3 - k ** 2 * A @ A) and not np.allclose(m.conj().T @ m, I3))

# 5. Cayley lands in U(3) but not SU(3)
C = cayley(1j * Hs[0], k)
check("Cayley (I+kA)(I-kA)^-1 is unitary (in U(3)) with det != 1 (outside SU(3))",
      np.allclose(C.conj().T @ C, I3) and abs(np.linalg.det(C) - 1) > 1e-3, f"det {np.linalg.det(C):.4f}")

# 6. the exact phase: det = z / conj(z), z = 1 + k^2 tr(H^2)/2 - i k^3 det H
ph_num, ph_formula, c2s, c3s = [], [], [], []
for H in Hs:
    d = np.linalg.det(cayley(1j * H, k))
    z = 1 + k ** 2 * np.trace(H @ H).real / 2 - 1j * k ** 3 * np.linalg.det(H).real
    ph_num.append(np.angle(d)); ph_formula.append(2 * np.angle(z))
    c2s.append(np.trace(H @ H).real); c3s.append(np.linalg.det(H).real)
check("phase of det Cayley = -2 atan(k^3 det H / (1 + k^2 tr H^2 / 2)) on 300 random H",
      np.allclose(ph_num, ph_formula, atol=1e-10))
summary["phase_num"], summary["phase_formula"] = ph_num, ph_formula

# 7. det H and tr H^2 are the cubic and quadratic Casimirs: tr H^2 = 2|x|^2, det H = (2/3) d_abc x_a x_b x_c
ok7 = all(abs(np.trace(from_x(x) @ from_x(x)).real - 2 * x @ x) < 1e-10 and
          abs(np.linalg.det(from_x(x)).real - (2 / 3) * np.einsum("abc,a,b,c", D, x, x, x)) < 1e-10 for x in xs[:50])
check("tr H^2 = 2 x.x and det H = (2/3) d_abc x_a x_b x_c: the miss is the d-symbol (cubic Casimir)", ok7)

# 8. where Cayley still lands in SU(3): exactly the cone det H = 0
det_l3 = np.linalg.det(cayley(1j * L[2], k)); det_l8 = np.linalg.det(cayley(1j * L[7], k))
su2_ok = all(abs(np.linalg.det(cayley(1j * np.einsum("a,aij->ij", rng.normal(size=3), L[:3]), k)) - 1) < 1e-12
             for _ in range(50))
check("det Cayley = 1 on lambda3 (eigs 1,-1,0) and all of su(2); != 1 on lambda8 (hypercharge)",
      abs(det_l3 - 1) < 1e-12 and su2_ok and abs(det_l8 - 1) > 1e-3, f"lambda8 det {det_l8:.4f}")

# 9. onset is k^3: phase ~ -2 k^3 det H for small k
H = Hs[1]; ks = np.array([1e-2, 2e-2, 4e-2])
phs = np.array([np.angle(np.linalg.det(cayley(1j * H, kk))) for kk in ks])
slope = np.polyfit(np.log(ks), np.log(np.abs(phs)), 1)[0]
check("small k: phase -> -2 k^3 det H (slope 3 on log-log)",
      abs(slope - 3) < 0.01 and abs(phs[0] / (-2 * ks[0] ** 3 * np.linalg.det(H).real) - 1) < 1e-3, f"slope {slope:.3f}")

# 10. su(n) pattern: Cayley lands in SU(n) iff Im prod(1 + i k theta_j) = 0; for n = 2 always
ok10 = True
for n in (2, 3, 4, 5):
    th = rng.normal(size=n); th -= th.mean()
    d = np.prod((1 + 1j * k * th) / (1 - 1j * k * th))
    ok10 &= abs(np.angle(d) - 2 * np.angle(np.prod(1 + 1j * k * th))) < 1e-10
    if n == 2:
        ok10 &= abs(d - 1) < 1e-12
check("su(n): det Cayley = exp(2i arg prod(1 + i k theta_j)); n = 2 always 1, n >= 3 needs the odd e's to cancel", ok10)

# 11. the wall. Real k on A = iH: never (eigenvalues 1 + i k theta). Element as I + kappa H (k imaginary):
#     det(I + kappa H) = 1 - kappa^2 tr H^2 / 2 + kappa^3 det H, a cubic surface; in the Cartan plane, three lines
ok11 = all(min(abs(np.linalg.eigvals(I3 + k * 1j * H))) > 1e-6 for H in Hs[:50])
H = Hs[2]; kap = 0.9
ok11 &= abs(np.linalg.det(I3 + kap * H) - (1 - kap ** 2 * np.trace(H @ H).real / 2 + kap ** 3 * np.linalg.det(H))) < 1e-10
check("wall: none for real k on su(3); for I + kappa H it is the cubic det = 1 - kappa^2 C2/2 + kappa^3 C3", ok11)

# 12. the wall's corners in the Cartan plane are the three hypercharge directions
corners = [np.array(c) for c in ([-1, -1, 2], [-1, 2, -1], [2, -1, -1])]
y8 = [np.diag(c) for c in corners]
on_wall = all(abs(np.linalg.det(I3 + Y)) < 1e-12 and np.sum(np.isclose(np.diag(I3 + Y), 0)) == 2 for Y in y8)
check("wall triangle (kappa = 1): corners diag(-1,-1,2) and its Weyl images, i.e. -sqrt3*lambda8 rotated",
      on_wall and np.allclose(np.diag([-1, -1, 2]), -s3 * L[7]))


# ---- the s dial: contract su(3) along a Z2 grading (Inonu-Wigner 1953; Cayley-Klein, Herranz-Santander) ----
def structure(gens):  # real structure constants of a real Lie algebra given as matrices
    G = np.array([g.reshape(-1) for g in gens]).T
    G2 = np.vstack([G.real, G.imag])
    n = len(gens); c = np.zeros((n, n, n))
    for a in range(n):
        for b in range(n):
            br = gens[a] @ gens[b] - gens[b] @ gens[a]
            v = np.concatenate([br.reshape(-1).real, br.reshape(-1).imag])
            c[a, b] = np.linalg.lstsq(G2, v, rcond=None)[0]
    c[np.abs(c) < 1e-12] = 0
    return c


def contract(c, odd, s):  # scale odd generators by sqrt(s): c_ab^e picks up s^((|a|+|b|-|e|)/2)
    n = len(c); p = np.array([1 if i in odd else 0 for i in range(n)]); c2 = c.copy()
    for a in range(n):
        for b in range(n):
            for e in range(n):
                q = p[a] + p[b] - p[e]
                if c[a, b, e] != 0:
                    c2[a, b, e] = c[a, b, e] * (s ** (q // 2) if q >= 0 else np.nan)
    return c2


def jacobi(c):
    J = np.einsum("abd,dce->abce", c, c) + np.einsum("bcd,dae->abce", c, c) + np.einsum("cad,dbe->abce", c, c)
    return np.max(np.abs(J))


def killing_sig(c):
    ad = np.transpose(c, (0, 2, 1))  # ad(a)_{e b} = c_ab^e
    K = np.einsum("aeb,fbe->af", ad, ad)
    ev = np.linalg.eigvalsh((K + K.T) / 2)
    tol = 1e-9 * max(1, np.abs(ev).max())
    return int((ev > tol).sum()), int((ev < -tol).sum()), int((np.abs(ev) <= tol).sum())


T = [1j * L[a] / 2 for a in range(8)]
c0 = structure(T)
dials = {"CP2 (even u(2) = l1 l2 l3 l8)": [3, 4, 5, 6], "rotor (even so(3) = l2 l5 l7)": [0, 2, 3, 5, 7]}
summary["dial"] = {}
svals = np.linspace(-1, 1, 41)
for name, odd in dials.items():
    sig = [killing_sig(contract(c0, odd, s)) for s in svals]
    jac = max(jacobi(contract(c0, odd, s)) for s in svals)
    summary["dial"][name] = {"s": svals.tolist(), "sig": sig}
    nodd = len(odd)
    check(f"s dial {name}: Jacobi holds for every s in [-1,1]", jac < 1e-10, f"max {jac:.1e}")
    check(f"s dial {name}: Killing signature (+,-,0) = (0,8,0) for s>0, ({nodd},{8 - nodd},0) for s<0, degenerate at 0",
          sig[-1] == (0, 8, 0) and sig[0] == (nodd, 8 - nodd, 0) and sig[20][2] > 0, f"s=1 {sig[-1]}, s=0 {sig[20]}, s=-1 {sig[0]}")

# s = -1 explicitly: CP2 dial gives su(2,1), rotor dial gives sl(3,R)
eta = np.diag([1, 1, -1])
Tm = [T[a] if a not in dials["CP2 (even u(2) = l1 l2 l3 l8)"] else 1j * T[a] for a in range(8)]
in_su21 = all(np.allclose(X.conj().T @ eta + eta @ X, 0) and abs(np.trace(X)) < 1e-12 for X in Tm)
rank = np.linalg.matrix_rank(np.array([np.concatenate([X.reshape(-1).real, X.reshape(-1).imag]) for X in Tm]))
check("s = -1 on the CP2 dial is su(2,1) (keeps eta = diag(1,1,-1)), 8 independent generators", in_su21 and rank == 8)
Tr = [T[a] if a not in dials["rotor (even so(3) = l2 l5 l7)"] else 1j * T[a] for a in range(8)]
check("s = -1 on the rotor dial is sl(3,R): all eight generators real and traceless",
      all(np.allclose(X.imag, 0) and abs(np.trace(X)) < 1e-12 for X in Tr))


# s = 0: the contracted algebras
def casimir_on_odd(c, even3, odd):  # su(2) or so(3) Casimir acting on the odd block
    ad = [c[a][np.ix_(odd, odd)].T for a in even3]
    return -sum(M @ M for M in ad)


c_cp = contract(c0, dials["CP2 (even u(2) = l1 l2 l3 l8)"], 0.0)
odd = dials["CP2 (even u(2) = l1 l2 l3 l8)"]
abel = np.allclose(c_cp[np.ix_(odd, odd)], 0)
cas = casimir_on_odd(c_cp, [0, 1, 2], odd)
check("s = 0 on the CP2 dial: u(2) ⋉ C^2 (odd part abelian ideal, isospin 1/2: Casimir 3/4)",
      abel and np.allclose(cas, 0.75 * np.eye(4)))
c_r = contract(c0, dials["rotor (even so(3) = l2 l5 l7)"], 0.0)
odd = dials["rotor (even so(3) = l2 l5 l7)"]
cas = 4 * casimir_on_odd(c_r, [1, 4, 6], odd)  # angular momentum L = (l2, l5, l7) = 2T, so Casimir x 4
check("s = 0 on the rotor dial: so(3) ⋉ R^5, the five are a quadrupole (spin 2: L^2 = l(l+1) = 6)",
      np.allclose(c_r[np.ix_(odd, odd)], 0) and np.allclose(cas, 6 * np.eye(5)))

# ---- the inhomogeneous law: SU(3) ⋉ C^3 ---------------------------------------------------------------------
def su3_el(x):
    H = from_x(x); w, V = np.linalg.eigh(H)
    return V @ np.diag(np.exp(1j * w)) @ V.conj().T


els = [(su3_el(rng.normal(size=8)), rng.normal(size=3) + 1j * rng.normal(size=3)) for _ in range(3)]


def comp(p, q):  # maps x -> M x + b, composed p after q
    return (p[0] @ q[0], p[0] @ q[1] + p[1])


(p, q, r) = els
lhs, rhs = comp(comp(p, q), r), comp(p, comp(q, r))
pinv = (p[0].conj().T, -p[0].conj().T @ p[1])
ident = comp(p, pinv)
x0 = rng.normal(size=3) + 1j * rng.normal(size=3)
check("SU(3) ⋉ C^3: maps x -> Mx + b compose associatively, with identity and inverse; det M stays 1",
      np.allclose(lhs[0], rhs[0]) and np.allclose(lhs[1], rhs[1]) and np.allclose(ident[0], I3) and np.allclose(ident[1], 0)
      and abs(np.linalg.det(lhs[0]) - 1) < 1e-10)
M, b = p
xs_fixed = np.linalg.solve(I3 - M, b)
Mw = np.diag([1, np.exp(0.4j), np.exp(-0.4j)])
check("fixed point x* = (I - M)^-1 b; the wall is det(I - M) = 0, M with eigenvalue 1 (here -1/k becomes eigenvalue 1)",
      np.allclose(M @ xs_fixed + b, xs_fixed) and abs(np.linalg.det(I3 - Mw)) < 1e-12)

# its Lie algebra as the s = 0 point of a dial on su(4): even s(u(3) + u(1)) = u(3), odd = C^3
E = []
for a in range(8):
    X = np.zeros((4, 4), complex); X[:3, :3] = T[a]; E.append(X)
E.append(1j * np.diag([1, 1, 1, -3]) / (2 * np.sqrt(6)))
for i in range(3):
    X = np.zeros((4, 4), complex); X[i, 3], X[3, i] = 1, -1; E.append(X / 2)
    X = np.zeros((4, 4), complex); X[i, 3], X[3, i] = 1j, 1j; E.append(X / 2)
c4 = structure(E); odd4 = list(range(9, 15))
sig_p, sig_0, sig_m = (killing_sig(contract(c4, odd4, s)) for s in (1, 0, -1))
c40 = contract(c4, odd4, 0.0)
cas3 = -sum(np.linalg.matrix_power(c40[a][np.ix_(odd4, odd4)].T, 2) for a in range(8))
check("dial on su(4): s>0 su(4) (0,15,0), s=0 u(3) ⋉ C^3 (su(3) acts as the triplet, Casimir 4/3), s<0 su(3,1) (6,9,0)",
      sig_p == (0, 15, 0) and sig_m == (6, 9, 0) and np.allclose(c40[np.ix_(odd4, odd4)], 0)
      and np.allclose(cas3, (4 / 3) * np.eye(6)) and jacobi(contract(c4, odd4, 0.3)) < 1e-10, f"{sig_p} {sig_0} {sig_m}")

json.dump({"summary": summary, "results": results}, open("results.json", "w"))
print(f"\n{sum(o for _, o in results)} of {len(results)} pass")
