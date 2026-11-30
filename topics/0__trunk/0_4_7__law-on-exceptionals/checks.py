"""0.4.7 The law on the exceptional Lie algebras: F4, E6, E7, E8 (and G2) through the Albert algebra.

The exceptional Lie algebras are not matrix groups the law can be dropped into; they are symmetries of
3 x 3 Hermitian matrices over R, C, H, O (Jordan algebras h3(B), the octonion one is the Albert algebra).
So each check builds h3(B) from octonion structure constants and asks one small question of the law
a o_k b = a + b + k a.b there (a.b = (ab + ba)/2, Jordan's product). numpy only, well under a second each.

  A1-A3  the octonions and the Albert algebra are built right (alternative, Jordan identity, N = det)
  B1-B4  the law on h3(B): commutative, identity 0, NOT associative (already for real symmetric 3x3),
         and the miss is exactly k^2 [L_c, L_a] b, an inner derivation, i.e. an F4 move on h3(O)
  B5-B6  where the law still groups: powers of one value, and a frame (diagonal values)
  C1-C3  the wall: N(1 + k a) = 0 is three real sheets k = -1/lambda_i; N is not multiplicative under
         the law, but N(U_x y) = N(x)^2 N(y): Jordan's quadratic map (the levels page's boost) keeps it
  D1-D4  the wall's symmetry algebra str0(h3(B)) has dims 8, 16, 35, 78 (sl3(R), sl3(C), su*(6), E6);
         the part fixing the identity has dims 3, 8, 21, 52 (so3, su3, sp3, F4) and is all derivations;
         the trace form counts compact/noncompact and gives the real forms' characters 2, 0, -7, -26
  D5-D8  E6 = F4 plus the law's own multiplications L_a (tr a = 0); the lift 1 + k L_a misses, exp keeps;
         the L_a with their brackets generate all of str = E6 + scale (79)
  E1-E2  G2 = derivations of O (dim 14); on O the law's miss is k^2 times the associator
  G1-G3  the law's undo a -> -a(1+ka)^-1 is the Jordan inversion moved to the wall; with translations and
         the law's multiplications it generates the conformal algebras, E7 (133) on the Albert algebra
  G4     the same on 2 x 2 values: Lorentz as wall keepers, and so(n,2) for spacetime dims n = 3, 4, 6, 10
  F1-F2  Freudenthal-Tits square by Tits' formula (dims, incl. E7 133 and E8 248), and the
         Kantor-Koecher-Tits count: translations + structure + inversions = sl2, so(10,2), E7
"""
import numpy as np

rng = np.random.default_rng(46)
K = 0.7
results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  ({detail})" if detail else ""))


# ---------- octonions by Cayley-Dickson: (a,b)(c,d) = (ac - d*b, da + bc*) ----------
def cd_mult(x, y):
    n = len(x)
    if n == 1:
        return x * y
    h = n // 2
    a, b, c, d = x[:h], x[h:], y[:h], y[h:]
    conj = lambda z: np.concatenate([z[:1], -z[1:]])
    return np.concatenate([cd_mult(a, c) - cd_mult(conj(d), b), cd_mult(d, a) + cd_mult(b, conj(c))])


E8 = np.eye(8)
OCT = np.array([[cd_mult(E8[i], E8[j]) for j in range(8)] for i in range(8)])  # OCT[i,j,:] = e_i e_j
omul = lambda x, y: np.einsum("...i,...j,ijk->...k", x, y, OCT)
oconj = lambda z: z * np.array([1] + [-1] * 7)

x, y = rng.normal(size=(2, 8))
check("A1 octonions are alternative (x x)y = x(x y), and |xy| = |x||y|",
      np.allclose(omul(omul(x, x), y), omul(x, omul(x, y)))
      and np.isclose(np.linalg.norm(omul(x, y)), np.linalg.norm(x) * np.linalg.norm(y)))


# ---------- h3(B): 3x3 Hermitian matrices over B = first n units of O (n = 1, 2, 4, 8) ----------
def albert(n, size=3):
    basis = []
    offd = [(0, 1), (0, 2), (1, 2)] if size == 3 else [(0, 1)]
    for i in range(size):
        M = np.zeros((3, 3, 8)); M[i, i, 0] = 1; basis.append(M)
    for (p, q) in offd:
        for u in range(n):
            M = np.zeros((3, 3, 8)); M[p, q] = E8[u]; M[q, p] = oconj(E8[u]); basis.append(M)
    B = np.array(basis)                                  # (d, 3, 3, 8)
    d = len(B)
    flat = B.reshape(d, -1)
    pinv = np.linalg.pinv(flat.T)                        # matrix -> coordinates
    prod = np.einsum("pima,qmjb,abc->pqijc", B, B, OCT)   # matrix products
    jord = 0.5 * (prod + prod.transpose(1, 0, 2, 3, 4))
    c = np.einsum("pqx,lx->pql", jord.reshape(d, d, -1), pinv)            # structure constants
    tr = np.array([1.0] * size + [0.0] * (d - size))
    return dict(B=B, c=c, tr=tr, d=d, flat=flat, deg=size, n=n)


ALB = {n: albert(n) for n in (1, 2, 4, 8)}
NAME = {1: "R", 2: "C", 4: "H", 8: "O"}


def jp(J, a, b):  # Jordan product in coordinates
    return np.einsum("...p,...q,pql->...l", a, b, J["c"])


def L(J, a):      # left multiplication matrix L_a (column l, row ...)
    return np.einsum("p,pql->lq", a, J["c"])


def one(J):
    return J["tr"].copy()


def norm(J, a):   # generic norm (cubic): N = (t^3 - 3 t s2 + 2 s3)/6, t = tr a, s2 = tr a^2, s3 = tr a^3
    a2 = jp(J, a, a); a3 = jp(J, a2, a)
    t, s2, s3 = a @ J["tr"], a2 @ J["tr"], a3 @ J["tr"]
    if J["deg"] == 2:                               # 2 x 2: the determinant (t^2 - s2)/2
        return (t * t - s2) / 2
    return (t**3 - 3 * t * s2 + 2 * s3) / 6


def circ(J, a, b, k=K):
    return a + b + k * jp(J, a, b)


def U(J, x, y):   # Jordan's quadratic map U_x y = 2 x.(x.y) - x^2.y
    return 2 * jp(J, x, jp(J, x, y)) - jp(J, jp(J, x, x), y)


A = ALB[8]
a, b = rng.normal(size=(2, 27))
a2 = jp(A, a, a)
jid = jp(A, jp(A, a2, b), a) - jp(A, a2, jp(A, b, a))
check("A2 h3(O) is a Jordan algebra: (a^2.b).a = a^2.(b.a)", np.abs(jid).max() < 1e-10, f"miss {np.abs(jid).max():.1e}")
S = rng.normal(size=(3, 3)); S = S + S.T
s = np.array([S[0, 0], S[1, 1], S[2, 2], S[0, 1], S[0, 2], S[1, 2]])
check("A3 on real symmetric 3x3 the generic norm N is the determinant", np.isclose(norm(ALB[1], s), np.linalg.det(S)))

# ---------- B: the law on h3(B) ----------
a, b, c = rng.normal(size=(3, 27))
check("B1 the law is commutative and 0 is its identity", np.allclose(circ(A, a, b), circ(A, b, a)) and np.allclose(circ(A, a, 0 * a), a))
misses = {}
for n, J in ALB.items():
    d = J["d"]; p, q, r = rng.normal(size=(3, d))
    misses[n] = np.abs(circ(J, circ(J, p, q), r) - circ(J, p, circ(J, q, r))).max()
check("B2 the law does NOT group on h3(B), already for real symmetric 3x3 (Jordan product isn't associative)",
      all(m > 1e-3 for m in misses.values()), ", ".join(f"{NAME[n]} {m:.2f}" for n, m in misses.items()))
assoc = circ(A, circ(A, a, b), c) - circ(A, a, circ(A, b, c))
Dca = L(A, c) @ L(A, a) - L(A, a) @ L(A, c)
check("B3 the miss is exactly k^2 [L_c, L_a] b", np.allclose(assoc, K**2 * Dca @ b))


def is_derivation(J, D, trials=3):
    ok = True
    for _ in range(trials):
        u, v = rng.normal(size=(2, J["d"]))
        ok &= np.allclose(D @ jp(J, u, v), jp(J, D @ u, v) + jp(J, u, D @ v), atol=1e-9)
    return ok


check("B4 [L_c, L_a] is a derivation of h3(O): the law's miss is an F4 move applied to b", is_derivation(A, Dca))
# B5: powers of one value: the law groups
p = rng.normal(size=27); p2 = jp(A, p, p); p3 = jp(A, p2, p)
gm = np.abs(circ(A, circ(A, p, p2), p3) - circ(A, p, circ(A, p2, p3))).max()
check("B5 on powers of one value (power-associative) the law groups", gm < 1e-9, f"miss {gm:.1e}")
dg = [np.concatenate([rng.normal(size=3), np.zeros(24)]) for _ in range(3)]
fm = np.abs(circ(A, circ(A, dg[0], dg[1]), dg[2]) - circ(A, dg[0], circ(A, dg[1], dg[2]))).max()
inv = -dg[0] / (1 + K * dg[0]) * (np.arange(27) < 3)
check("B6 in a frame (diagonal values) the law groups, with inverse -a/(1+ka) off the wall",
      fm < 1e-12 and np.allclose(circ(A, dg[0], inv), 0))

# ---------- C: the wall ----------
X = rng.normal(size=27)
X2 = jp(A, X, X)
t, s2, n3 = X @ A["tr"], X2 @ A["tr"], norm(A, X)
coef = [n3, (t * t - s2) / 2, t, 1.0]          # N(1 + kX) = 1 + t k + sigma2 k^2 + N k^3
ks = np.array([0.31, -0.8, 1.7])
direct = np.array([norm(A, one(A) + kk * X) for kk in ks])
check("C1 N(1 + kX) = 1 + tr(X) k + s2(X) k^2 + N(X) k^3 (the wall polynomial)", np.allclose(direct, np.polyval(coef, ks)))
real3 = 0
for _ in range(200):
    Y = rng.normal(size=27); Y2 = jp(A, Y, Y)
    roots = np.roots([norm(A, Y), ((Y @ A["tr"])**2 - Y2 @ A["tr"]) / 2, Y @ A["tr"], 1.0])
    real3 += np.all(np.abs(roots.imag) < 1e-6 * (1 + np.abs(roots)))
check("C2 the wall is three real sheets: N(1 + kX) has 3 real roots k = -1/lambda for every X (200 random)",
      real3 == 200, f"{real3}/200")
u, v = rng.normal(size=(2, 27))
mult = norm(A, one(A) + K * circ(A, u, v)) - norm(A, one(A) + K * u) * norm(A, one(A) + K * v)
xx, yy = rng.normal(size=(2, 27))
quad = norm(A, U(A, xx, yy)) - norm(A, xx)**2 * norm(A, yy)
check("C3 N(1 + k(a o b)) != N(1+ka) N(1+kb) (miss), but N(U_x y) = N(x)^2 N(y) and U_x 1 = x^2",
      abs(mult) > 1e-3 and abs(quad) < 1e-8 * (1 + abs(norm(A, xx)**2 * norm(A, yy)))
      and np.allclose(U(A, xx, one(A)), jp(A, xx, xx)), f"law miss {abs(mult):.2f}, U miss {abs(quad):.1e}")


# ---------- D: the wall's symmetry algebra, row by row ----------
def dN(J, x, e):  # exact derivative of the cubic N at x along e (five-point stencil, exact to degree 4)
    f = lambda h: norm(J, x + h * e)
    return (8 * (f(1) - f(-1)) - (f(2) - f(-2))) / 12


def null_basis(M, tol=1e-8):
    _, sv, Vt = np.linalg.svd(M)
    rank = int((sv > tol * sv[0]).sum())
    return Vt[rank:]


def gradN(J, X):  # grad N at the rows of X: (t^2 - s2)/2 tr - t T x + T x^2, T = trace form
    T = np.einsum("pil,l->pi", J["c"], J["tr"])
    X2 = jp(J, X, X)
    t, s2 = X @ J["tr"], X2 @ J["tr"]
    if J["deg"] == 2:
        return np.outer(t, J["tr"]) - X @ T
    return np.outer((t * t - s2) / 2, J["tr"]) - t[:, None] * (X @ T) + X2 @ T


def str0(J):
    d = J["d"]
    X = rng.normal(size=(d * d + 60, d))
    rows = np.einsum("pi,pj->pij", gradN(J, X), X).reshape(len(X), -1)   # sum_ij g_i T_ij x_j = 0
    return null_basis(rows)


xg = rng.normal(size=27)
check("D0 the gradient formula for N matches an exact five-point derivative",
      np.allclose(gradN(A, xg[None])[0], [dN(A, xg, e) for e in np.eye(27)]))


ROW_R, ROW_C, CHAR, STR0 = {}, {}, {}, {}
for n, J in ALB.items():
    d = J["d"]
    Tn = str0(J)                                        # basis of {T : N(x + eps T x) = N(x) + o(eps)}
    ROW_C[n] = len(Tn)
    STR0[n] = Tn
    on = one(J)
    fix = null_basis(np.array([(t.reshape(d, d) @ on) for t in Tn]).T) @ Tn  # combos with T 1 = 0
    ROW_R[n] = len(fix)
    if n == 8:
        D52 = [t.reshape(d, d) for t in fix]
    # trace form tr(T S) on str0: negative on the compact part, positive on the noncompact part
    G = np.array([[np.trace(s1.reshape(d, d) @ s2.reshape(d, d)) for s2 in Tn] for s1 in Tn])
    ev = np.linalg.eigvalsh((G + G.T) / 2)
    CHAR[n] = (int((ev > 1e-8).sum()), int((ev < -1e-8).sum()))
check("D1 symmetries of the wall N = 0 (structure algebra str0): dims 8, 16, 35, 78 = sl3(R), sl3(C), su*(6), E6",
      [ROW_C[n] for n in (1, 2, 4, 8)] == [8, 16, 35, 78], str([ROW_C[n] for n in (1, 2, 4, 8)]))
check("D2 the part fixing the identity: dims 3, 8, 21, 52 = so3, su3, sp3, F4",
      [ROW_R[n] for n in (1, 2, 4, 8)] == [3, 8, 21, 52], str([ROW_R[n] for n in (1, 2, 4, 8)]))
check("D3 all 52 are derivations of h3(O) (F4 = automorphisms = symmetries of the law itself)",
      all(is_derivation(A, D, 1) for D in D52))
chars = [CHAR[n][0] - CHAR[n][1] for n in (1, 2, 4, 8)]
check("D4 noncompact minus compact = 2, 0, -7, -26: sl3(R), sl3(C), su*(6), E6(-26)", chars == [2, 0, -7, -26],
      ", ".join(f"{NAME[n]} {CHAR[n][0]}-{CHAR[n][1]}" for n in (1, 2, 4, 8)))

aa, xx = rng.normal(size=(2, 27))
lhs = gradN(A, xx[None])[0] @ (L(A, aa) @ xx)
check("D5 the law's own multiplication moves the wall by its trace: dN_x(a.x) = tr(a) N(x)",
      np.isclose(lhs, (aa @ A["tr"]) * norm(A, xx)))
Ls = [L(A, e - (e @ A["tr"]) / 3 * one(A)) for e in np.eye(27)]           # L_a with tr a = 0
span = np.linalg.matrix_rank(np.array([m.ravel() for m in D52 + Ls]), 1e-8)
check("D6 E6 = F4 + {L_a : tr a = 0}: 52 turns plus 26 boosts that are the law's own multiplications",
      span == 78, f"rank {span}")


def expm(M):
    E, T = np.eye(len(M)), np.eye(len(M))
    for j in range(1, 40):
        T = T @ M / j; E = E + T
    return E


a0 = 0.3 * (aa - (aa @ A["tr"]) / 3 * one(A))
lin = norm(A, (np.eye(27) + K * L(A, a0)) @ xx) - norm(A, xx)
ex = norm(A, expm(K * L(A, a0)) @ xx) - norm(A, xx)
check("D7 the law's lift 1 + k L_a misses the wall's symmetry; exp(k L_a) keeps it (cf. Cayley in 0.4.5)",
      abs(lin) > 1e-3 and abs(ex) < 1e-9 * (1 + abs(norm(A, xx))), f"lift miss {abs(lin):.3f}, exp miss {abs(ex):.1e}")

Lb = [L(A, e) for e in np.eye(27)]
brk = [Lb[i] @ Lb[j] - Lb[j] @ Lb[i] for i in range(27) for j in range(i + 1, 27)]
gen = np.linalg.matrix_rank(np.array([m.ravel() for m in Lb + brk]), 1e-8)
check("D8 the law's multiplications L_a and their brackets span 79 = E6 + scale: the whole structure algebra",
      gen == 79, f"rank {gen}")

# ---------- E: G2 on the octonions ----------
Lo = lambda z: np.einsum("i,ijk->kj", z, OCT)
Ro = lambda z: np.einsum("j,ijk->ki", z, OCT)
gens = []
for i in range(1, 8):
    for j in range(i + 1, 8):
        p, q = E8[i], E8[j]
        D = (Lo(p) @ Lo(q) - Lo(q) @ Lo(p)) + (Lo(p) @ Ro(q) - Ro(q) @ Lo(p)) + (Ro(p) @ Ro(q) - Ro(q) @ Ro(p))
        gens.append(D.ravel())
check("E1 G2: inner derivations of O span dimension 14", np.linalg.matrix_rank(np.array(gens), 1e-9) == 14)
p, q, r = rng.normal(size=(3, 8))
oc = lambda u, v: u + v + K * omul(u, v)
lawmiss = oc(oc(p, q), r) - oc(p, oc(q, r))
asso = omul(omul(p, q), r) - omul(p, omul(q, r))
check("E2 on O the law's miss is k^2 times the associator (the G2-invariant 3-form's object)", np.allclose(lawmiss, K**2 * asso))

# ---------- F: the square and the conformal count (arithmetic) ----------
dimA, derA = {1: 1, 2: 2, 4: 4, 8: 8}, {1: 0, 2: 0, 4: 3, 8: 14}
derJ = ROW_R                                             # computed in D2
tits = {(m, n): derA[m] + (dimA[m] - 1) * (3 + 3 * n - 1) + derJ[n] for m in (1, 2, 4, 8) for n in (1, 2, 4, 8)}
want = [[3, 8, 21, 52], [8, 16, 35, 78], [21, 35, 66, 133], [52, 78, 133, 248]]
got = [[tits[(m, n)] for n in (1, 2, 4, 8)] for m in (1, 2, 4, 8)]
check("F1 Tits' formula der(A) + A0 x J0 + der(J), with der(J) from D2, gives the magic square up to E8 = 248",
      got == want, str(got))
kkt = {"R (sl2)": 1 + 1 + 1, "h2(O) (so(10,2))": 10 + (45 + 1) + 10, "h3(O) (E7)": 27 + (ROW_C[8] + 1) + 27}
check("F2 the count translations + structure + inversions: 3 = sl2, 66 = so(10,2), 133 = E7 (G3 builds it)",
      list(kkt.values()) == [3, 66, 133], str(kkt))



# ---------- G: the law's undo is the inversion E7 needs ----------
def jinv(J, x):   # Jordan inverse x^-1 = x# / N(x), x# = x^2 - tr(x) x + s2(x) 1
    x2 = jp(J, x, x); t = x @ J["tr"]
    if J["deg"] == 2:
        return (t * one(J) - x) / norm(J, x)
    return (x2 - t * x + (t * t - x2 @ J["tr"]) / 2 * one(J)) / norm(J, x)


def undo(J, a, k=K):  # the law's inverse of a: -1/k + (1/k)(1 + k a)^-1
    return (-one(J) + jinv(J, one(J) + k * a)) / k


a = rng.normal(size=27) * 0.3
ua = undo(A, a)
check("G1 the law's undo a -> -1/k + (1/k)(1+ka)^-1 really undoes (a o undo(a) = 0) and is its own undo",
      np.allclose(circ(A, a, ua), 0) and np.allclose(undo(A, ua), a) and np.allclose(jp(A, jinv(A, a), a), one(A)))
h = 1e-6; v = rng.normal(size=27)
Dund = (undo(A, a + h * v) - undo(A, a - h * v)) / (2 * h)
Uz = U(A, one(A) + K * a, v)
pred = -U(A, jinv(A, one(A) + K * a), v)
check("G2 the undo is not affine: its derivative is -U_{(1+ka)^-1}, a structure map (it keeps the wall's shape)",
      np.allclose(Dund, pred, atol=1e-6) and np.isclose(norm(A, pred), -norm(A, v) / norm(A, one(A) + K * a)**2))


def conformal_dim(J):
    """Vector fields: translations c, linear T x (T in str = str0 + scale), and the undo's conjugate of a
    translation, which is -U_{1+kx} c; its new part is the quadratic field U_x c. Rank and closure."""
    d = J["d"]; I = np.eye(d)
    lin = [t.reshape(d, d) for t in STR0[J["n"]]] + [I]
    P = rng.normal(size=(12, d)) * 0.5
    fields = [lambda x, c=c: c + 0 * x for c in I]
    fields += [lambda x, T=T: x @ T.T for T in lin]
    fields += [lambda x, c=c: -np.array([U(J, one(J) + K * xi, c) for xi in x]) for c in I]
    ev = lambda f: f(P).ravel()
    Mx = np.array([ev(f) for f in fields]).T
    rank = np.linalg.matrix_rank(Mx, 1e-8)

    def bracket(f, g):  # [f, g](x) = Dg(x) f(x) - Df(x) g(x), exact for these quadratic fields
        def br(x):
            fx, gx = f(x), g(x)
            Dg = (8 * (g(x + fx) - g(x - fx)) - (g(x + 2 * fx) - g(x - 2 * fx))) / 12
            Df = (8 * (f(x + gx) - f(x - gx)) - (f(x + 2 * gx) - f(x - 2 * gx))) / 12
            return Dg - Df
        return br
    worst = 0.0
    nc, nl = d, len(lin)
    c_, T_, Q_ = (lambda i: i % nc), (lambda i: nc + i % nl), (lambda i: nc + nl + i % nc)
    pairs = [(c_(0), T_(1)), (c_(1), Q_(2)), (T_(3), Q_(4)), (Q_(5), Q_(1)), (T_(7), T_(8)), (c_(2), c_(3))]
    for i, j in pairs:                                   # one pair of each kind: c-T, c-Q, T-Q, Q-Q, T-T, c-c
        y = ev(bracket(fields[i], fields[j]))
        res = y - Mx @ np.linalg.lstsq(Mx, y, rcond=None)[0]
        worst = max(worst, np.abs(res).max() / (1 + np.abs(y).max()))
    return rank, worst


CONF = {n: conformal_dim(J) for n, J in ALB.items()}
check("G3 translations + the law's multiplications + the law's undo close into dims 21, 35, 66, 133 = sp6(R), su(3,3), so*(12), E7",
      [CONF[n][0] for n in (1, 2, 4, 8)] == [21, 35, 66, 133] and max(w for _, w in CONF.values()) < 1e-7,
      ", ".join(f"{NAME[n]} {CONF[n][0]} (closure miss {CONF[n][1]:.0e})" for n in (1, 2, 4, 8)))

# 2 x 2 values (spin factors h2(B), the levels page's spacetimes): same machinery, determinant as N
H2 = {n: albert(n, 2) for n in (1, 2, 4, 8)}
for n, J in H2.items():
    STR0[(2, n)] = str0(J)
    J["n"] = (2, n)
lor = [len(STR0[(2, n)]) for n in (1, 2, 4, 8)]
CONF2 = {n: conformal_dim(J) for n, J in H2.items()}
check("G4 on 2 x 2 values the wall keepers are Lorentz (3, 6, 15, 45, as 0.4.4) and shift + multiply + undo give "
      "10, 15, 28, 66 = so(3,2), so(4,2) = su(2,2), so(6,2), so(10,2): the conformal algebras of 3-, 4-, 6-, 10-dim spacetime",
      lor == [3, 6, 15, 45] and [CONF2[n][0] for n in (1, 2, 4, 8)] == [10, 15, 28, 66] and max(w for _, w in CONF2.values()) < 1e-7,
      f"Lorentz {lor}, conformal {[int(CONF2[n][0]) for n in (1, 2, 4, 8)]}")
print(f"\n{sum(results)} of {len(results)} checks pass")
