"""0.4.7 round 2: can the law reach E8 by stacking it twice?

Round 1 (checks.py) built E7 as the law's shift, multiply and undo acting on the Albert algebra J. Here
the law is stacked once more:
  - level 1: the law's moves on J (the conformal algebra g = E7 on h3(O)) act on the cubic polynomials
    of the law's wall, spanned by 1, <a, x>, <b, x#>, N(x): that is 1 + 27 + 27 + 1 = 56 functions;
  - level 2: the law's moves on the line (shift, multiply, undo: sl2) act on a 2-dim space W;
  - join: L = g + sl2 + (V x W), with [V x W, V x W] -> g + sl2 through the invariant pairings.
Jacobi fixes the one free ratio in that last bracket, if any ratio works at all. That is the test: for
a generic symplectic representation no ratio works, so a pass is not automatic.

  H1-H4  the cubic polynomials form a representation (dims 4, 14, 20, 32, 56), with one invariant
         symplectic form, for J = R (norm x^3), h3(R), h3(C), h3(H), h3(O)
  H5     Jacobi has a solution for every J, and the stacked algebra has dims 14, 52, 78, 133, 248:
         G2, F4, E6, E7, E8 (the fourth row of the magic square, and G2 below it)
  H6     the full Jacobi identity holds on random triples of the 248-dim algebra
  H7     each invariant form counts noncompact minus compact: 2, 4, 2, -5, -24, the quaternionic real
         forms G2(2), F4(4), E6(2), E7(-5), E8(-24)
  H8     control: the same stack with binary quintics (law on the line acting on degree-5 polynomials)
         has no Jacobi solution; the construction is not automatic, the law's cubic wall is what makes it close
numpy only; each check well under a second.
"""
import numpy as np

rng = np.random.default_rng(47)
K = 0.7
results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  ({detail})" if detail else ""))


# ---------- the same builders as checks.py (octonions, h3(B), Jordan product, norm, str0) ----------
def cd_mult(x, y):
    n = len(x)
    if n == 1:
        return x * y
    h = n // 2
    a, b, c, d = x[:h], x[h:], y[:h], y[h:]
    conj = lambda z: np.concatenate([z[:1], -z[1:]])
    return np.concatenate([cd_mult(a, c) - cd_mult(conj(d), b), cd_mult(d, a) + cd_mult(b, conj(c))])


E8 = np.eye(8)
OCT = np.array([[cd_mult(E8[i], E8[j]) for j in range(8)] for i in range(8)])
oconj = lambda z: z * np.array([1] + [-1] * 7)


def h3(n):
    basis = []
    for i in range(3):
        M = np.zeros((3, 3, 8)); M[i, i, 0] = 1; basis.append(M)
    for (p, q) in [(0, 1), (0, 2), (1, 2)]:
        for u in range(n):
            M = np.zeros((3, 3, 8)); M[p, q] = E8[u]; M[q, p] = oconj(E8[u]); basis.append(M)
    B = np.array(basis); d = len(B)
    pinv = np.linalg.pinv(B.reshape(d, -1).T)
    prod = np.einsum("pima,qmjb,abc->pqijc", B, B, OCT)
    jord = 0.5 * (prod + prod.transpose(1, 0, 2, 3, 4))
    c = np.einsum("pqx,lx->pql", jord.reshape(d, d, -1), pinv)
    return dict(c=c, tr=np.array([1.0] * 3 + [0.0] * (d - 3)), d=d)


def line():  # R as a cubic Jordan algebra: product xy, trace 3x, so N(x) = x^3
    return dict(c=np.ones((1, 1, 1)), tr=np.array([3.0]), d=1)


def jp(J, a, b):
    return np.einsum("...p,...q,pql->...l", a, b, J["c"], optimize=True)


def one(J):
    return J["tr"] / J["tr"] @ np.linalg.pinv(np.atleast_2d(J["tr"])).ravel() if False else (
        np.array([1.0]) if J["d"] == 1 else J["tr"].copy())


def sharp(J, x):  # x# = x^2 - tr(x) x + s2(x) 1, s2 = (t^2 - tr x^2)/2  (adjoint: x.x# = N(x) 1)
    x2 = jp(J, x, x); t = x @ J["tr"]
    return x2 - t[..., None] * x + ((t * t - x2 @ J["tr"]) / 2)[..., None] * one(J)


def norm(J, x):
    x2 = jp(J, x, x); x3 = jp(J, x2, x)
    t, s2, s3 = x @ J["tr"], x2 @ J["tr"], x3 @ J["tr"]
    return (t**3 - 3 * t * s2 + 2 * s3) / 6


def gram(J):  # trace form <a, b> = tr(a.b)
    return np.einsum("pql,l->pq", J["c"], J["tr"])


def str0(J):
    d = J["d"]
    if d == 1:
        return np.zeros((0, 1))
    G = gram(J)
    X = rng.normal(size=(d * d + 60, d))
    g = sharp(J, X) @ G                    # grad N = x# (in trace-form duality)
    rows = np.einsum("pi,pj->pij", g, X).reshape(len(X), -1)
    _, sv, Vt = np.linalg.svd(rows)
    return Vt[int((sv > 1e-8 * sv[0]).sum()):]


def Lmat(J, a):
    return np.einsum("p,pql->lq", a, J["c"])


# ---------- level 1: the law's moves on J acting on the cubic polynomials of its wall ----------
def law_fields(J):
    """E7-type algebra as vector fields on J: shifts c, linear maps T (str0 + scale), and the undo's
    conjugate of a shift, whose new part is the quadratic field U_x c. Each field: (kind, data)."""
    d = J["d"]; I = np.eye(d)
    lin = [t.reshape(d, d) for t in str0(J)] + [I]
    return [("c", c) for c in I] + [("T", T) for T in lin] + [("Q", c) for c in I]


def representation(J):
    """rho(X) f = df(X) - lam div(X) f on the 56-type basis 1, <a,x>, <b,x#>, N(x), for every law move X,
    evaluated at random points (all fields at once). lam is fitted: the one weight that keeps the span closed."""
    d, G, tr, c = J["d"], gram(J), J["tr"], J["c"]
    fields = law_fields(J)
    nc, nT = d, len(fields) - 2 * d
    X = rng.normal(size=(2 * (2 * d + 2) + 30, d)) * 0.6
    P = len(X)
    LX = np.einsum("pi,ijl->plj", X, c)                    # L_x per point: (x.v)_l = LX[p, l, j] v_j
    X2 = jp(J, X, X)
    LX2 = np.einsum("pi,ijl->plj", X2, c)
    UX = 2 * LX @ LX - LX2                                 # U_x per point
    SX = sharp(J, X)
    F = np.concatenate([np.ones((P, 1)), X @ G, SX @ G, norm(J, X)[:, None]], axis=1)
    ell = np.einsum("ijj->i", np.einsum("ijl->ilj", c))   # tr L_{e_i}
    Ts = np.array([f[1] for f in fields[nc:nc + nT]])
    # field values V[f, p, :]: shifts c (constant), linear T x, and the undo's quadratic field U_x c
    V = np.concatenate([np.broadcast_to(np.eye(d)[:, None, :], (d, P, d)),
                        np.einsum("tij,pj->tpi", Ts, X),
                        np.transpose(UX, (2, 0, 1))], axis=0)
    div = np.concatenate([np.zeros((d, P)), np.einsum("tii->t", Ts)[:, None] * np.ones(P),
                          2 * np.einsum("plj,l->jp", LX, ell)], axis=0)   # div U_x c = 2 tr L_{x.c}
    tX, tV = X @ tr, V @ tr
    XV = np.einsum("plj,fpj->fpl", LX, V)
    dsharp = 2 * XV - tX[None, :, None] * V - tV[:, :, None] * X[None] + \
        (tX[None] * tV - XV @ tr)[:, :, None] * one(J)
    dN = np.einsum("pi,ij,fpj->fp", SX, G, V)
    D = np.concatenate([np.zeros((len(V), P, 1)), V @ G, dsharp @ G, dN[:, :, None]], axis=2)
    Fp = np.linalg.pinv(F)
    proj = lambda Y: Y - F @ (Fp @ Y)                      # works on stacks (f, P, n)
    DF = div[:, :, None] * F[None]
    A, Bv = proj(D), proj(DF)
    lam = (A.ravel() @ Bv.ravel()) / (Bv.ravel() @ Bv.ravel())
    res = np.abs(A - lam * Bv).max()
    rho = Fp @ (D - lam * DF)                              # matrices on coefficients
    return rho, lam, res, rho[nc + nT - 1]                 # last linear field = the scale


def span_basis(mats, tol=1e-8):
    M = np.array([m.ravel() for m in mats])
    _, sv, Vt = np.linalg.svd(M, full_matrices=False)
    r = int((sv > tol * sv[0]).sum())
    n = mats[0].shape[0]
    return np.array([v.reshape(n, n) for v in Vt[:r]])


def symplectic_form(rho):
    """All W with R^T W + W R = 0 for every R in the algebra. In the eigenbasis Q of one generic element
    R0 (R0 Q = Q D) the condition reads (r_k + r_l) W~_kl = 0, so W~ can only pair opposite eigenvalues;
    then two more generic elements fix the rest. Returns a real basis of the solutions."""
    n = rho.shape[1]
    R0, R1, R2 = np.einsum("ka,aij->kij", rng.normal(size=(3, len(rho))), rho)
    r, Q = np.linalg.eig(R0)
    Qi = np.linalg.inv(Q)
    pairs = [(k, l) for k in range(n) for l in range(n) if abs(r[k] + r[l]) < 1e-6 * (1 + abs(r).max())]
    Ws = [np.outer(Qi[k], Qi[l]) for k, l in pairs]       # W = Q^-T E_kl Q^-1
    M = np.array([np.concatenate([(R.T @ W + W @ R).ravel() for R in (R1, R2)]) for W in Ws]).T
    _, sv, Vt = np.linalg.svd(M, full_matrices=False)
    null = Vt[int((sv > 1e-9 * sv[0]).sum()):].conj()
    out = []
    for v in null:
        W = np.einsum("p,pij->ij", v, np.array(Ws))
        W = W / W.ravel()[np.abs(W).argmax()]             # fix the phase: a real form up to a constant
        out.append(W.real)
    return out


# ---------- level 2 and the join ----------
SL2 = np.array([[[0, 1], [0, 0]], [[1, 0], [0, -1]], [[0, 0], [1, 0]]], float)  # the law's shift, multiply, undo on a line
EPS = np.array([[0, 1], [-1, 0]], float)


def moment(basis, Om):
    """mu(P) for P = u v^T is sum_ab Binv_ab Om(X_a u, v) X_b, B the trace form: an equivariant map
    V x V -> g (linear in P, so sums of such pairs go in at once)."""
    B = np.einsum("aij,bji->ab", basis, basis)
    Binv = np.linalg.inv(B)
    Ma = np.einsum("aji,jk->aik", basis, Om).reshape(len(basis), -1)   # Om(X_a u, v) = u^T X_a^T Om v
    flat = basis.reshape(len(basis), -1)
    n = basis.shape[1]
    return lambda P: ((Ma @ P.ravel()) @ Binv @ flat).reshape(n, n)


class Stack:
    """L = g + sl2 + V x W. Elements are (A, S, X): A in g (n x n), S in sl2 (2 x 2), X in V x W (n x 2)."""
    def __init__(self, g, Om, h=SL2, epsW=EPS):
        self.g, self.Om, self.h, self.ep = g, Om, h, epsW
        self.mu, self.muW = moment(g, Om), moment(h, epsW)
        self.al, self.be = 1.0, 1.0

    def vv(self, X, Y):  # [X, Y] for X, Y in V x W, split into its g and sl2 parts
        return self.mu(X @ self.ep @ Y.T), self.muW(X.T @ self.Om @ Y)   # sum_jl eps_jl mu(X_j, Y_l), sum_jl Om(X_j, Y_l) muW(e_j, e_l)

    def br(self, x, y):
        A, S, X = x; B, T, Y = y
        gp, hp = self.vv(X, Y)
        return (A @ B - B @ A + self.al * gp, S @ T - T @ S + self.be * hp, A @ Y - B @ X + Y @ S.T - X @ T.T)

    def rand(self, parts="gsv"):
        n = self.g.shape[1]
        A = np.einsum("a,aij->ij", rng.normal(size=len(self.g)), self.g) if "g" in parts else np.zeros((n, n))
        S = np.einsum("a,aij->ij", rng.normal(size=3), self.h) if "s" in parts else np.zeros((2, 2))
        X = rng.normal(size=(n, 2)) if "v" in parts else np.zeros((n, 2))
        return (A, S, X)

    def jac(self, x, y, z):
        add = lambda *t: tuple(sum(p) for p in zip(*t))
        return add(self.br(self.br(x, y), z), self.br(self.br(y, z), x), self.br(self.br(z, x), y))

    def solve_ratio(self, trials=4):
        """Jacobi on three V x W elements is linear in (al, be): find a non-zero solution if one exists."""
        rows = []
        for _ in range(trials):
            x, y, z = (self.rand("v") for _ in range(3))
            cols = []
            for al, be in [(1.0, 0.0), (0.0, 1.0)]:
                self.al, self.be = al, be
                J = self.jac(x, y, z)
                cols.append(np.concatenate([m.ravel() for m in J]))
            rows.append(np.array(cols).T)
        M = np.concatenate(rows)
        _, sv, Vt = np.linalg.svd(M, full_matrices=False)
        rel = sv[-1] / sv[0]
        self.al, self.be = Vt[-1]
        return rel

    def worst_jacobi(self, trials=3):
        w = 0.0
        for _ in range(trials):
            x, y, z = (self.rand() for _ in range(3))
            J = self.jac(x, y, z)
            scale = 1 + max(np.abs(m).max() for m in self.br(self.br(x, y), z))
            w = max(w, max(np.abs(m).max() for m in J) / scale)
        return w

    def dim(self):
        return len(self.g) + 3 + 2 * self.g.shape[1]


# ---------- H1-H7: the fourth row of the magic square ----------
CASES = [("R (x^3)", line(), "G2", 14), ("h3(R)", h3(1), "F4", 52), ("h3(C)", h3(2), "E6", 78),
         ("h3(H)", h3(4), "E7", 133), ("h3(O)", h3(8), "E8", 248)]
info = {}
for name, J, target, dim in CASES:
    rho, lam, res, _ = representation(J)
    g = span_basis(list(rho))
    Oms = symplectic_form(g)
    info[name] = dict(J=J, rho=rho, lam=lam, res=res, g=g, Oms=Oms, target=target, dim=dim)

check("H1 the cubic polynomials 1, <a,x>, <b,x#>, N(x) are closed under the law's moves (one weight fits)",
      all(v["res"] < 1e-8 for v in info.values()),
      ", ".join(f"{k}: weight {v['lam']:.4f}" for k, v in info.items()))
check("H2 their dimensions are 4, 14, 20, 32, 56", [v["rho"].shape[1] for v in info.values()] == [4, 14, 20, 32, 56])
check("H3 the law's moves act faithfully there: 3, 21, 35, 66, 133 = sl2, sp6, su(3,3), so*(12), E7",
      [len(v["g"]) for v in info.values()] == [3, 21, 35, 66, 133], str([len(v["g"]) for v in info.values()]))
def inv_miss(g, W):
    return max(np.abs(R.T @ W + W @ R).max() for R in g) / np.abs(W).max()


check("H4 each carries exactly one invariant form, and it is symplectic (antisymmetric)",
      all(len(v["Oms"]) == 1 and np.allclose(v["Oms"][0], -v["Oms"][0].T) and inv_miss(v["g"], v["Oms"][0]) < 1e-9
          for v in info.values()), "invariance miss under every move " +
      ", ".join(f"{inv_miss(v['g'], v['Oms'][0]):.0e}" for v in info.values()))

STK = {}
rels = {}
for k, v in info.items():
    s = Stack(v["g"], v["Oms"][0])
    rels[k] = s.solve_ratio()
    STK[k] = s
dims = [STK[k].dim() for k in info]
check("H5 joining with the law on a line closes (Jacobi solvable) with dims 14, 52, 78, 133, 248 = G2, F4, E6, E7, E8",
      all(r < 1e-9 for r in rels.values()) and dims == [14, 52, 78, 133, 248],
      ", ".join(f"{info[k]['target']} {d} (miss {rels[k]:.0e})" for k, d in zip(info, dims)))
worst = {k: STK[k].worst_jacobi() for k in info}
check("H6 full Jacobi on random triples of each stacked algebra, 248-dim E8 included",
      max(worst.values()) < 1e-9, ", ".join(f"{info[k]['target']} {w:.0e}" for k, w in worst.items()))


def character(s):
    """Invariant form B = tr_g + c1 tr_sl2 + c2 (Om x eps), constants from invariance; count signs."""
    g, n = s.g, s.g.shape[1]
    # c2 and c1 from invariance B([x,y],z) = B(x,[y,z]) with x, y in V x W
    def B(x, y, c1, c2):
        return np.trace(x[0] @ y[0]) + c1 * np.trace(x[1] @ y[1]) + c2 * np.einsum("ij,ik,jl,kl->", s.Om, x[2], y[2], s.ep)
    # solve on several samples: [g part + c1 sl2 part] = c2 * VxW part
    rows, rhs = [], []
    for _ in range(4):
        x, y = s.rand("v"), s.rand("v"); z = s.rand("gs")
        xy = s.br(x, y); yz = s.br(y, z)
        a0 = np.trace(xy[0] @ z[0]); a1 = np.trace(xy[1] @ z[1])
        b2 = np.einsum("ij,ik,jl,kl->", s.Om, x[2], yz[2], s.ep)
        rows.append([a1, -b2]); rhs.append(-a0)
    c1, c2 = np.linalg.lstsq(np.array(rows), np.array(rhs), rcond=None)[0]
    basis = [(A, np.zeros((2, 2)), np.zeros((n, 2))) for A in g] + \
            [(np.zeros((n, n)), S, np.zeros((n, 2))) for S in s.h] + \
            [(np.zeros((n, n)), np.zeros((2, 2)), np.outer(np.eye(n)[i], np.eye(2)[j])) for i in range(n) for j in range(2)]
    Gm = np.zeros((len(basis), len(basis)))
    ng = len(g)
    Gm[:ng, :ng] = np.einsum("aij,bji->ab", g, g)
    Gm[ng:ng + 3, ng:ng + 3] = c1 * np.einsum("aij,bji->ab", s.h, s.h)
    Gm[ng + 3:, ng + 3:] = c2 * np.kron(s.Om, s.ep)
    ev = np.linalg.eigvalsh((Gm + Gm.T) / 2)
    # check invariance on a fresh triple
    x, y, z = s.rand(), s.rand(), s.rand()
    inv = B(s.br(x, y), z, c1, c2) - B(x, s.br(y, z), c1, c2)
    return int((ev > 1e-9 * abs(ev).max()).sum()), int((ev < -1e-9 * abs(ev).max()).sum()), abs(inv)


CH = {k: character(STK[k]) for k in info}
want_ch = [2, 4, 2, -5, -24]
check("H7 each invariant form is nondegenerate and counts noncompact minus compact = 2, 4, 2, -5, -24: "
      "G2(2), F4(4), E6(2), E7(-5), E8(-24), the quaternionic real forms; E8(-24) has 112 noncompact, 136 compact",
      [p - q for p, q, _ in CH.values()] == want_ch and all(p + q == STK[k].dim() and i < 1e-9 for k, (p, q, i) in CH.items()),
      ", ".join(f"{info[k]['target']}: {p} - {q} (invariance miss {i:.0e})" for k, (p, q, i) in CH.items()))


# ---------- H8: control, binary quintics ----------
def binary(deg):
    """The law on the line (fields 1, x, x^2) acting on polynomials of degree <= deg, weight deg/2."""
    def act(field):
        M = np.zeros((deg + 1, deg + 1))
        for j in range(deg + 1):           # basis x^j
            # rho(X) x^j = X (x^j)' - (deg/2) X' x^j
            if field == 0:                  # X = 1
                if j > 0: M[j - 1, j] += j
            elif field == 1:                # X = x
                M[j, j] += j - deg / 2
            else:                           # X = x^2
                if j + 1 <= deg: M[j + 1, j] += j - deg
        return M
    return np.array([act(f) for f in range(3)])


ok_cubic, ok_quintic = None, None
for deg in (3, 5):
    g = binary(deg)
    Oms = symplectic_form(g)
    s = Stack(g, Oms[0])
    r = s.solve_ratio()
    if deg == 3:
        ok_cubic = (r, s.dim())
    else:
        ok_quintic = (r, s.dim())
check("H8 control: binary cubics stack to G2 (14) but binary quintics have no Jacobi solution: the closure is not automatic",
      ok_cubic[0] < 1e-9 and ok_cubic[1] == 14 and ok_quintic[0] > 1e-3,
      f"cubic miss {ok_cubic[0]:.0e}, quintic best miss {ok_quintic[0]:.2f}")

print(f"\n{sum(results)} of {len(results)} checks pass")
