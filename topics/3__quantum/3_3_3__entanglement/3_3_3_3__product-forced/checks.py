"""3.3.3.3 checks: is the tensor product (flagged axiom 7) forced by the operation?
Pure numpy, a few seconds, fixed seed. Writes checks_output.txt-style lines to stdout, results.json and curves.npz.

Setting. Two cells with values in algebras A and B (real n x n matrices, quaternions, complex numbers). A joint is any
algebra J with maps f: A -> J, g: B -> J. Four demands, each in the operation's own words:
  R1 each cell's operation carries into the joint: f(a o b) = f(a) o f(b), f real-linear (so f multiplies);
  R2 a cell's wall stays a wall: f(-1/k) o x = f(-1/k) for every joint value x (C04 in the joint);
  R3 no fact of order between cells: f(a) o g(b) = g(b) o f(a) (no shared clock, axiom 2);
  R4 the joint is made of the two cells: J is spanned by products f(a) g(b).
Question: do R1 to R4 force J = A (x) B, the real tensor product of axiom 7?"""
import json
import numpy as np

rng = np.random.default_rng(20261203)
out = []; P = lambda s='': (out.append(s), print(s))
ok_all = True; res = {}; curves = {}

def check(name, ok, detail):
    global ok_all
    ok_all &= bool(ok)
    P(f"  {'PASS' if ok else 'FAIL'}: {name}")
    P(f"        {detail}")
    res[name] = {"pass": bool(ok), "detail": detail}

def op(a, b, k): return a + b + k * a @ b
def basis(n):
    E = []
    for i in range(n):
        for j in range(n):
            e = np.zeros((n, n)); e[i, j] = 1; E.append(e)
    return E
def span_dim(mats, tol=1e-8):
    M = np.array([m.ravel() for m in mats])
    return int(np.linalg.matrix_rank(M, tol=tol))
def rand_inv(n):
    while True:
        S = rng.normal(size=(n, n))
        if abs(np.linalg.det(S)) > 0.3: return S
def commutant(mats, N):
    """Basis of all N x N real matrices X with X M = M X for every M in mats."""
    rows = []
    for M in mats:
        rows.append(np.kron(np.eye(N), M.T) - np.kron(M, np.eye(N)))   # vec(MX - XM), row-major vec
    L = np.vstack(rows)
    _, s, Vt = np.linalg.svd(L)
    null = Vt[np.sum(s > 1e-9):]
    return [v.reshape(N, N) for v in null]

k = 0.7
# ---------------------------------------------------------------------------------------------------------------
P("T1. Rule it out first: drop R3 (let order between cells matter). Is the joint still forced?")
# Two unital embeddings of M_2(R) into M_4(R): f(a) = a (x) I, g(b) = S (b (x) I) S^-1 with S random.
n = 2; I = np.eye(n); E2 = basis(2)
dims, gaps, tens_err = [], [], []
for t in range(400):
    S = rand_inv(4); Si = np.linalg.inv(S)
    if t % 4 == 0: S = np.eye(4); Si = S            # sometimes g lands on f's own copy
    f = lambda a: np.kron(a, I); g = lambda b: S @ np.kron(b, I) @ Si
    dims.append(span_dim([f(a) @ g(b) for a in E2 for b in E2]))
    a, b, a2, b2 = (rng.normal(size=(2, 2)) for _ in range(4))
    gaps.append(np.abs(op(f(a), g(b), k) - op(g(b), f(a), k)).max())
    tens_err.append(np.abs(f(a) @ g(b) @ f(a2) @ g(b2) - f(a @ a2) @ g(b @ b2)).max())
d_set = sorted(set(dims))
check("without R3 nothing is forced: the joint's size wanders and products don't multiply like a product",
      d_set[0] == 4 and d_set[-1] == 16 and np.median(gaps) > 0.1 and np.median(tens_err) > 0.1,
      f"span of f(a)g(b) over 400 embeddings: sizes {d_set} (4 when g lands on f's copy, 16 = 4 x 4 otherwise); "
      f"median order gap |f(a)o g(b) - g(b)o f(a)| = {np.median(gaps):.2f}; median |f(a)g(b)f(a')g(b') - f(aa')g(bb')| = "
      f"{np.median(tens_err):.2f}")
curves["t1_dims"] = np.array(dims); curves["t1_gaps"] = np.array(gaps)

# ---------------------------------------------------------------------------------------------------------------
P()
P("T1b. Rule it out: drop the adding part of R1 (keep only 'the operation carries over').")
# f(a) = (det(1 + k a) - 1)/k sends a 2 x 2 cell to plain numbers. Its slope map is m -> det m, which multiplies, so f
# carries the operation; numbers commute with everything, so R3 holds. But f doesn't add, and the joint is not a product.
fdet = lambda a: (np.linalg.det(np.eye(2) + k * a) - 1) / k
carry, adds = [], []
for _ in range(200):
    a, b = rng.normal(size=(2, 2)), rng.normal(size=(2, 2))
    carry.append(abs(fdet(op(a, b, k)) - (fdet(a) + fdet(b) + k * fdet(a) * fdet(b))))
    adds.append(abs(fdet(a + b) - fdet(a) - fdet(b)))
check("a map that carries the operation but doesn't add slips past R3 and makes no product",
      max(carry) < 1e-9 and np.median(adds) > 0.1,
      f"f(a) = (det(1 + ka) - 1)/k: |f(a o b) - f(a) o f(b)| <= {max(carry):.0e} over 200 pairs, yet median "
      f"|f(a + b) - f(a) - f(b)| = {np.median(adds):.2f}; its joint with any second cell is the second cell itself, size 4, "
      f"not 16. So R1 needs adding (linearity), the same piece 4.4.29.32.1 found borrowed (C105)")

# ---------------------------------------------------------------------------------------------------------------
P()
P("T2. Drop R2 (let a cell's wall absorb only its own cell): the side-by-side joint passes R1, R3 and R4's cousin.")
# J = A (+) B, f(a) = (a, 0), g(b) = (0, b). Images commute (their products vanish): the cells never meet.
def ds(x, y): Z = np.zeros((x.shape[0], y.shape[1])); return np.block([[x, np.zeros((x.shape[0], y.shape[0]))], [np.zeros((y.shape[0], x.shape[0])), y]])
a, b = rng.normal(size=(2, 2)), rng.normal(size=(3, 3))
fa, gb = ds(a, np.zeros((3, 3))), ds(np.zeros((2, 2)), b)
cross = np.abs(fa @ gb).max()
wallA = ds(-np.eye(2) / k, np.zeros((3, 3)))          # A's wall, -1/k, carried into the sum
x = rng.normal(size=(5, 5))
wall_err_sum = np.abs(op(wallA, x, k) - wallA).max()
# the same test in the product: A's wall -I/k (x) I is the joint's wall
fa_t = np.kron(-np.eye(2) / k, np.eye(3)); xt = rng.normal(size=(6, 6))
wall_err_prod = np.abs(op(fa_t, xt, k) - fa_t).max()
check("the side-by-side joint has no cross term and its walls leak; R2 is what rules it out",
      cross == 0 and wall_err_sum > 0.1 and wall_err_prod < 1e-12,
      f"f(a) g(b) = {cross:.0f} (no k.ab term: the cells never meet); A's wall o x - A's wall = {wall_err_sum:.2f} in the "
      f"sum (it absorbs only A), {wall_err_prod:.1e} in the product; size 2^2 + 3^2 = 13 against 2^2 x 3^2 = 36")
# R2 is exactly unitality: (-f(1)/k) o x = -f(1)/k for all x  <=>  x = f(1) x  <=>  f(1) = 1_J.

# ---------------------------------------------------------------------------------------------------------------
P()
P("T3. All four demands, matrix cells: is the joint forced? (double centraliser test)")
# Put one cell inside a bigger joint any way at all: f(a) = S (a (x) I_m) S^-1, S random. R3 says the other cell lives in
# f's commutant C. Compute C numerically, then test whether f(A) and C together are exactly A (x) C and fill J.
rows = []
okT3 = True
for (n, m) in [(2, 2), (2, 3), (3, 2), (3, 3), (2, 4)]:
    N = n * m
    for _ in range(5):
        S = rand_inv(N); Si = np.linalg.inv(S)
        fA = [S @ np.kron(e, np.eye(m)) @ Si for e in basis(n)]
        C = commutant(fA, N)
        prods = [x @ c for x in fA for c in C]
        full = span_dim(prods)
        # C is itself a full matrix algebra of size m: closed under products, unit inside, centre of size 1
        Cc = commutant(C + fA, N)
        okT3 &= (len(C) == m * m and full == N * N and len(Cc) == 1)
    rows.append((n, m, len(C), full, len(Cc)))
    P(f"        cells of size {n} and {m}: the other cell's room (commutant) has size {len(C)} = {m}^2; f(A) times it spans "
      f"{full} = {N}^2 = all of J; centre of J: {len(Cc)}")
check("for matrix cells R1 to R4 force the joint to be the tensor product, dimension for dimension",
      okT3, "five sizes x five random placements; this is the double centraliser theorem (Wedderburn; known)")
res["T3_rows"] = rows

# Products multiply like a product (the defining law of A (x) B), checked on the last placement:
a, a2 = rng.normal(size=(n, n)), rng.normal(size=(n, n))
cw = rng.normal(size=len(C)); cw2 = rng.normal(size=len(C))
c = sum(w * x for w, x in zip(cw, C)); c2 = sum(w * x for w, x in zip(cw2, C))
fa = S @ np.kron(a, np.eye(m)) @ Si; fa2 = S @ np.kron(a2, np.eye(m)) @ Si
fa_a2 = S @ np.kron(a @ a2, np.eye(m)) @ Si
mult_err = np.abs((fa @ c) @ (fa2 @ c2) - fa_a2 @ (c @ c2)).max()
lift_err = np.abs((np.eye(N) + k * fa) @ (np.eye(N) + k * c) - (np.eye(N) + k * op(fa, c, k))).max()
check("the joint's products obey (a.c)(a'.c') = (aa').(cc'), and the lift joins them: (1 + k f a)(1 + k c) = 1 + k (f a o c)",
      mult_err < 1e-9 * max(1, np.abs(fa_a2 @ c @ c2).max()) and lift_err < 1e-9,
      f"errors {mult_err:.1e}, {lift_err:.1e} (Lean: ProductForced.joint_mul, joint_lift)")

# ---------------------------------------------------------------------------------------------------------------
P()
P("T4. Quaternion cells: the real product H (x) H is forced too (it is all 4 x 4 real matrices)")
def qL(q):  # left multiplication by q = (w, x, y, z) as a 4x4 real matrix
    w, x, y, z = q
    return np.array([[w, -x, -y, -z], [x, w, -z, y], [y, z, w, -x], [z, -y, x, w]])
def qR(q):  # right multiplication
    w, x, y, z = q
    return np.array([[w, -x, -y, -z], [x, w, z, -y], [y, -z, w, x], [z, y, -x, w]])
Hb = [np.eye(4)[i] for i in range(4)]
Lq = [qL(h) for h in Hb]; Rq = [qR(h) for h in Hb]
comm = max(np.abs(L @ R - R @ L).max() for L in Lq for R in Rq)
dimHH = span_dim([L @ R for L in Lq for R in Rq])
centre = len(commutant(Lq + Rq, 4))
check("H (x) H = all 4 x 4 real matrices, centre 1: simple, so any joint obeying R1 to R4 is the whole product",
      comm < 1e-12 and dimHH == 16 and centre == 1,
      f"left and right quaternion turns commute ({comm:.0e}); together they span {dimHH} = 16; centre size {centre}. "
      f"So C82's reason for ruling quaternions out (a pair's centre is only the reals) survives with axiom 7 derived")

# ---------------------------------------------------------------------------------------------------------------
P()
P("T5. Complex cells: the one place R1 to R4 leave a choice")
J2 = np.array([[0., -1], [1, 0]])                      # i as a real 2 x 2 matrix
iA, iB = np.kron(J2, np.eye(2)), np.kron(np.eye(2), J2) # i at A and i at B in C (x)_R C (real 4 x 4)
CC = [np.kron(x, y) for x in (np.eye(2), J2) for y in (np.eye(2), J2)]
dimCC = span_dim(CC)
centreCC = span_dim([x for x in CC if all(np.abs(x @ y - y @ x).max() < 1e-12 for y in CC)])
ep = (np.eye(4) - iA @ iB) / 2; em = (np.eye(4) + iA @ iB) / 2
idem = max(np.abs(ep @ ep - ep).max(), np.abs(em @ em - em).max(), np.abs(ep @ em).max(), np.abs(ep + em - np.eye(4)).max())
same = np.abs(iA @ ep - iB @ ep).max(); opp = np.abs(iA @ em + iB @ em).max()
check("C (x)_R C splits into two halves: on one the two quarter turns are the same, on the other opposite",
      dimCC == 4 and centreCC == 4 and idem < 1e-12 and same < 1e-12 and opp < 1e-12,
      f"size {dimCC}, centre {centreCC} (not simple); e+ = (1 - iA iB)/2 and e- = (1 + iA iB)/2 are idempotents adding to 1 "
      f"(error {idem:.0e}); iA = iB on e+ ({same:.0e}), iA = -iB on e- ({opp:.0e}). (Lean: ProductForced.split_*)")
# Two-qubit size: M2(C) (x)_R M2(C) as real matrices
def creal(Z):  # complex n x n -> real 2n x 2n
    return np.block([[Z.real, -Z.imag], [Z.imag, Z.real]])
def cbasis(n):
    out_ = []
    for e in basis(n): out_ += [creal(e.astype(complex)), creal(1j * e)]
    return out_
M2C = cbasis(2)                                          # real dim 8, as 4x4 real matrices
QQ = [np.kron(x, y) for x in M2C for y in M2C]
dimQQ = span_dim(QQ)
iA4, iB4 = np.kron(creal(1j * np.eye(2)), np.eye(4)), np.kron(np.eye(4), creal(1j * np.eye(2)))
ep4 = (np.eye(16) - iA4 @ iB4) / 2
dim_half = span_dim([ep4 @ q @ ep4 for q in QQ])
check("two qubits: the real product of two M2(C) cells has real size 64 = two halves of 32; the half where the quarter "
      "turns agree is M4(C), quantum mechanics' complex tensor product",
      dimQQ == 64 and dim_half == 32,
      f"real size {dimQQ}; the agreeing half has real size {dim_half} = 2 x 4^2 (M4(C), the usual two-qubit algebra)")
curves["t5"] = np.array([dimCC, centreCC, dimQQ, dim_half])

# ---------------------------------------------------------------------------------------------------------------
P()
P("T6. Joining versus entangling: the lift's product joins, the operation's sum entangles")
def op_schmidt(M, d1, d2):
    R = M.reshape(d1, d2, d1, d2).transpose(0, 2, 1, 3).reshape(d1 * d1, d2 * d2)
    return np.linalg.matrix_rank(R, tol=1e-9)
sz = np.diag([1., -1]).astype(complex); I2 = np.eye(2)
joined = [np.kron(I2 + k * (rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))),
                  I2 + k * (rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))) for _ in range(40)]
ranks_joined = {op_schmidt(J, 2, 2) for J in joined}
span_joined = span_dim([np.concatenate([J.real.ravel(), J.imag.ravel()]).reshape(8, 4) for J in joined])
# entangling turn exp(-i t ZxZ) = cos t (1 x 1) - i sin t (Z x Z): a sum of two joined slopes
ts = np.linspace(0, np.pi / 2, 61)
plus = np.ones(4) / 2
conc = []
for t in ts:
    U = np.cos(t) * np.eye(4) - 1j * np.sin(t) * np.kron(sz, sz)
    psi = U @ plus; T = psi.reshape(2, 2)
    conc.append(2 * abs(T[0, 0] * T[1, 1] - T[0, 1] * T[1, 0]))
conc = np.array(conc)
# the thread is zero exactly when one of the two joined slopes has weight zero
check("every joined slope has operator Schmidt rank 1, they span the whole product (real size 32), and a turn ties a "
      "thread only when it is a sum of at least two joined slopes",
      ranks_joined == {1} and span_joined == 32 and conc[0] < 1e-12 and conc[-1] < 1e-12 and abs(conc[30] - 1) < 1e-12,
      f"ranks of 40 joined slopes {sorted(ranks_joined)}; their real span {span_joined} = all of M4(C); thread of "
      f"cos t (1x1) - i sin t (ZxZ) on |++>: {conc[0]:.0f} at t = 0, {conc[30]:.3f} at pi/4, {conc[-1]:.0e} at pi/2 (= |sin 2t|)")
curves["t6_t"] = ts; curves["t6_thread"] = conc

# ---------------------------------------------------------------------------------------------------------------
P()
P("T7. Rule it out: an infinite joint. (Known bound, not computed here.)")
P("        In infinitely many dimensions R3's commuting joint and the tensor product part ways: commuting-operator")
P("        correlations can't all be reached by tensor products (Tsirelson's problem, settled negatively by Ji, Natarajan,")
P("        Vidick, Wright and Yuen 2020, MIP* = RE). So the forcing above is a finite-size result.")

P()
P("ALL PASS" if ok_all else "SOME FAIL")
import os
here = os.path.dirname(os.path.abspath(__file__))
json.dump(res, open(os.path.join(here, "results.json"), "w"), indent=1, default=str)
np.savez(os.path.join(here, "curves.npz"), **curves)
