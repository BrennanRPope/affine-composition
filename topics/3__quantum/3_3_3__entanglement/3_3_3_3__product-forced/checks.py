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

# ===============================================================================================================
P()
P("ROUND 2 (Dec 3): can the two readings, R3 and linearity, be derived?")
P()
P("T8. R3 from local frames. A re-zero of cell A's frame is a turn at A (axiom 6); the frame is A's own (axiom 2), so")
P("    it can't change B's value: f(u) g(b) f(u)^-1 = g(b). Which joints pass, and which re-zeros does it take?")
# (a) the joints of T1, where order between the cells matters, against the product
def rezero_move(f, g, trials=60):
    worst = 0.0
    for _ in range(trials):
        u = rand_inv(2); b = rng.normal(size=(2, 2))
        worst = max(worst, np.abs(f(u) @ g(b) @ np.linalg.inv(f(u)) - g(b)).max())
    return worst
moves = []
for t in range(100):
    S = rand_inv(4); Si = np.linalg.inv(S)
    if t % 4 == 0: S = np.eye(4); Si = S
    moves.append(rezero_move(lambda a: np.kron(a, I), lambda b, S=S, Si=Si: S @ np.kron(b, I) @ Si, 10))
prod_move = rezero_move(lambda a: np.kron(a, I), lambda b: np.kron(I, b))
check("every joint where order between the cells matters lets a re-zero at A move B's value; the product never does",
      min(moves) > 0.1 and prod_move < 1e-12,
      f"over T1's 100 placements a re-zero at A moves B's value by at least {min(moves):.2f} (median {np.median(moves):.2f}); "
      f"in the product by at most {prod_move:.0e}. (Lean: ProductForced.rezero_invisible_iff)")
# (b) which re-zeros: a 2 x 2 complex cell (real size 8). Clock = phases e^{i th}; rulers = turns of SU(2); frame = both.
def su2():
    q = rng.normal(size=4); q /= np.linalg.norm(q)
    return np.array([[q[0] + 1j * q[3], q[2] + 1j * q[1]], [-q[2] + 1j * q[1], q[0] - 1j * q[3]]])
clock = [creal(np.exp(1j * th) * np.eye(2)) for th in rng.uniform(0, 2 * np.pi, 20)]
rulers = [creal(su2()) for _ in range(40)]
frame = [creal(np.exp(1j * th) * su2()) for th in rng.uniform(0, 2 * np.pi, 60)]
sp = [span_dim(clock), span_dim(rulers), span_dim(frame)]
# room left for B inside 16 x 16 real matrices once B can't see A's re-zeros: the commutant of each family
room = [len(commutant([np.kron(x, np.eye(4)) for x in fam[:12]], 16)) for fam in (clock, rulers, frame)]
roomA = len(commutant([np.kron(x, np.eye(4)) for x in M2C], 16))
check("re-zeros span the whole 2 x 2 complex cell only when the frame is a clock and rulers together; then B's room is "
      "exactly what commutes with all of A, which is R3",
      sp == [2, 4, 8] and room[2] == roomA and room[0] > room[2],
      f"real span of the re-zeros: clock alone {sp[0]}, rulers alone {sp[1]}, clock and rulers {sp[2]} (of 8). Room for B in "
      f"16 x 16 real matrices: {room[0]} if B need only ignore the clock, {room[1]} for the rulers, {room[2]} for the whole "
      f"frame, the same as the room that commutes with every value of A ({roomA}). (Lean: ProductForced.order_free_from_frames)")
curves["t8_moves"] = np.array(moves); curves["t8_span"] = np.array(sp); curves["t8_room"] = np.array(room + [roomA])

P()
P("T9. Linearity: does keeping the dial do it?")
# the product's placement f(a) = a (x) I works on every dial; the det map and the log map are tied to one dial
dials = [0.0, 0.3, 0.7, 1.5, -2.0]
def carry_err(F, kk, trials=50):
    e = 0.0
    for _ in range(trials):
        a, b = 0.3 * rng.normal(size=(2, 2)), 0.3 * rng.normal(size=(2, 2))
        Fa, Fb = F(a), F(b)
        e = max(e, np.abs(F(op(a, b, kk)) - (Fa + Fb + kk * Fa @ Fb)).max())
    return e
emb = lambda a: np.kron(a, I)
emb_err = [carry_err(emb, kk) for kk in dials]
# det map tied to dial 0.7, as a 1 x 1 matrix
detm = lambda a: np.array([[(np.linalg.det(np.eye(2) + 0.7 * a) - 1) / 0.7]])
det_err = [carry_err(detm, kk) for kk in dials]
# keeps everything: f(a) = a (+) det part, slope map m -> diag(m, det m). Carries dial 0.7, keeps every value, wall to wall.
def keep(a, kk=0.7):
    return np.block([[a, np.zeros((2, 1))], [np.zeros((1, 2)), np.array([[(np.linalg.det(np.eye(2) + kk * a) - 1) / kk]])]])
keep_err = [carry_err(keep, kk) for kk in dials]
wall = keep(-np.eye(2) / 0.7)
keep_wall = np.abs(wall + np.eye(3) / 0.7).max()
a, b = rng.normal(size=(2, 2)), rng.normal(size=(2, 2))
keep_add = np.abs(keep(a + b) - keep(a) - keep(b)).max()
keep_size = span_dim([keep(rng.normal(size=(2, 2))) for _ in range(20)])
# the log map straightens the curved dial into the flat one: on numbers, L(a) = ln(1 + k a)/k turns o_k into +
L = lambda x: np.log1p(0.7 * x) / 0.7
xs = rng.uniform(-0.5, 2, (200, 2))
log_flat = max(abs(L(x + y + 0.7 * x * y) - L(x) - L(y)) for x, y in xs)
log_keep = np.median([abs(L(x + y + 0.7 * x * y) - (L(x) + L(y) + 0.7 * L(x) * L(y))) for x, y in xs])
check("the product's placement carries the operation on every dial; the det map, a map that keeps every value, and the "
      "log map are each tied to one dial, so keeping the dial on both sides is not enough, but not depending on it is",
      max(emb_err) < 1e-12 and det_err[2] < 1e-12 and min(det_err[:2] + det_err[3:]) > 1e-3 and keep_err[2] < 1e-12
      and min(keep_err[:2] + keep_err[3:]) > 1e-3 and keep_wall < 1e-12 and keep_add > 0.1 and log_flat < 1e-12
      and log_keep > 0.05,
      f"max error over dials {dials}: product {max(emb_err):.0e}; det map {det_err[2]:.0e} at 0.7 but at least "
      f"{min(det_err[:2] + det_err[3:]):.2f} elsewhere; a o b -> diag(a, det part): {keep_err[2]:.0e} at 0.7, wall to wall "
      f"({keep_wall:.0e}), keeps every value, yet adds wrongly by {keep_add:.2f} and spans {keep_size} > 4; the log map "
      f"turns o_0.7 into plain adding ({log_flat:.0e}), the flat dial, and misses o_0.7 by {log_keep:.2f}. "
      f"(Lean: ProductForced.additive_of_flat_dial, carries_every_dial)")
curves["t9_dials"] = np.array(dials); curves["t9_emb"] = np.array(emb_err); curves["t9_det"] = np.array(det_err)
curves["t9_keep"] = np.array(keep_err)

P()
P("ROUND 3 (Dec 3): does local k, a dial being units, make the joint blind to the dial?")
P()
P("T10. Units: if a dial is only units, can the joint still see it?")
# A dial is units (C03). Read "no unit" as: halving a cell's values halves their place in the joint, f(h a) = h f(a).
# Test every placement above, plus a ray map that scales right along every ray but bends between rays.
def unit_err(F, trials=50, lam=0.5):
    e = 0.0
    for _ in range(trials):
        a = 0.3 * rng.normal(size=(2, 2))
        e = max(e, np.abs(F(lam * a) - lam * F(a)).max())
    return e
ray = lambda a: np.kron(a + 0.3 * (a @ a) / (np.linalg.norm(a) + 1e-300), I)
maps = [("product a -> a (x) 1", emb, None), ("det map, dial 0.7", detm, 0.7), ("keeps every value, dial 0.7", keep, 0.7),
        ("ray map: scales right, bends between rays", ray, None)]
t10 = []
for name, F, kk in maps:
    ue = unit_err(F)
    de = min(carry_err(F, d) for d in [0.3, 0.7, 1.5, -2.0])
    t10.append((name, ue, de))
    P(f"  {name:45s} units error {ue:8.1e}   best dial error {de:8.1e}")
logu = max(abs(L(0.5 * x) - 0.5 * L(x)) for x in xs[:, 0])
P(f"  {'log map (numbers), dial 0.7 -> flat':45s} units error {logu:8.1e}")
# Local k alone: a rule written on each dial k as f_k(a) = phi(k a)/k treats every unit alike, f_{k/l}(l a) = l f_k(a).
# The det family, the keep family and the log family are all of this kind, so unit changes on their own rule nothing out.
def cov_err(Fk, k0=0.7, lam=0.5, trials=50):
    e = 0.0
    for _ in range(trials):
        a = 0.3 * rng.normal(size=(2, 2))
        e = max(e, np.abs(Fk(k0 / lam, lam * a) - lam * Fk(k0, a)).max())
    return e
det_k = lambda kk, a: np.array([[(np.linalg.det(np.eye(2) + kk * a) - 1) / kk]])
keep_k = lambda kk, a: keep(a, kk)
log_k = lambda kk, a: np.array([[np.log(abs(np.linalg.det(np.eye(2) + kk * a))) / kk]])
cov = [cov_err(det_k), cov_err(keep_k), cov_err(log_k)]
P(f"  local k alone (the rule may be rewritten on each dial): det {cov[0]:.0e}, keep {cov[1]:.0e}, log {cov[2]:.0e}: "
  "all treat every unit alike")
check("local k alone does not settle it: the det, keep and log families, rewritten on each dial, treat every change of "
      "units alike and are still not the product",
      max(cov) < 1e-12 and keep_add > 0.1,
      f"unit-change errors {cov[0]:.0e}, {cov[1]:.0e}, {cov[2]:.0e}; the keep map still adds wrongly by {keep_add:.2f}")
# Units turn one dial into all of them: a placement that commutes with halving and carries dial k carries dial k/2^n too.
half_dials = [0.7 / 2 ** n for n in range(6)]
emb_half = max(carry_err(emb, d) for d in half_dials)
check("asked of the values themselves (one rule on every dial, so halving a value halves its place), only the "
      "product's placement passes both tests: the det, keep and log maps fail the halving test, and the ray map, which "
      "halves correctly, carries no dial",
      t10[0][1] < 1e-12 and t10[0][2] < 1e-12 and min(t10[1][1], t10[2][1]) > 1e-3 and logu > 1e-3
      and t10[3][1] < 1e-12 and t10[3][2] > 1e-2 and emb_half < 1e-12,
      "; ".join(f"{n}: units {u:.0e}, dial {d:.0e}" for n, u, d in t10) + f"; log map units {logu:.2f}. "
      "(Lean: ProductForced.additive_of_units)")
curves["t10_unit"] = np.array([u for _, u, _ in t10]); curves["t10_dial"] = np.array([d for _, _, d in t10])
curves["t10_log_unit"] = np.array([logu])

P()
P("T11. The proof's walk: a to b along the operation, and its halfway point")
# For a, b and dial k, solve a o_k c = b, c = (1 + k a)^-1 (b - a); then a o_k (c/2) = (a + b)/2 for every matrix pair.
kk = 0.7
walk = 0.0; nsing = 0
for _ in range(2000):
    a, b = rng.normal(size=(2, 2)), rng.normal(size=(2, 2))
    m = np.eye(2) + kk * a
    if abs(np.linalg.det(m)) < 1e-9: nsing += 1; continue
    c = np.linalg.solve(m, b - a)
    walk = max(walk, np.abs(op(a, c, kk) - b).max(), np.abs(op(a, c / 2, kk) - (a + b) / 2).max())
# When 1 + k a can't be inverted, shift by a number s: (a + s) + (b - s), each pair then walkable. Find s for a bad a.
abad = -np.eye(2) / kk + np.array([[0.0, 1.0], [0.0, 0.0]])
bad = abs(np.linalg.det(np.eye(2) + kk * abad))
ok_s = None
for s in np.linspace(0.1, 3, 30):
    dets = [np.linalg.det(np.eye(2) + kk * (abad + s * np.eye(2))), 1 + kk * s, 1 - kk * s]
    if min(abs(d) for d in dets) > 1e-3: ok_s = s; break
check("the walk lands exactly, its halfway point is (a + b)/2 for every pair tried, and a pair where 1 + k a can't be "
      "inverted is reached by a shift, so units plus one dial give adding on every pair of a finite cell",
      walk < 1e-10 and nsing == 0 and bad < 1e-12 and ok_s is not None,
      f"largest miss {walk:.0e} over 2000 random pairs ({nsing} needed a shift); for a = -1/k + a nilpotent part, "
      f"det(1 + k a) = {bad:.0e}, and the shift s = {ok_s:.1f} makes every step invertible")

P()
P("ROUND 4 (Dec 3): can the halving rule be derived from the operation and the axioms?")
P()
P("T12. Maps that carry the operation, tried against what the axioms ask of a joint")
# Carrying the operation on dial k means the slope map M(m), with f(a) = (M(1 + k a) - 1)/k, is multiplicative and
# sends 1 to 1. Tests the axioms can ask of it: numbers stay numbers (a turn z and a size r of the cell are the same
# turn and size in the joint: sync, C82, and the frame's rulers), the joint keeps every value (no two slopes land on
# one, walls included), and halving. One more, not an axiom: values pass smoothly through the wall.
def phase(z): return 0.0 if abs(z) < 1e-300 else z / abs(z)
def bd(x, y): return ds(x, y)
I2c = np.eye(2, dtype=complex)
cat = [
    ("product m (x) 1", lambda m: np.kron(m, I2c)),
    ("det", lambda m: np.array([[np.linalg.det(m)]])),
    ("keep: m beside det m", lambda m: bd(m, np.array([[np.linalg.det(m)]]))),
    ("m (x) m", lambda m: np.kron(m, m)),
    ("m beside its mirror conj m", lambda m: bd(m, m.conj())),
    ("m |det m|^1/2", lambda m: m * abs(np.linalg.det(m)) ** 0.5),
    ("m beside m |det m|^1/2", lambda m: bd(m, m * abs(np.linalg.det(m)) ** 0.5)),
    ("m beside conj m . phase(det m)", lambda m: bd(m, m.conj() * phase(np.linalg.det(m)))),
]
def rc2(): return rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
kk = 0.7
rows4 = []
for name, M in cat:
    N = M(I2c).shape[0]; IJ = np.eye(N)
    mul = max(np.abs(M(a @ b) - M(a) @ M(b)).max() for a, b in [(rc2(), rc2()) for _ in range(40)])
    one = np.abs(M(I2c) - IJ).max()
    turn = max(np.abs(M(z * I2c) - z * IJ).max() for z in np.exp(1j * rng.uniform(0, 2 * np.pi, 30)))
    size = max(np.abs(M(r * I2c) - r * IJ).max() for r in rng.uniform(0.1, 4, 30))
    m3 = rc2()
    S = [np.diag([1, 0]).astype(complex), np.diag([0, 1]).astype(complex), np.diag([2, 0]).astype(complex),
         np.array([[0, 1], [0, 0]], complex), np.zeros((2, 2), complex), m3, -m3, 1j * m3,
         np.diag([np.linalg.det(m3), 1])]
    coll = sum(np.abs(M(S[i]) - M(S[j])).max() < 1e-9 for i in range(len(S)) for j in range(i + 1, len(S)))
    w0 = np.diag([1, 0]).astype(complex)
    jump = max(np.abs(M(np.diag([1, 1e-12 * np.exp(1j * ph)])) - M(w0)).max() for ph in np.linspace(0, 6, 7))
    f = lambda a: (M(I2c + kk * a) - IJ) / kk
    half = max(np.abs(f(a / 2) - f(a) / 2).max() for a in [0.4 * rc2() for _ in range(40)])
    ok_num = turn < 1e-9 and size < 1e-9
    rows4.append((name, mul, one, ok_num, coll, jump, half))
    P(f"  {name:32s} carries {max(mul, one):.0e}  numbers {'keep' if ok_num else 'move'}  "
      f"collisions {coll}  jump at wall {jump:.0e}  halving miss {half:.0e}")
curves["t12_grid"] = np.array([[r[3], r[4] == 0, r[5] < 1e-3, r[6] < 1e-9] for r in rows4], dtype=float)
carry_all = all(max(r[1], r[2]) < 1e-9 for r in rows4)
pass3 = [r[0] for r in rows4 if r[3] and r[4] == 0]
cex = [r for r in rows4 if r[3] and r[4] == 0 and r[6] > 1e-3]
check("every map tried carries the operation; holding numbers as numbers and keeping every value leaves two, the "
      "product and one that doesn't halve, so the operation and the axioms do not force the halving rule",
      carry_all and len(pass3) == 2 and len(cex) == 1 and "product m (x) 1" in pass3,
      (f"pass both tests: {', '.join(pass3)}; the second misses halving by {cex[0][6]:.1e}" if cex else "no gap found"))
smooth = [r[0] for r in rows4 if r[3] and r[4] == 0 and r[5] < 1e-3]
check("asking that values pass smoothly through the wall closes the gap: the map that slipped through jumps there, "
      "and the product alone passes every test and halves exactly",
      smooth == ["product m (x) 1"] and cex and cex[0][5] > 0.5 and rows4[0][6] < 1e-12,
      f"the gap map jumps by {cex[0][5]:.1f} at the wall when its value turns; the product halves to {rows4[0][6]:.0e}")

P()
P("T13. Why smoothness closes it: a smooth carried map is built from known pieces, and only one passes")
# On invertible slopes a smooth map that carries the operation is a representation of GL_2(C) (Cartan: continuous
# means smooth). Numbers staying numbers makes the scalars act as z, so the pieces split cleanly (sl_2(C) is
# semisimple). Each piece is V_lam (x) conj V_mu (x) |det|^c: lam = (l1 >= l2) any integers (holomorphic, det powers
# allowed), mu = (m1 >= 0, 0) after moving conj det into |det| and det, c real. A number z acts as
# z^|lam| conj(z)^m1 |z|^(2c), so numbers staying numbers needs |lam| - m1 = 1 and |lam| + m1 + 2c = 1, c = -m1.
# Near the wall, at slope diag(1, t) with t = r e^(i phi), a piece's entries go as r^(w + v + 2c) e^(i (w - v) phi)
# for weights w in [l2, l1] and v in [0, m1]; passing smoothly needs every power positive, or zero with w = v.
keep_num = []; smooth4 = []
for l1 in range(-6, 7):
    for l2 in range(-6, l1 + 1):
        for m1 in range(0, 7):
            if l1 + l2 - m1 != 1: continue
            c = -m1
            keep_num.append((l1, l2, m1))
            ok = all((w + v + 2 * c > 0) or (w + v + 2 * c == 0 and w == v)
                     for w in range(l2, l1 + 1) for v in range(0, m1 + 1))
            if ok: smooth4.append((l1, l2, m1))
check("of the pieces up to weight 6 that keep numbers as numbers, only lam = (1, 0) with no conjugate part reaches "
      "the wall smoothly: the plain cell, so a smooth carried map is copies of it and halves (known math: "
      "the finite-dimensional representations of GL_n(C); argued for 2 x 2 cells, not in Lean)",
      smooth4 == [(1, 0, 0)] and (1, 1, 1) in keep_num,
      f"{len(keep_num)} pieces keep numbers as numbers, among them the gap map's conjugate piece lam = (1, 1), "
      f"mu = (1, 0); smooth at the wall: {smooth4}")

P()
P("ALL PASS" if ok_all else "SOME FAIL")
import os
here = os.path.dirname(os.path.abspath(__file__))
json.dump(res, open(os.path.join(here, "results.json"), "w"), indent=1, default=str)
np.savez(os.path.join(here, "curves.npz"), **curves)
