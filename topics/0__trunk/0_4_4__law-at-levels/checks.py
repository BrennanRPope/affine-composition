"""The law a o_k b = a + b + k*ab at more levels: matrices, a matrix dial, number systems, tensors.

Each check is one step of the journey in README.md. Light: numpy only, about a second.
  L1  matrices: associative, 0 is the identity, the lift I + kA turns the law into multiplication.
  L2  inverse: A^-1 under the law is -A(I + kA)^-1 (= -(I + kA)^-1 A); fails only on the wall.
  L3  order matters: A o B - B o A = k[A, B].
  L4  the wall is a set: det(I + kA) = 0, i.e. A has an eigenvalue -1/k. In 2x2 real matrices a turning
      path reaches -(2/k)I (lift -I) without touching it; the straight (scalar) path must cross it.
  L5  one scalar dial still rescales away: k(A o_k B) = (kA) o_1 (kB).
  L6  a matrix dial K: A o_K B = A + B + AKB is associative with lift I + KA. K -> QKP (P, Q invertible)
      gives the same law, so only rank(K) survives: the flat part {A : AK = 0} has size n(n - r).
  L7  if the law must keep the transpose (K symmetric), the map must be a congruence, and K's signature
      (p, q) survives (Sylvester). Checked: transpose is an anti-automorphism; congruence keeps (p, q).
  N1  the Cayley-Dickson ladder: the law is associative on reals, complex numbers and quaternions,
      only alternative on octonions, neither on sedenions; k rescales away on every rung.
  N3  the wall: up to octonions, |lift(a) lift(b)| = |lift(a)| |lift(b)|, so the wall is the one value
      -1/k. Sedenions have zero divisors: two values off the wall can compose onto it.
  N4  the three 2D systems: the wall (lifts that can't be undone) is a point (complex), two crossing lines,
      a light cone (split-complex), or one line (dual numbers).
  N5  the commutator of two lifts is k^2[A, B]; for turning generators that is the cross product, and a
      pure-quaternion product is -dot + cross in one go (Hamilton 1843).
 Round 2, the dial as a signature:
  G1  with dial K = diag(1,-1,-1,-1), the maps A -> PAP^T that keep the law are exactly the Lorentz group.
  G2  every signature (p, q) gives a lawful dial; the law alone picks none.
  G3  2x2 Hermitian values on each rung (real, complex, quaternion, octonion): det is a quadratic form with
      one time direction and 2, 3, 5, 9 space directions (spacetime dimensions 3, 4, 6, 10).
  G4  the scalar-dial law's wall on 2x2 Hermitian values is a light cone with its tip at the old wall -I/k.
  G5  SL(2,C) keeps the cone and covers the Lorentz group 2-to-1; turns keep the law's product, boosts don't.
  F1  a "fractional rung": scaling the quaternion cross term by t keeps the law associative only at t = +-1,
      and the bracket alone rescales t away. Commutativity lost is all or nothing.
 Round 3, the 1 -> 2 step as a dial s (numbers x + y eps with eps^2 = s):
  D1  associative and commutative for every s; the lift's norm multiplies; inverse -a conj(u)/N(u).
  D2  the wall is a point (s < 0), a line (s = 0), or a light cone through -1/k with slopes +-1/sqrt(s).
  D3  k and s are two separate dials, and each rescales to its sign: four laws in 2D.
  D4  slopes of lifts compose by (v1 + v2)/(1 + s v1 v2): Galileo at s = 0, Einstein at s = 1/c^2.
  D5  the s = +1 plane is the (t, z) slice of round 2's 2x2 Hermitian values.
  D6  a boost is the law on both sides, A o X o A^dag: it keeps the wall and moves 0 along the hyperboloid
      (1 + kt)^2 - k^2|x|^2 = 1, at distance 1/k from the cone's tip; a turn leaves 0 where it is.
 Round 4, can the law pick one time direction?
  E1  real readouts (a^2 + b^2 = 0 only if a = b = 0) pick s > 0: only the split-complex step is formally real.
  E2  the identity's side of the wall is convex (mixing stays there) only for s >= 0.
  E3  in 4D the identity's side is convex only for one time direction, (1, 3); (4,0) quaternions fail.
  E4  keeping values Hermitian forces the symmetrised (Jordan) product, which loses associativity.
  E5  the two-sided law (the boost) is Jordan's quadratic map: the gap is structural, in every signature.
  E6  local tomography (a joint system read from its parts) holds only for complex entries: n = 3.
  E7  the half turn is there for (1, 2) too, so it does not pick n.
  N2  quaternion values: a unit-quaternion lift turned by theta turns 3D directions by theta through
      conjugation; at theta = 2 pi the lift is -1 (value -2/k), at 4 pi it is +1 (value 0).
  S1  2x2 complex values: the lift exp(-i theta sigma_z/2) never touches the wall, turns sigma_x by theta,
      sits at -I (value -2I/k) at 2 pi, and back at I at 4 pi. Conjugation by a lift is an automorphism of
      the law, and L and -L act the same: the 2-to-1 is the law's own.
  S2  3x3 real values (vectors): the lift R(theta) is back at I at 2 pi. No half turn.
  T1  tensors: (I + kA) x (I + kB) = I + k[(A x I) o_k (I x B)], and the two parts commute.
  T2  the same turn on both sides, L x L, leaves the two-spin singlet alone for every L in SU(2), and the
      singlet is the only state that is left alone.
  T3  invariance plus a linear readout forces E(a, b) = -a.b = -cos(angle); CHSH 2 sqrt 2. A local hidden
      rotation (uniform angle, deterministic +-1) gives the straight line and CHSH 2.
  T4  joining by the tensor law never entangles: the lift of (A x I) o (I x B) has operator Schmidt rank 1.
      A joint value (sigma_z x sigma_z) does entangle.
"""
import json, numpy as np

rng = np.random.default_rng(18)
res, passed, total = {}, 0, 0


def check(name, ok, detail):
    global passed, total
    total += 1; passed += bool(ok)
    print(f"{'PASS' if ok else 'FAIL'} {name}: {detail}")
    res[name] = {"pass": bool(ok), "detail": detail}


def law(A, B, k):  return A + B + k * A @ B
def lawK(A, B, K): return A + B + A @ K @ B
def cmat(n): return rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
def expm_h(H, t):                    # exp(-i t H) for Hermitian H
    w, V = np.linalg.eigh(H); return V @ np.diag(np.exp(-1j * t * w)) @ V.conj().T

I2, I3 = np.eye(2), np.eye(3)
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1]).astype(complex)

# ---- L1-L3 --------------------------------------------------------------------------------------
worst = [0, 0, 0, 0, 0]
for _ in range(200):
    n = rng.integers(2, 5); k = rng.normal() + 1j * rng.normal(); A, B, C = cmat(n), cmat(n), cmat(n); I = np.eye(n)
    worst[0] = max(worst[0], np.abs(law(law(A, B, k), C, k) - law(A, law(B, C, k), k)).max())
    worst[1] = max(worst[1], np.abs((I + k * A) @ (I + k * B) - (I + k * law(A, B, k))).max())
    inv = -A @ np.linalg.inv(I + k * A)
    worst[2] = max(worst[2], np.abs(law(A, inv, k)).max(), np.abs(law(inv, A, k)).max(),
                   np.abs(inv + np.linalg.inv(I + k * A) @ A).max())
    worst[3] = max(worst[3], np.abs(law(A, B, k) - law(B, A, k) - k * (A @ B - B @ A)).max())
    worst[4] = max(worst[4], np.abs(k * law(A, B, k) - law(k * A, k * B, 1)).max())
check("L1 associative, identity 0, lift multiplies", worst[0] < 1e-9 and worst[1] < 1e-9,
      f"200 random complex 2x2-4x4, worst associator {worst[0]:.1e}, worst lift miss {worst[1]:.1e}")
check("L2 inverse -A(I+kA)^-1", worst[2] < 1e-8, f"worst A o A^-1 {worst[2]:.1e}")
check("L3 A o B - B o A = k[A,B]", worst[3] < 1e-9, f"worst miss {worst[3]:.1e}")

# ---- L4 the wall --------------------------------------------------------------------------------
k = 1.0
A = cmat(3); w = np.linalg.eigvals(A); Awall = A - (w[0] + 1 / k) * np.eye(3)   # shift one eigenvalue to -1/k
dwall = abs(np.linalg.det(np.eye(3) + k * Awall))
th = np.linspace(0, np.pi, 201)
rot = [np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]]) for t in th]
det_turn = np.array([np.linalg.det(R) for R in rot])                 # lift along the turning path
det_line = np.array([np.linalg.det((1 - 2 * s) * I2) for s in th / np.pi])  # lift (1-2s)I, straight path
end_val = (rot[-1] - I2) / k
check("L4 wall det(I+kA)=0; a turn goes round it", dwall < 1e-9 and det_turn.min() > 0.999 and det_line.min() < 1e-9
      and np.allclose(end_val, -2 / k * I2),
      f"eigenvalue -1/k gives det {dwall:.1e}; turning path min det {det_turn.min():.3f}, straight path min det "
      f"{det_line.min():.1e}; both end at value -(2/k)I")
check("L5 scalar k rescales away", worst[4] < 1e-9, f"worst miss {worst[4]:.1e}")

# ---- L6 matrix dial -----------------------------------------------------------------------------
n = 3; ok6 = True; flat = {}
for r in range(n + 1):
    K = np.diag([1.] * r + [0.] * (n - r)); P, Q = rng.normal(size=(n, n)), rng.normal(size=(n, n))
    K2 = Q @ K @ P                                 # same rank, scrambled
    A, B, C = rng.normal(size=(3, n, n))
    ok6 &= np.allclose(lawK(lawK(A, B, K2), C, K2), lawK(A, lawK(B, C, K2), K2))
    ok6 &= np.allclose((np.eye(n) + K2 @ A) @ (np.eye(n) + K2 @ B), np.eye(n) + K2 @ lawK(A, B, K2))
    # map phi(A) = P A Q carries the law with K2 onto the law with K (phi is invertible)
    phi = lambda X: P @ X @ Q
    ok6 &= np.allclose(phi(lawK(A, B, K2)), lawK(phi(A), phi(B), K))
    # flat part: A with A K2 = 0, a linear space of dimension n*(n - rank)
    M = np.kron(np.eye(n), K2.T)                   # vec(A K2) for row-major vec(A)
    flat[r] = n * n - np.linalg.matrix_rank(M)
check("L6 matrix dial: only rank(K) survives", ok6 and all(flat[r] == n * (n - r) for r in flat),
      f"3x3: associative, lift I+KA, A -> PAQ carries QKP onto K; flat-part sizes by rank {flat}")

# ---- L7 signature -------------------------------------------------------------------------------
K = np.diag([1., -1, -1, -1]); A, B = rng.normal(size=(2, 4, 4))
anti = np.allclose(lawK(A, B, K).T, lawK(B.T, A.T, K))
sig_ok = True
for _ in range(100):
    P = rng.normal(size=(4, 4)); w = np.linalg.eigvalsh(P.T @ K @ P)
    sig_ok &= (np.sum(w > 0), np.sum(w < 0)) == (1, 3)
check("L7 keep the transpose: signature survives", anti and sig_ok,
      "K = diag(1,-1,-1,-1): (A o B)^T = B^T o A^T; 100 random congruences P^T K P all keep (1, 3)")

# ---- N1 number systems: the Cayley-Dickson ladder ------------------------------------------------
def cd_conj(x):
    if len(x) == 1: return x.copy()
    h = len(x) // 2; return np.concatenate([cd_conj(x[:h]), -x[h:]])
def cd_mul(x, y):                                  # (a,b)(c,d) = (ac - d*b, da + bc*)
    if len(x) == 1: return x * y
    h = len(x) // 2; a, b, c, d = x[:h], x[h:], y[:h], y[h:]
    return np.concatenate([cd_mul(a, c) - cd_mul(cd_conj(d), b), cd_mul(d, a) + cd_mul(b, cd_conj(c))])
def qmul(a, b): return cd_mul(a, b)
def qconj(a): return cd_conj(a)
def cd_law(a, b, k): return a + b + k * cd_mul(a, b)
ladder = {"real": 1, "complex": 2, "quaternion": 4, "octonion": 8, "sedenion": 16}
assoc, alt, normx, resc = {}, {}, {}, {}
for name, dim in ladder.items():
    wa = wl = wn = wr = 0
    for _ in range(200):
        k = rng.normal(); a, b, c = rng.normal(size=(3, dim))
        wa = max(wa, np.abs(cd_law(cd_law(a, b, k), c, k) - cd_law(a, cd_law(b, c, k), k)).max())
        wl = max(wl, np.abs(cd_law(cd_law(a, a, k), b, k) - cd_law(a, cd_law(a, b, k), k)).max())
        u, v = 1 * np.eye(dim)[0] + k * a, np.eye(dim)[0] + k * b   # lifts
        wn = max(wn, abs(np.linalg.norm(cd_mul(u, v)) - np.linalg.norm(u) * np.linalg.norm(v)))
        wr = max(wr, np.abs(k * cd_law(a, b, k) - cd_law(k * a, k * b, 1)).max())
    assoc[name], alt[name], normx[name], resc[name] = float(wa), float(wl), float(wn), float(wr)
ok = (all(assoc[s] < 1e-9 for s in ["real", "complex", "quaternion"]) and assoc["octonion"] > 1e-2
      and alt["octonion"] < 1e-9 and alt["sedenion"] > 1e-2 and all(r < 1e-9 for r in resc.values()))
check("N1 the ladder: associative to quaternions, alternative at octonions, neither at sedenions", ok,
      "worst associator " + ", ".join(f"{s} {assoc[s]:.1e}" for s in assoc)
      + "; worst alternative miss " + ", ".join(f"{s} {alt[s]:.1e}" for s in alt)
      + f"; k rescales away at every rung (worst {max(resc.values()):.1e})")

# ---- N3 the wall at each rung: one point until sedenions, then zero divisors ----------------------
k = 1.0; zd = None
for i in range(1, 16):
    for j in range(i + 1, 16):
        u = np.eye(16)[i] + np.eye(16)[j]
        Lu = np.array([cd_mul(u, e) for e in np.eye(16)]).T          # matrix of v -> u v
        if np.linalg.matrix_rank(Lu) < 16:
            v = np.linalg.svd(Lu)[2][-1]; zd = (i, j, u, v); break
    if zd: break
i, j, u, v = zd
a_s, b_s = (u - np.eye(16)[0]) / k, (v - np.eye(16)[0]) / k
lands = cd_law(a_s, b_s, k)
check("N3 sedenions grow extra walls; norms stop multiplying",
      max(normx[s] for s in ["real", "complex", "quaternion", "octonion"]) < 1e-9 and normx["sedenion"] > 1e-3
      and np.allclose(lands, -np.eye(16)[0] / k, atol=1e-9) and np.linalg.norm(u) > 1 and np.linalg.norm(v) > 0.5,
      f"|lift(a) lift(b)| = |lift(a)||lift(b)| to 1e-9 up to octonions (sedenion miss {normx['sedenion']:.2f}); "
      f"lift e{i} + e{j} times a nonzero lift gives 0, so two values off the wall compose onto the wall -1/k")

# ---- N4 the three 2D number systems: point, light cone, line --------------------------------------
xs = np.linspace(-3, 3, 601); X, Y = np.meshgrid(xs, xs)
norms = {"complex (i^2=-1)": X**2 + Y**2, "split-complex (j^2=+1)": X**2 - Y**2, "dual (e^2=0)": X**2}
# lift x + y*unit is invertible iff its norm is nonzero; wall = lift with norm 0
walls = {n: int(np.sum(np.abs(N) < 1e-12)) for n, N in norms.items()}
split_ok = True
for _ in range(100):                                # split-complex multiplication keeps x^2 - y^2
    x1, y1, x2, y2 = rng.normal(size=4)
    split_ok &= np.isclose((x1*x2 + y1*y2)**2 - (x1*y2 + y1*x2)**2, (x1**2 - y1**2) * (x2**2 - y2**2))
check("N4 2D rungs: the wall is a point, a light cone or a line", split_ok and walls["complex (i^2=-1)"] == 1
      and walls["split-complex (j^2=+1)"] == 2 * 601 - 1 and walls["dual (e^2=0)"] == 601,
      f"grid points of the lift plane on the wall: {walls} (point, two crossing lines, one line)")

# ---- N5 commutators: cross product from the law -------------------------------------------------
def hat(w): return np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
wc5 = wq5 = 0
for _ in range(100):
    k = rng.normal(); p, q = rng.normal(size=(2, 3))
    LA, LB = I3 + k * hat(p), I3 + k * hat(q)
    wc5 = max(wc5, np.abs(LA @ LB - LB @ LA - k**2 * hat(np.cross(p, q))).max())
    P, Qq = np.concatenate([[0], p]), np.concatenate([[0], q])
    pq = cd_mul(P, Qq)
    wq5 = max(wq5, abs(pq[0] + p @ q), np.abs(pq[1:] - np.cross(p, q)).max(),
              np.abs(cd_mul(np.eye(4)[0] + k*P, np.eye(4)[0] + k*Qq) - cd_mul(np.eye(4)[0] + k*Qq, np.eye(4)[0] + k*P)
                     - np.concatenate([[0], 2 * k**2 * np.cross(p, q)])).max())
check("N5 lift commutator k^2[A,B] is the cross product; a quaternion product is -dot + cross", wc5 < 1e-9 and wq5 < 1e-9,
      f"rotation-generator lifts: worst miss {wc5:.1e}; pure quaternions pq = -p.q + p x q and "
      f"lift commutator 2k^2 (p x q): worst miss {wq5:.1e}")

# ---- N2 quaternion half turn --------------------------------------------------------------------
k = 1.0; nax = np.array([0, 0, 1.]); v = np.array([0, 1, 0, 0.])    # turn about z, look at x
def unit(t): return np.concatenate([[np.cos(t / 2)], np.sin(t / 2) * nax])
angles = []
for t in [np.pi / 3, np.pi / 2, np.pi]:
    u = unit(t); vv = qmul(qmul(u, v), qconj(u))[1:]
    angles.append(np.degrees(np.arctan2(vv[1], vv[0])))
val2pi = (unit(2 * np.pi) - np.array([1, 0, 0, 0])) / k
val4pi = (unit(4 * np.pi) - np.array([1, 0, 0, 0])) / k
check("N2 quaternion values give the half turn", np.allclose(angles, [60, 90, 180]) and
      np.allclose(val2pi, [-2 / k, 0, 0, 0]) and np.allclose(val4pi, 0),
      f"direction turned by {np.round(angles, 6).tolist()} deg for lift angle 60/90/180; value at 2pi "
      f"{np.round(val2pi, 6).tolist()}, at 4pi {np.round(val4pi, 6).tolist()}")

# ---- S1 2x2 spin --------------------------------------------------------------------------------
ts = np.linspace(0, 4 * np.pi, 401)
lifts = [expm_h(sz / 2, t) for t in ts]
mindet = min(abs(np.linalg.det(L)) for L in lifts)
turned = [np.real(np.trace(sy @ L @ sx @ L.conj().T)) / 2 for L in lifts]   # sin(theta) if sigma_x turns by theta
auto = True; U = expm_h(sx * 0.3 + sy * 1.1 + sz * 0.4, 1.0)
for _ in range(50):
    A, B = cmat(2), cmat(2)
    auto &= np.allclose(U @ law(A, B, k) @ U.conj().T, law(U @ A @ U.conj().T, U @ B @ U.conj().T, k))
    auto &= np.allclose(U @ A @ U.conj().T, (-U) @ A @ (-U).conj().T)
i2, i4 = np.argmin(abs(ts - 2 * np.pi)), -1
check("S1 2x2 lift: half turn, round the wall, 2-to-1 from the law",
      mindet > 0.999 and np.allclose(turned, np.sin(ts), atol=1e-9) and np.allclose(lifts[i2], -I2, atol=1e-9)
      and np.allclose(lifts[i4], I2, atol=1e-9) and np.allclose((lifts[i2] - I2) / k, -2 / k * I2, atol=1e-9) and auto,
      f"|det lift| >= {mindet:.3f} on 0..4pi; sigma_x turns by theta; lift -I at 2pi (value -2I/k), I at 4pi; "
      "conjugation is an automorphism and L, -L act alike (50 random pairs)")

# ---- S2 3x3 vectors -----------------------------------------------------------------------------
def Rz(t): return np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]])
check("S2 3x3 vector values: no half turn", np.allclose(Rz(2 * np.pi), I3) and np.allclose(Rz(np.pi), np.diag([-1, -1, 1])),
      "R(2pi) = I, value 0 again after one full turn")

# ---- T1 tensors ---------------------------------------------------------------------------------
wt = wc = 0
for _ in range(100):
    k = rng.normal() + 1j * rng.normal(); A, B = cmat(2), cmat(3)
    AI, IB = np.kron(A, I3), np.kron(I2, B)
    wt = max(wt, np.abs(np.kron(I2 + k * A, I3 + k * B) - (np.eye(6) + k * law(AI, IB, k))).max())
    wc = max(wc, np.abs(AI @ IB - IB @ AI).max(), np.abs(AI @ IB - np.kron(A, B)).max())
check("T1 (I+kA)x(I+kB) = I + k[(AxI) o (IxB)]", wt < 1e-9 and wc < 1e-9,
      f"100 random 2x2 with 3x3, worst miss {wt:.1e}; the parts commute and their product is A x B")

# ---- T2 singlet ---------------------------------------------------------------------------------
singlet = np.array([0, 1, -1, 0]) / np.sqrt(2)
inv_ok = True; gens = []
for _ in range(100):
    H = cmat(2); H = H + H.conj().T; H -= np.trace(H) / 2 * I2; L = expm_h(H, 1.0)
    inv_ok &= np.allclose(np.kron(L, L) @ singlet, singlet)
for s in (sx, sy, sz):                             # fixed space of all L x L = null space of the generators
    gens.append(np.kron(s, I2) + np.kron(I2, s))
fixed_dim = 4 - np.linalg.matrix_rank(np.vstack(gens))
check("T2 L x L leaves the singlet alone, and only it", inv_ok and fixed_dim == 1,
      f"100 random SU(2) turns; states left alone by every L x L: {fixed_dim}")

# ---- T3 cosine from invariance + linear readout -------------------------------------------------
rho = np.outer(singlet, singlet.conj())
def sig(v): return v[0] * sx + v[1] * sy + v[2] * sz
def E_q(a, b): return np.real(np.trace(rho @ np.kron(sig(a), sig(b))))
Mq = np.array([[E_q(e1, e2) for e2 in np.eye(3)] for e1 in np.eye(3)])
wE = 0
for _ in range(200):
    a, b = rng.normal(size=(2, 3)); a /= np.linalg.norm(a); b /= np.linalg.norm(b)
    wE = max(wE, abs(E_q(a, b) + a @ b))
def unitv(t): return np.array([np.cos(t), np.sin(t), 0])
def chsh(E, a, a2, b, b2): return abs(E(a, b) - E(a, b2) + E(a2, b) + E(a2, b2))
angs = (0, np.pi / 2, np.pi / 4, 3 * np.pi / 4)
S_q = chsh(lambda x, y: E_q(unitv(x), unitv(y)), *angs)
lam = np.linspace(0, 2 * np.pi, 20000, endpoint=False)
def E_loc(x, y): return np.mean(np.sign(np.cos(lam - x)) * -np.sign(np.cos(lam - y)))
S_l = max(chsh(E_loc, *angs), chsh(E_loc, 0, np.pi / 2, np.pi / 4, -np.pi / 4))
E_loc_90 = E_loc(0, np.pi / 4)
check("T3 invariance + linear readout give -cos; local hidden rotation caps at 2",
      np.allclose(Mq, -I3) and wE < 1e-9 and abs(S_q - 2 * np.sqrt(2)) < 1e-9 and S_l <= 2 + 1e-3,
      f"E matrix on axes = -I; E(a,b) = -a.b to {wE:.1e}; CHSH quantum {S_q:.4f}, local hidden rotation {S_l:.4f} "
      f"(its E at 45 deg {E_loc_90:.3f} vs -cos {-np.cos(np.pi/4):.3f})")

# ---- T4 no entanglement from joining ------------------------------------------------------------
def op_schmidt(M, d1, d2):
    R = M.reshape(d1, d2, d1, d2).transpose(0, 2, 1, 3).reshape(d1 * d1, d2 * d2)
    return np.linalg.matrix_rank(R, tol=1e-9)
k = 0.7; A, B = cmat(2), cmat(2)
lift_join = np.eye(4) + k * law(np.kron(A, I2), np.kron(I2, B), k)
U_zz = expm_h(np.kron(sz, sz), np.pi / 4)
plus = np.ones(4) / 2; out = U_zz @ plus
ent = np.linalg.svd(out.reshape(2, 2), compute_uv=False)
check("T4 joining never entangles; a joint value does", op_schmidt(lift_join, 2, 2) == 1 and op_schmidt(U_zz, 2, 2) == 2
      and min(ent) > 0.7,
      f"operator Schmidt rank: joined lift {op_schmidt(lift_join, 2, 2)}, exp(-i pi/4 ZxZ) {op_schmidt(U_zz, 2, 2)}; "
      f"it turns |++> into a state with Schmidt weights {np.round(ent, 3).tolist()}")

# ==== Round 2: the dial as a signature ============================================================
eta = np.diag([1., -1, -1, -1])
def boost(r, axis):                                 # Lorentz boost of rapidity r along a space axis
    P = np.eye(4); c, sh = np.cosh(r), np.sinh(r); P[0, 0] = P[axis, axis] = c; P[0, axis] = P[axis, 0] = sh; return P
def rot4(t):
    P = np.eye(4); P[1:3, 1:3] = [[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]]; return P

# ---- G1 the law's symmetries for dial K = eta are exactly the Lorentz group -----------------------
okg = True
for _ in range(50):
    P = boost(rng.normal(), rng.integers(1, 4)) @ rot4(rng.normal()) @ boost(rng.normal(), rng.integers(1, 4))
    A, B = rng.normal(size=(2, 4, 4))
    okg &= np.allclose(P.T @ eta @ P, eta)
    okg &= np.allclose(P @ lawK(A, B, eta) @ P.T, lawK(P @ A @ P.T, P @ B @ P.T, eta))
Pbad = np.diag([2., 1, 1, 1]); A, B = rng.normal(size=(2, 4, 4))
bad = np.abs(Pbad @ lawK(A, B, eta) @ Pbad.T - lawK(Pbad @ A @ Pbad.T, Pbad @ B @ Pbad.T, eta)).max()
check("G1 dial K = diag(1,-1,-1,-1): the law's symmetries A -> PAP^T are the Lorentz group", okg and bad > 1e-2,
      f"50 random boosts and turns keep both K and the law; a stretch (not Lorentz) breaks the law by {bad:.2f}")

# ---- G2 every signature is a lawful dial; the law itself picks none ------------------------------
oks = {}
for p in range(5):
    K = np.diag([1.] * p + [-1.] * (4 - p)); A, B, C = rng.normal(size=(3, 4, 4))
    oks[f"({p},{4-p})"] = bool(np.allclose(lawK(lawK(A, B, K), C, K), lawK(A, lawK(B, C, K), K))
                              and np.allclose((np.eye(4) + K @ A) @ (np.eye(4) + K @ B), np.eye(4) + K @ lawK(A, B, K)))
check("G2 all five 4x4 signatures give a lawful dial", all(oks.values()), f"associative with lift I + KA: {oks}")

# ---- G3 2x2 Hermitian values on each rung: det is a one-time form (1, n+1) -----------------------
def form_signature(qform, dim):
    E = np.eye(dim); G = np.array([[(qform(E[i] + E[j]) - qform(E[i]) - qform(E[j])) / 2 for j in range(dim)] for i in range(dim)])
    w = np.linalg.eigvalsh(G); return (int(np.sum(w > 1e-9)), int(np.sum(w < -1e-9)))
def herm_R(v): t, z, x = v; return np.array([[t + z, x], [x, t - z]])
def herm_C(v): t, z, x, y = v; return np.array([[t + z, x - 1j * y], [x + 1j * y, t - z]])
def q_to_c(q):                                       # quaternion a + b j (a, b complex) as 2x2 complex
    a, b = q[0] + 1j * q[1], q[2] + 1j * q[3]; return np.array([[a, b], [-np.conj(b), np.conj(a)]])
def herm_H_as_C(v):                                  # [[t+z, w], [w*, t-z]], w quaternion, as 4x4 complex
    t, z, w = v[0], v[1], v[2:]; wc = q_to_c(w); I = np.eye(2)
    return np.block([[(t + z) * I, wc], [wc.conj().T, (t - z) * I]])
sigs = {"real (2x2 symmetric)": form_signature(lambda v: np.linalg.det(herm_R(v)), 3),
        "complex (2x2 Hermitian)": form_signature(lambda v: np.real(np.linalg.det(herm_C(v))), 4),
        "quaternion (2x2 Hermitian)": form_signature(lambda v: v[0]**2 - v[1]**2 - v[2:] @ v[2:], 6),
        "octonion (2x2 Hermitian)": form_signature(lambda v: v[0]**2 - v[1]**2 - v[2:] @ v[2:], 10)}
hq = 0
for _ in range(50):                                  # the quaternion formula is the true determinant
    v = rng.normal(size=6); hq = max(hq, abs(np.real(np.linalg.det(herm_H_as_C(v))) - (v[0]**2 - v[1]**2 - v[2:] @ v[2:])**2))
check("G3 2x2 Hermitian values: det has one time and n+1 space directions", hq < 1e-8 and
      list(sigs.values()) == [(1, 2), (1, 3), (1, 5), (1, 9)],
      f"signatures {sigs}; quaternion det checked as a 4x4 complex det (worst miss {hq:.1e}); the octonion line is the formula only")

def to_vec(M): return np.real([np.trace(M), np.trace(M @ sx), np.trace(M @ sy), np.trace(M @ sz)]) / 2
def lorentz_of(L):
    return np.array([to_vec(L @ (s) @ L.conj().T) for s in (I2, sx, sy, sz)]).T
# ---- G4 the scalar-dial law's wall on 2x2 Hermitian values is a light cone at -I/k ------------------
k = 0.8; wcone = 0; off = 0
for _ in range(200):
    n = rng.normal(size=3); n /= np.linalg.norm(n); r = rng.normal()
    t = -1 / k + r; xs3 = abs(r) * n                  # (1 + k t)^2 = k^2 |x|^2: the cone with apex t = -1/k, x = 0
    X = t * I2 + xs3[0] * sx + xs3[1] * sy + xs3[2] * sz
    wcone = max(wcone, abs(np.linalg.det(I2 + k * X)))
    M = I2 + k * (rng.normal() * I2 + np.tensordot(rng.normal(size=3), np.array([sx, sy, sz]), 1))  # any Hermitian lift
    v4 = to_vec(M); off = max(off, abs(np.linalg.det(M) - (v4[0]**2 - v4[1:] @ v4[1:])))
check("G4 the wall on Hermitian 2x2 values is a light cone, apex at the scalar wall -1/k", wcone < 1e-9 and off < 1e-9,
      f"det of a Hermitian lift tI + x.sigma is t^2 - |x|^2 (worst miss {off:.1e}), so the wall is exactly the cone; "
      f"200 points on (1 + kt)^2 = k^2|x|^2 all have det(I + kX) = 0 (worst {wcone:.1e})")

# ---- G5 spin cover: SL(2,C) keeps the cone 2-to-1; only its turning part keeps the product -------
okc = True; nonunit = 0; pr_rot = pr_boost = 0
for _ in range(50):
    H = cmat(2); H -= np.trace(H) / 2 * I2; w_, V_ = np.linalg.eig(H)             # L = exp(H), any traceless H
    L = V_ @ np.diag(np.exp(w_)) @ np.linalg.inv(V_)
    nonunit = max(nonunit, np.abs(L @ L.conj().T - I2).max()); Lam = lorentz_of(L); okc &= np.allclose(Lam.T @ eta @ Lam, eta) and np.allclose(Lam, lorentz_of(-L))
    X, Y = cmat(2), cmat(2)
    U = expm_h(sx * rng.normal() + sz * rng.normal(), 1.0); Bt = np.diag([np.exp(0.35), np.exp(-0.35)]).astype(complex)   # a turn, a boost
    pr_rot = max(pr_rot, np.abs(U @ law(X, Y, k) @ U.conj().T - law(U @ X @ U.conj().T, U @ Y @ U.conj().T, k)).max())
    pr_boost = max(pr_boost, np.abs(Bt @ law(X, Y, k) @ Bt.conj().T - law(Bt @ X @ Bt.conj().T, Bt @ Y @ Bt.conj().T, k)).max())
check("G5 SL(2,C) covers the Lorentz group 2-to-1; turns keep the law's product, boosts move it", okc and nonunit > 0.5 and pr_rot < 1e-9 and pr_boost > 1e-2,
      f"50 random L: L M L^dag keeps det, L and -L give the same Lorentz map; product kept by turns (miss {pr_rot:.1e}), "
      f"not by a boost (miss {pr_boost:.2f})")

# ---- F1 a fractional rung? the in-between algebras are not associative ----------------------------
def qmul_t(a, b, t):                                 # quaternion product with the cross term scaled by t
    a0, av, b0, bv = a[0], a[1:], b[0], b[1:]
    return np.concatenate([[a0 * b0 - av @ bv], a0 * bv + b0 * av + t * np.cross(av, bv)])
ts_frac = np.linspace(-1.5, 1.5, 61); assoc_t = []
for tt in ts_frac:
    wv = 0
    for _ in range(40):
        a, b, c = rng.normal(size=(3, 4)); kk = rng.normal()
        L_ = lambda x, y: x + y + kk * qmul_t(x, y, tt)
        wv = max(wv, np.abs(L_(L_(a, b), c) - L_(a, L_(b, c))).max())
    assoc_t.append(wv)
assoc_t = np.array(assoc_t); good = ts_frac[assoc_t < 1e-9]
# the bracket alone, [e_i, e_j] = t eps_ijk e_k, rescales: e -> e / t gives t = 1 for any t != 0
tL = 0.37; ok_resc = True
for i in range(3):
    for j in range(3):
        ei, ej = np.eye(3)[i] / tL, np.eye(3)[j] / tL
        ok_resc &= np.allclose(tL * np.cross(ei, ej), np.cross(np.eye(3)[i], np.eye(3)[j]) / tL)
check("F1 a commutativity dial between rungs: associative only at the ends; the bracket alone rescales away",
      set(np.round(good, 6)) == {-1.0, 1.0} and ok_resc,
      f"cross term scaled by t in [-1.5, 1.5]: the law is associative only at t = {sorted(set(np.round(good, 3)))} "
      f"(worst miss at t = 0.5: {assoc_t[np.argmin(abs(ts_frac - 0.5))]:.2f}); bracket with t = {tL} is the t = 1 bracket rescaled")
res["round2"] = {"signatures": {k_: list(v_) for k_, v_ in sigs.items()}, "frac_t": ts_frac.tolist(), "frac_assoc": assoc_t.tolist()}

# ==== Round 3: the 1 -> 2 step as a dial s (eps^2 = s) ==============================================
def smul(a, b, sd): return np.array([a[0]*b[0] + sd*a[1]*b[1], a[0]*b[1] + a[1]*b[0]])
def slaw(a, b, k, sd): return a + b + k * smul(a, b, sd)
def snorm(u, sd): return u[0]**2 - sd * u[1]**2
one = np.array([1., 0])

# ---- D1 associative, commutative, lift multiplies, inverse, for every s --------------------------
wd = 0
for sd in np.linspace(-3, 3, 25):
    for _ in range(40):
        k = rng.normal(); a, b, c = rng.normal(size=(3, 2))
        u = one + k * a; inv = -smul(a, np.array([u[0], -u[1]]), sd) / snorm(u, sd)   # -a conj(u) / N(u)
        wd = max(wd, np.abs(slaw(slaw(a, b, k, sd), c, k, sd) - slaw(a, slaw(b, c, k, sd), k, sd)).max(),
                 np.abs(slaw(a, b, k, sd) - slaw(b, a, k, sd)).max(),
                 abs(snorm(one + k * slaw(a, b, k, sd), sd) - snorm(u, sd) * snorm(one + k * b, sd)),
                 np.abs(slaw(a, inv, k, sd)).max())
check("D1 the s-dial: associative, commutative, norm of the lift multiplies, inverse -a conj(u)/N(u)", wd < 1e-8,
      f"25 values of s in [-3, 3], 40 tries each, worst miss {wd:.1e}")

# ---- D2 the wall: a point, a line, or a light cone with slopes +-1/sqrt(s) ------------------------
k = 1.0; g = np.linspace(-3, 1, 401); Xg, Yg = np.meshgrid(g, np.linspace(-2, 2, 401))
def wall_count(sd): return int(np.sum(np.abs(snorm(np.array([1 + k * Xg, k * Yg]), sd)) < 1e-12))
cone_ok = True
for sd in (0.25, 1, 4):
    for y in np.linspace(-2, 2, 9):
        for sg in (1, -1):
            x = (-1 + sg * k * np.sqrt(sd) * y) / k; cone_ok &= abs(snorm(one + k * np.array([x, y]), sd)) < 1e-12
check("D2 wall: point (s<0), line (s=0), light cone through -1/k with slopes +-1/sqrt(s) (s>0)",
      wall_count(-1) == 1 and wall_count(0) == 401 and cone_ok,
      f"grid points on the wall: s=-1 {wall_count(-1)}, s=0 {wall_count(0)} (a full line); points on the two lines "
      "(1 + kx) = +-k sqrt(s) y all have norm 0 for s = 0.25, 1, 4")

# ---- D3 two dials, and only their signs survive -------------------------------------------------
okr = True
for _ in range(50):
    sd, cc, k = rng.normal(), rng.normal(), rng.normal(); a, b = rng.normal(size=(2, 2))
    phi = lambda v: np.array([v[0], v[1] / cc])          # eps_s -> c eps_{s c^2}: y -> y / c
    okr &= np.allclose(phi(slaw(a, b, k, sd)), slaw(phi(a), phi(b), k, sd * cc**2))
# the three k = 1 laws differ: count lifts on the wall that are not 0 (zero divisors)
zdiv = {name: int(np.sum([abs(snorm(np.array([np.cos(t), np.sin(t)]), sd)) < 1e-9 for t in np.linspace(0, 2*np.pi, 3600, endpoint=False)]))
        for name, sd in [("s=-1", -1), ("s=0", 0), ("s=+1", 1)]}
check("D3 k and s are two separate dials; each rescales to its sign", okr and zdiv["s=-1"] == 0 and zdiv["s=0"] == 2 and zdiv["s=+1"] == 4,
      f"y -> y/c carries the law with s onto the law with c^2 s (50 tries); directions of non-invertible lifts: {zdiv} "
      "(none, one line, two lines), so the three laws are different")

# ---- D4 slopes of lifts compose by (v1 + v2)/(1 + s v1 v2): s = 1/c^2 -------------------------------
wv = 0; sat = {}
for sd in (-1.0, 0.0, 1.0):
    for _ in range(50):
        a, b = rng.normal(size=(2, 2)); k = rng.normal(); u1, u2 = one + k * a, one + k * b
        v1, v2 = u1[1] / u1[0], u2[1] / u2[0]; u = one + k * slaw(a, b, k, sd)
        wv = max(wv, abs(u[1] / u[0] - (v1 + v2) / (1 + sd * v1 * v2)))
    v = 0.0
    for n in range(10): v = (v + 0.3) / (1 + sd * v * 0.3) if abs(1 + sd * v * 0.3) > 1e-12 else np.inf
    sat[sd] = v
check("D4 slopes compose by (v1+v2)/(1+s v1 v2): Galileo at s=0, Einstein at s=1 (speed limit 1), turning at s<0",
      wv < 1e-8 and abs(sat[0.0] - 3.0) < 1e-9 and sat[1.0] < 1,
      f"worst miss {wv:.1e}; adding 0.3 ten times: s=0 gives {sat[0.0]:.2f}, s=1 gives {sat[1.0]:.4f} (stays below 1), "
      f"s=-1 gives {sat[-1.0]:.3f} (a tangent, wraps round)")

# ---- D5 the seed: split-complex numbers are the diagonal 2x2 Hermitian values ----------------------
w5 = 0
for _ in range(50):
    t, z, t2, z2 = rng.normal(size=4); k = rng.normal()
    X, Y = t * I2 + z * sz, t2 * I2 + z2 * sz
    a, b = np.array([t, z]), np.array([t2, z2]); ab = slaw(a, b, k, 1.0)
    w5 = max(w5, np.abs(law(X, Y, k) - (ab[0] * I2 + ab[1] * sz)).max(),
             abs(np.linalg.det(I2 + k * X) - snorm(one + k * a, 1.0)))
check("D5 the s = +1 plane is the (t, z) slice of round 2's values; its two lines are a slice of the light cone", w5 < 1e-9,
      f"tI + z sigma_z composes exactly like t + z eps with eps^2 = +1, and det(I + kX) is the split norm (worst miss {w5:.1e})")

# ---- D6 the boost gap, read again: a boost is the law applied on both sides -------------------------
k = 0.8; w6 = 0; shell = 0; okg6 = True
for _ in range(50):
    H = rng.normal() * sx + rng.normal() * sy + rng.normal() * sz          # Hermitian generator: a pure boost
    w_, V_ = np.linalg.eigh(H); L = V_ @ np.diag(np.exp(w_ / 2)) @ V_.conj().T
    A = (L - I2) / k; X = cmat(2); X = (X + X.conj().T) / 2
    two_sided = law(law(A, X, k), A.conj().T, k)
    w6 = max(w6, np.abs(I2 + k * two_sided - L @ (I2 + k * X) @ L.conj().T).max(),
             abs(np.linalg.det(I2 + k * two_sided) - np.linalg.det(I2 + k * X)))
    moved = law(A, A.conj().T, k)                                          # where 0 goes
    tv = to_vec(I2 + k * moved); shell = max(shell, abs(tv[0]**2 - tv[1:] @ tv[1:] - 1))
    okg6 &= tv[0] > 0 and np.abs(moved).max() > 1e-6
    H2 = rng.normal() * sx + rng.normal() * sz; w2, V2 = np.linalg.eigh(H2); L2 = V2 @ np.diag(np.exp(w2 / 2)) @ V2.conj().T
    B = (L2 - I2) / k; BA = law(B, A, k)                                     # two boosts in a row
    okg6 &= np.allclose(law(law(B, two_sided, k), B.conj().T, k), law(law(BA, X, k), BA.conj().T, k))
Ut = expm_h(sx * 0.4 + sz * 0.9, 1.0); At = (Ut - I2) / k
turn_fixes = np.allclose(law(At, At.conj().T, k), 0)
check("D6 a boost is the law on both sides, A o X o A^dag: it keeps the wall, moves 0 along the hyperboloid of radius 1/k",
      w6 < 1e-9 and shell < 1e-9 and okg6 and turn_fixes,
      f"lift of A o X o A^dag is L M L^dag (worst miss {w6:.1e}); 0 goes to a value whose lift has det 1, i.e. "
      f"(1 + kt)^2 - k^2|x|^2 = 1 (worst miss {shell:.1e}), inside the future cone; two boosts in a row are one; a turn leaves 0 fixed")
res["round3"] = {"slope_after_10": {str(k_): float(v_) for k_, v_ in sat.items()}}

# ==== Round 4: does the law pick one time direction? ===============================================
# ---- E1 real readouts (formally real: a^2 + b^2 = 0 only if a = b = 0) pick s > 0 -------------------
fr = {}
for sd in (-1.0, 0.0, 1.0, 4.0):
    tf = np.array([[2, 0], [0, 2 * sd]])            # trace form tr(ab) = 2(x x' + s y y') on x + y eps
    pd = bool(np.all(np.linalg.eigvalsh(tf) > 0))
    if sd < 0: a, b = one, np.array([0, 1 / np.sqrt(-sd)])   # 1^2 + (eps/sqrt|s|)^2 = 0
    elif sd == 0: a, b = np.array([0, 1.]), np.zeros(2)     # eps^2 = 0
    else: a = b = None
    zero_sum = a is not None and bool(np.allclose(smul(a, a, sd) + smul(b, b, sd), 0))
    # random search for a^2 + b^2 = 0 with s > 0: the sum of squares has real part x^2 + s y^2 + ... >= 0
    if sd > 0:
        m = min(np.linalg.norm(smul(p, p, sd) + smul(q, q, sd)) / (p @ p + q @ q) for p, q in rng.normal(size=(2000, 2, 2)))
        zero_sum = bool(m < 1e-6)
    fr[sd] = (pd, zero_sum)
check("E1 real readouts pick s > 0: only split-complex numbers are formally real",
      fr[-1.0] == (False, True) and fr[0.0] == (False, True) and fr[1.0] == (True, False) and fr[4.0] == (True, False),
      f"(trace form positive, some a^2 + b^2 = 0 with a, b not 0) by s: {fr}")

# ---- E2 the identity's side of the wall is convex only for s >= 0 ---------------------------------
def side_convex_2d(sd, n=4000):
    # identity's region: the part of {N(u) > 0} you can reach from u = 1 without touching the wall
    if sd < 0:      # 1 -> -1 by a turn with norm 1 all the way, then their average 0 is on the wall
        path = all(snorm(np.array([np.cos(t), np.sin(t) / np.sqrt(-sd)]), sd) > 0.99 for t in np.linspace(0, np.pi, 50))
        return bool(not path or snorm(np.zeros(2), sd) > 0)
    pts = rng.normal(size=(n, 2, 2)) * 3
    ok = True
    for p, q in pts:
        inside = lambda u: u[0] > 0 and snorm(u, sd) > 0 if sd > 0 else u[0] > 0
        if inside(p) and inside(q): ok &= inside((p + q) / 2)
    return bool(ok)
cv2 = {sd: side_convex_2d(sd) for sd in (-1.0, 0.0, 1.0)}
check("E2 mixing two lifts on the identity's side stays there only for s >= 0", cv2 == {-1.0: False, 0.0: True, 1.0: True},
      f"identity's side convex, by s: {cv2} (s < 0: 1 and -1 are joined by a turn, their average 0 is on the wall)")

# ---- E3 in 4D, the identity's side is convex only with exactly one time direction -----------------
cv4 = {}
for p in range(1, 5):
    sig = np.array([1.] * p + [-1.] * (4 - p)); Q = lambda v: v @ (sig * v)
    if p >= 2:      # e0 -> -e0 by a turn in the (x0, x1) plane keeps Q = 1, then the average of e0 and -e0 is 0
        path_ok = all(Q(np.array([np.cos(t), np.sin(t), 0, 0])) > 0.99 for t in np.linspace(0, np.pi, 50))
        cv4[f"({p},{4-p})"] = not path_ok
    else:
        good = True
        for _ in range(4000):
            u, v = rng.normal(size=(2, 4)) * 2; u[0] = abs(u[0]) + 1e-9; v[0] = abs(v[0]) + 1e-9
            if Q(u) > 0 and Q(v) > 0: good &= Q((u + v) / 2) > 0
        cv4[f"({p},{4-p})"] = bool(good)
check("E3 4D: the identity's side of the wall is convex only for one time direction, (1, 3)",
      cv4 == {"(1,3)": True, "(2,2)": False, "(3,1)": False, "(4,0)": False},
      f"convex by signature: {cv4}. (4,0) is the quaternion norm: associative, invertible off one point and with the half turn, "
      "yet 1 and -1 are joined round the wall")

# ---- E4 keeping values Hermitian forces the symmetrised (Jordan) product, which costs grouping -------
def jlaw(A, B, k): return A + B + k * (A @ B + B @ A) / 2
herm_kept = mat_left = 0; ja = jp = 0
for _ in range(100):
    k = rng.normal(); A, B, C = [(lambda M: (M + M.conj().T) / 2)(cmat(2)) for _ in range(3)]
    herm_kept = max(herm_kept, np.abs(jlaw(A, B, k) - jlaw(A, B, k).conj().T).max())
    mat_left = max(mat_left, np.abs(law(A, B, k) - law(A, B, k).conj().T).max())
    ja = max(ja, np.abs(jlaw(jlaw(A, B, k), C, k) - jlaw(A, jlaw(B, C, k), k)).max())
    jp = max(jp, np.abs(jlaw(jlaw(A, A, k), A, k) - jlaw(A, jlaw(A, A, k), k)).max())
check("E4 Hermitian values: the matrix law leaves them, the Jordan law keeps them but loses grouping",
      herm_kept < 1e-12 and mat_left > 1e-2 and ja > 1e-2 and jp < 1e-12,
      f"matrix law leaves Hermitian by {mat_left:.2f}; Jordan law stays Hermitian ({herm_kept:.0e}), not associative "
      f"(miss {ja:.2f}) but power-associative ({jp:.0e})")

# ---- E5 the boost gap is structural: the two-sided law is Jordan's quadratic map ----------------------
def jp_(A, B): return (A @ B + B @ A) / 2
wq = 0
for _ in range(50):
    A, X = [(lambda M: (M + M.conj().T) / 2)(cmat(2)) for _ in range(2)]
    wq = max(wq, np.abs(2 * jp_(A, jp_(A, X)) - jp_(jp_(A, A), X) - A @ X @ A).max())
check("E5 the boost map L M L^dag is Jordan's quadratic map P(a)x = 2a.(a.x) - a^2.x", wq < 1e-9,
      f"50 random Hermitian pairs, worst miss {wq:.1e}: boosts live in the structure group, turns in the automorphism group")

# ---- E6 does anything pick three space directions? composites read locally -------------------------
def herm_dim(N, d): return N + d * N * (N - 1) // 2
lt = {name: (herm_dim(2, d), herm_dim(2, d)**2, herm_dim(4, d)) for name, d in [("real", 1), ("complex", 2), ("quaternion", 4)]}
check("E6 only complex entries let two systems be read from their parts (local tomography): n = 3",
      [v[1] == v[2] for v in lt.values()] == [False, True, False],
      "(one system, product of two, joint system) parameters: " + str(lt) + "; octonions have no 4x4 joint system at all")

# ---- E7 the half turn does not pick n either: real symmetric values (1, 2) have it too --------------
def R2(a): return np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
Xs = np.array([[1., 0], [0, -1]])                    # the z direction of a real symmetric value
turns = []
for a_ in (np.pi / 8, np.pi / 4, np.pi / 2):
    Y = R2(a_) @ Xs @ R2(a_).T; turns.append(np.degrees(np.arctan2(Y[0, 1], Y[0, 0])))
check("E7 the half turn is there for (1, 2) too: a lift turned by a turns real symmetric values by 2a",
      np.allclose(turns, [45, 90, 180]) and np.allclose(R2(np.pi), -I2),
      f"value turned by {np.round(turns, 6).tolist()} deg for lift angles 22.5/45/90; a full 360 deg turn of values is lift -I")
res["round4"] = {"convex_4d": cv4, "local_tomography": lt}

print(f"\n{passed} of {total} pass")
res["summary"] = {"passed": passed, "total": total, "associator": assoc, "alternative": alt, "norm_miss": normx}
json.dump(res, open("results.json", "w"), indent=1)
