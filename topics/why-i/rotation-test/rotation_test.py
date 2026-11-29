"""Does quantum need rotation, or i? A concrete test. DRAFT.
python3 rotation_test.py -> results.json, output.txt (about 45 seconds).

R1  One system: any real J with J^2 = -1 makes R^2n into C^n; evolution exp(-J H t) on real vectors is exactly exp(-iHt).
R2  Two systems, each with its own turn J_A, J_B: K = J_A J_B has K^2 = 1 and splits the pair into two equal sectors:
    K = -1, where the turns agree (J_A = J_B: the complex tensor product), and K = +1, where they turn opposite ways.
R3  Polar (Madelung) form: phases of two systems add only in the sector where the turns agree.
R4  The network game of Renou et al. (2021), run three ways with only real numbers in the last two:
      complex quantum theory;  one turn shared by every system;  a turn per system, with the two sources independent.
    Score: T = sum_b sum_{x,z} w[x,z] tau_b(x) Tr(rho A_x P_b C_z), the CHSH3 combination of Renou et al.
    (CHSH(1,2;1,2) + CHSH(1,3;3,4) + CHSH(2,3;5,6)), with Alice relabelling her outcomes by Bob's result (tau_b).
    Complex best 6 sqrt 2; real quantum theory with independent sources is bounded by about 7.66 (Renou et al., numerical).
Real space layout (ours): R^{2n} = (turn plane R^2) x R^n. A party's observable O becomes 1 x ReO + J_k x ImO."""
import itertools, json, math, os, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); rng = np.random.default_rng(20261129); out = []; res = {}
def log(s): out.append(s); print(s, flush=True)
I2 = np.eye(2); X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1]).astype(complex)
j = np.array([[0., -1], [1, 0]])
kron = lambda *a: __import__('functools').reduce(np.kron, a)

# ---------- R1: one system ----------
n = 3; H = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n)); H = H + H.conj().T; psi = rng.normal(size=n) + 1j*rng.normal(size=n); psi /= np.linalg.norm(psi)
P = rng.normal(size=(2*n, 2*n)); J = P @ np.kron(j, np.eye(n)) @ np.linalg.inv(P)      # a random real turn with J^2 = -1
HJ = P @ (np.kron(I2, H.real) + np.kron(j, H.imag)) @ np.linalg.inv(P)                     # H written with that turn
from scipy.linalg import expm
t = 0.7; v = P @ np.concatenate([psi.real, psi.imag]); vt = np.linalg.inv(P) @ (expm(-J @ HJ*t) @ v)
pc = expm(-1j*H*t) @ psi
res['R1'] = {'J2_plus_1': float(np.abs(J @ J + np.eye(2*n)).max()), 'evolution_error': float(np.abs(vt[:n] + 1j*vt[n:] - pc).max())}
log(f"R1 one system: |J^2 + 1| = {res['R1']['J2_plus_1']:.1e}; real evolution exp(-JHt) vs complex exp(-iHt): {res['R1']['evolution_error']:.1e}")

# ---------- R2: two systems, two turns ----------
JA = np.kron(j, I2); JB = np.kron(I2, j); K = JA @ JB
w, U = np.linalg.eigh((K + K.T)/2)
res['R2'] = {'K2_minus_1': float(np.abs(K @ K - np.eye(4)).max()), 'sector_dims': [int(np.sum(w < 0)), int(np.sum(w > 0))]}
Pm = U[:, w < 0] @ U[:, w < 0].T; Pp = U[:, w > 0] @ U[:, w > 0].T
res['R2']['agree_in_minus'] = float(np.abs(Pm @ (JA - JB) @ Pm).max()); res['R2']['opposite_in_plus'] = float(np.abs(Pp @ (JA + JB) @ Pp).max())
log(f"R2 two turns: K^2 = 1 (err {res['R2']['K2_minus_1']:.0e}); sectors of the 4-dim turn space: {res['R2']['sector_dims']} "
    f"(K=-1: J_A = J_B, err {res['R2']['agree_in_minus']:.0e}; K=+1: J_A = -J_B, err {res['R2']['opposite_in_plus']:.0e})")

# ---------- R3: polar form, phases add only when turns agree ----------
th, ph = 0.9, 0.4; RA = expm(th*JA); RB = expm(ph*JB)
tm = U[:, w < 0][:, 0]; tp = U[:, w > 0][:, 0]
add = float(np.abs(RA @ RB @ tm - expm((th + ph)*JA) @ tm).max()); sub = float(np.abs(RA @ RB @ tp - expm((th - ph)*JA) @ tp).max())
res['R3'] = {'phases_add_when_turns_agree': add, 'phases_subtract_when_opposite': sub}
log(f"R3 polar form: turning A by {th} and B by {ph} = one turn by {th+ph} where turns agree (err {add:.0e}), by {th-ph} where opposite (err {sub:.0e})")

# ---------- R4: the network game ----------
bell = {'Phi+': np.array([1, 0, 0, 1])/math.sqrt(2), 'Phi-': np.array([1, 0, 0, -1])/math.sqrt(2),
        'Psi+': np.array([0, 1, 1, 0])/math.sqrt(2), 'Psi-': np.array([0, 1, -1, 0])/math.sqrt(2)}
Pb = [np.outer(v, v).astype(complex) for v in bell.values()]
Aobs = [Z, X, Y]                                                                         # x = 1, 2, 3
Cobs = [(Z + X)/math.sqrt(2), (Z - X)/math.sqrt(2), (Z + Y)/math.sqrt(2), (Z - Y)/math.sqrt(2), (X + Y)/math.sqrt(2), (X - Y)/math.sqrt(2)]
W = np.zeros((3, 6))                                                                     # CHSH3 weights
for (x1, x2, z1, z2) in ((0, 1, 0, 1), (0, 2, 2, 3), (1, 2, 4, 5)):
    W[x1, z1] += 1; W[x1, z2] += 1; W[x2, z1] += 1; W[x2, z2] -= 1
# tau_b(x): Alice's relabelling, read off the A-C state that Bob's outcome b leaves (complex entanglement swapping)
src = np.outer(bell['Phi+'], bell['Phi+'])
rho_c = np.kron(src, src)                                                                # order A, B1, B2, C
tau = np.zeros((4, 3))
for b, P_ in enumerate(Pb):
    op = kron(I2, P_, I2); st = (op @ rho_c @ op); pb = np.trace(st).real
    for x, A_ in enumerate(Aobs): tau[b, x] = np.sign(np.trace(st @ kron(A_, I2, I2, A_)).real/pb)
res['tau'] = tau.tolist()
def score_complex(rho, A, C, PB):
    return float(sum(W[x, z]*tau[b, x]*np.trace(rho @ kron(A[x], PB[b], C[z])).real for b in range(4) for x in range(3) for z in range(6)))
Tc = score_complex(rho_c, Aobs, Cobs, Pb); res['T_complex'] = Tc
log(f"R4a complex quantum theory: T = {Tc:.6f}  (6 sqrt 2 = {6*math.sqrt(2):.6f})")

# Real layout for 4 qubits: turn space T = (R^2)^{x4} (16-dim) x amplitude space (C^2)^{x4} written as R^16 (real parts) -> total 256
NQ = 4; Jk = [kron(*[j if q == k else I2 for q in range(NQ)]) for k in range(NQ)]       # J of party/qubit k on the turn space
def lift(O, qubits):
    """Real form of an operator O acting on the listed qubits, using turn J of the first listed qubit for i (exact on states
    where the turns of those qubits agree). Returns a 256x256 real matrix on T x amp."""
    full = kron(*[O if q == qubits[0] else I2 for q in range(NQ) if q not in qubits[1:]]) if len(qubits) == 1 else None
    if len(qubits) == 1:
        Of = kron(*[O if q == qubits[0] else I2 for q in range(NQ)])
    else:                                                                                # contiguous qubits only (B1, B2)
        a = qubits[0]; Of = kron(*([I2]*a + [O] + [I2]*(NQ - a - len(qubits))))
    return np.kron(np.eye(16), Of.real) + np.kron(Jk[qubits[0]], Of.imag)
def real_state(psi_amp, tvec):
    """Real vector t x Re psi + J t x Im psi, mixed with its turned copy so it commutes with the turns."""
    Jt = Jk[0] @ tvec; v1 = np.kron(tvec, psi_amp.real) + np.kron(Jt, psi_amp.imag); v2 = np.kron(Jt, psi_amp.real) - np.kron(tvec, psi_amp.imag)
    return (np.outer(v1, v1) + np.outer(v2, v2))/2

def turn_sector(pairs_agree, pairs_opp=()):
    """Unit vectors in the turn space where J_a = J_b for (a,b) in pairs_agree and J_a = -J_b for pairs_opp."""
    M = sum((Jk[a] - Jk[b]).T @ (Jk[a] - Jk[b]) for a, b in pairs_agree) + sum((Jk[a] + Jk[b]).T @ (Jk[a] + Jk[b]) for a, b in pairs_opp)
    w_, U_ = np.linalg.eigh(M); return U_[:, w_ < 1e-9]

psi_c = np.kron(bell['Phi+'], bell['Phi+']).astype(complex)                             # A B1 B2 C amplitudes
Areal = [lift(A_, [0]) for A_ in Aobs]; Creal = [lift(C_, [3]) for C_ in Cobs]
def score_real(rho, A, C, PB):
    return float(sum(W[x, z]*tau[b, x]*np.trace(rho @ A[x] @ PB[b] @ C[z]) for b in range(4) for x in range(3) for z in range(6)))

# (b) one turn shared by all four systems
Tall = turn_sector([(0, 1), (0, 2), (0, 3)]); res['shared_sector_dim'] = int(Tall.shape[1])
rho_shared = real_state(psi_c, Tall[:, 0]); PBr = [lift(P_, [1, 2]) for P_ in Pb]
Ts = score_real(rho_shared, Areal, Creal, PBr); res['T_one_shared_turn'] = Ts
log(f"R4b one turn shared by every system (real numbers only): T = {Ts:.6f}; shared turn sector has dimension {Tall.shape[1]}")

# (c) a turn per system; each source fixes only its own pair's turns; the sources are independent
def source_rho(agree):
    """Real density matrix of one source on (turn A,B) x (amp A,B), turns agreeing (agree=True) or opposite, commuting with both turns."""
    jA, jB = np.kron(j, I2), np.kron(I2, j); w_, U_ = np.linalg.eigh(((jA @ jB) + (jA @ jB).T)/2)
    S = U_[:, w_ < 0] if agree else U_[:, w_ > 0]; t0 = S[:, 0]; phi = bell['Phi+']
    v1 = np.kron(t0, phi); v2 = np.kron(jA @ t0, phi); return (np.outer(v1, v1) + np.outer(v2, v2))/2
def assemble(r1, r2):
    """rho_1 (tA,tB1,aA,aB1) x rho_2 (tB2,tC,aB2,aC) -> order (tA,tB1,tB2,tC,aA,aB1,aB2,aC)."""
    R = np.kron(r1, r2).reshape([2]*16)                                                   # row axes 0-7, col axes 8-15
    perm = [0, 1, 4, 5, 2, 3, 6, 7]; R = R.transpose(perm + [p + 8 for p in perm]); return R.reshape(256, 256)
# Bob, holding two turns of his own: a projector must commute with J_B1 and J_B2, so it splits by the sign of J_B1 J_B2.
Kb = Jk[1] @ Jk[2]; wK, UK = np.linalg.eigh((Kb + Kb.T)/2); Qm = np.kron(UK[:, wK < 0] @ UK[:, wK < 0].T, np.eye(16)); Qp = np.kron(UK[:, wK > 0] @ UK[:, wK > 0].T, np.eye(16))
def bob(perm):
    """Bell measurement in the sector where Bob's turns agree; in the opposite sector the same Bell states relabelled by perm.
    In the opposite sector the real form uses J_B1 for i, which realises the operator with B2 conjugated."""
    return [Qm @ PBr[b] @ Qm + Qp @ PBr[perm[b]] @ Qp for b in range(4)]
best = (-1e9, None)
for a1, a2 in itertools.product([True, False], repeat=2):
    rho_ind = assemble(source_rho(a1), source_rho(a2))
    for perm in itertools.permutations(range(4)):
        Tv = score_real(rho_ind, Areal, Creal, bob(perm))
        if Tv > best[0]: best = (Tv, (a1, a2, perm))
res['T_turn_per_system_natural'] = best[0]; res['natural_choice'] = [best[1][0], best[1][1], list(best[1][2])]
log(f"R4c a turn per system, independent sources, the complex strategy written with local turns: best T = {best[0]:.6f} "
    f"(over both turn sectors for each source and all 24 relabellings in Bob's other sector)")

# see-saw on Alice's and Charlie's measurements for the independent-source theory. Each is LOCAL: a 4x4 real symmetric
# operator on that party's own turn plane x own amplitude qubit (with the turn: commuting with its own j; without: any real
# symmetric operator, i.e. plain real quantum theory with a 4-dim local space), embedded in the 256-dim space.
AX = [0, 4]; CX = [3, 7]                                       # factor order (tA,tB1,tB2,tC,aA,aB1,aB2,aC): Alice, Charlie
def embed(L, keep):
    rest = [k for k in range(8) if k not in keep]; F = np.kron(L, np.eye(64)).reshape([2]*16)
    order = keep + rest; inv = [order.index(k) for k in range(8)]
    return F.transpose(inv + [i + 8 for i in inv]).reshape(256, 256)
def ptrace(M, keep):
    T_ = M.reshape([2]*16); letters = 'abcdefghijklmnop'; rows = list(letters[:8]); cols = list(letters[8:])
    for k in range(8):
        if k not in keep: cols[k] = rows[k]
    return np.einsum(''.join(rows + cols) + '->' + ''.join([rows[k] for k in keep] + [cols[k] for k in keep]), T_).reshape(4, 4)
jloc = np.kron(j, I2)
def proj_comm(M, Jx):  # project a symmetric matrix onto those commuting with turn Jx
    M = (M + M.T)/2; return (M - Jx @ M @ Jx)/2
def sgn(M):
    w_, U_ = np.linalg.eigh((M + M.T)/2); return U_ @ np.diag(np.where(w_ >= 0, 1.0, -1.0)) @ U_.T
def local_obs(G, use_turn):
    G = (G + G.T)/2
    return sgn(proj_comm(G, jloc) if use_turn else G)
def seesaw(rho, PB, A, C, use_turn=True, iters=40):
    A = [a.copy() for a in A]; C = [c.copy() for c in C]; last = -1e9
    for _ in range(iters):
        for x in range(3):
            G = ptrace(sum(W[x, z]*tau[b, x]*(PB[b] @ C[z] @ rho) for b in range(4) for z in range(6)), AX)
            A[x] = embed(local_obs(G, use_turn), AX)
        for z in range(6):
            G = ptrace(sum(W[x, z]*tau[b, x]*(rho @ A[x] @ PB[b]) for b in range(4) for x in range(3)), CX)
            C[z] = embed(local_obs(G, use_turn), CX)
        T_ = score_real(rho, A, C, PB)
        if abs(T_ - last) < 1e-10: break
        last = T_
    return T_, A, C
def rand_local(use_turn):
    return [embed(local_obs(rng.normal(size=(4, 4)), use_turn), AX) for _ in range(3)], [embed(local_obs(rng.normal(size=(4, 4)), use_turn), CX) for _ in range(6)]
# locality check: the natural observables are already of this local form
res['R4d_locality_check'] = float(max(np.abs(embed(ptrace(Areal[0], AX)/64, AX) - Areal[0]).max(), np.abs(embed(ptrace(Creal[0], CX)/64, CX) - Creal[0]).max()))
ss = {True: [], False: []}
a1, a2, perm = best[1]; rho_best = assemble(source_rho(a1), source_rho(a2))
for use_turn in (True, False):
    ss[use_turn].append(seesaw(rho_best, bob(perm), Areal, Creal, use_turn)[0])
    for k in range(5):
        for a1, a2 in itertools.product([True, False], repeat=2):
            for pm in (perm, (0, 1, 2, 3)):
                Ar, Cr = rand_local(use_turn); ss[use_turn].append(seesaw(assemble(source_rho(a1), source_rho(a2)), bob(pm), Ar, Cr, use_turn, iters=30)[0])
res['T_turn_per_system_seesaw'] = [float(v) for v in ss[True]]; res['T_turn_per_system_best_found'] = float(max(ss[True]))
res['T_plain_real_local_seesaw'] = [float(v) for v in ss[False]]; res['T_plain_real_best_found'] = float(max(ss[False]))
log(f"R4d see-saw over Alice's and Charlie's local measurements ({len(ss[True])} starts each; locality check {res['R4d_locality_check']:.0e}): "
    f"best found T = {max(ss[True]):.4f} with each measurement respecting its own turn, {max(ss[False]):.4f} with any real local measurement")
# optimiser check: the same see-saw, from random local starts, on the shared-turn state must find the complex value
chk = [seesaw(rho_shared, PBr, *rand_local(True), True, iters=60)[0] for _ in range(8)]
res['R4e_seesaw_on_shared_turn'] = [float(v) for v in chk]
log(f"R4e optimiser check: the same see-saw on the one-shared-turn state, 8 random starts: best {max(chk):.4f} (should reach 6 sqrt 2)")
# containment: the turn-per-system theory is a case of real quantum theory with independent sources
rb = rho_best; PBb = bob(best[1][2]); ev = np.linalg.eigvalsh((rb + rb.T)/2)
res['containment'] = {
  'state_symmetric': float(np.abs(rb - rb.T).max()), 'state_trace_minus_1': float(abs(np.trace(rb) - 1)), 'state_min_eig': float(ev.min()),
  'bob_sum_minus_identity': float(np.abs(sum(PBb) - np.eye(256)).max()), 'bob_projector_error': float(max(np.abs(p @ p - p).max() for p in PBb)),
  'bob_symmetric': float(max(np.abs(p - p.T).max() for p in PBb)),
  'alice_charlie_square_minus_1': float(max(np.abs(o @ o - np.eye(256)).max() for o in Areal + Creal)),
  'parties_commute': float(max(np.abs(a @ p - p @ a).max() for a in Areal + Creal for p in PBb))}
log("Containment: the turn-per-system state is a real density matrix, a product over the two sources; Bob's measurement is a real "
    f"projective measurement; Alice's and Charlie's are real +-1 observables on their own factors (largest error {max(abs(v) for k, v in res['containment'].items() if k != 'state_min_eig'):.0e}, smallest state eigenvalue {ev.min():.0e})")
res['real_bound_renou'] = 7.66; res['classical_bound'] = 6.0
log(f"Bounds: classical 6; real quantum theory with independent sources about 7.66 (Renou et al. 2021); complex 6 sqrt 2 = {6*math.sqrt(2):.4f}")
log("Experiments: Chen et al. 2022 scored 8.09(1) on this game, above 7.66 by 43 standard deviations (superconducting qubits); Li et al. 2022, on a related one-setting score W, measured 0.851 +- 0.022 against a real limit of 0.749 (4.7 standard deviations, optics).")
json.dump(res, open(f'{D}/results.json', 'w'), indent=1); open(f'{D}/output.txt', 'w').write('\n'.join(out) + '\n')
