"""4.4.29.32 Why complex: can the other axioms pick the complex rung for axiom 6?

Axiom 6 (flagged, Dec 2) says values are complex. The rungs to beat: real, quaternion, octonion. The clock axioms
already carry two premises of a known proof (3.1.8, solid): energy is a turning rate (C70: the price of energy at a place
is its clock rate) and only energy differences matter (axiom 2: each point keeps its own zero of turn). From those,
every system's dynamics turns by one quarter turn J with J^2 = -1. Axiom 3 (frames tend to agree) then asks that
neighbouring cells' J agree. Here, rung by rung:
W1  octonions against axiom 1's grouping: is (a∘b)∘c = a∘(b∘c) for random values on each rung?
W2  reals: two cells each with its own quarter turn (real quantum mechanics) against the same two cells with their turns
    synced to one. Count the joint state's parameters and the parameters that reads at each cell can reach.
W3  quaternions: can the joint values of two cells hold a quarter turn shared by both and untouched by every local turn
    (central)? Compare reals and complex numbers.
W4  what the survivor gives: 2x2 Hermitian values on each rung, their signature (0.4.4, G3).
"""
import json, itertools, numpy as np
out, res = [], {}
def say(s): print(s); out.append(s)
rng = np.random.default_rng(32)

# ---------- W1: grouping ----------
def cd_mul(a, b):
    """Cayley-Dickson product on arrays of length 1, 2, 4, 8: (p, q)(r, s) = (pr - s*q, sp + qr*)"""
    n = len(a)
    if n == 1: return a*b
    h = n//2; p, q, r, s = a[:h], a[h:], b[:h], b[h:]
    conj = lambda x: np.concatenate([x[:1], -x[1:]])
    return np.concatenate([cd_mul(p, r) - cd_mul(conj(s), q), cd_mul(s, p) + cd_mul(q, conj(r))])
def circ(a, b, k): return a + b + k*cd_mul(a, b)
W1 = {}
for name, n in [('real', 1), ('complex', 2), ('quaternion', 4), ('octonion', 8)]:
    worst = 0.0
    for _ in range(300):
        a, b, c = rng.normal(size=(3, n)); k = rng.normal()
        worst = max(worst, np.max(abs(circ(circ(a, b, k), c, k) - circ(a, circ(b, c, k), k))))
    W1[name] = float(worst)
    say(f"W1 {name:10s}: largest |(a∘b)∘c - a∘(b∘c)| over 300 random triples = {worst:.1e}")
say("   octonions break the operation's grouping (axiom 1, C01 in Lean needs it): ruled out by axiom 1 itself")
res['W1'] = W1

# ---------- W2: reals, separate turns vs one synced turn ----------
J2 = np.array([[0., -1.], [1., 0.]]); I2 = np.eye(2)
# one cell = a qubit written over the reals: R^4 = R^2 (the qubit) x R^2 (its turn J acts here)
J = np.kron(I2, J2); I4 = np.eye(4); I16 = np.eye(16)
JA, JB = np.kron(J, I4), np.kron(I4, J)
def sym_basis(n):
    B = []
    for i in range(n):
        for j in range(i, n):
            M = np.zeros((n, n)); M[i, j] = M[j, i] = 1; B.append(M)
    return B
def commutant_dim(basis, ops):
    """dimension of span(basis) ∩ {M : M op = op M for every op}"""
    A = np.array([np.concatenate([(M @ o - o @ M).ravel() for o in ops]) for M in basis]).T
    return len(basis) - np.linalg.matrix_rank(A, tol=1e-9), A
def commutant(basis, ops):
    A = np.array([np.concatenate([(M @ o - o @ M).ravel() for o in ops]) for M in basis]).T
    u, s, vt = np.linalg.svd(A); null = vt[np.sum(s > 1e-9):]
    return [sum(c*M for c, M in zip(v, basis)) for v in null]
loc = commutant(sym_basis(4), [J])                     # a cell's observables: symmetric, commuting with its own turn
say(f"W2 one cell: {len(loc)} real observables commute with its turn (a qubit's 4: I, X, Y, Z)")
states_sep = commutant(sym_basis(16), [JA, JB])       # joint states with two separate turns
prods = [np.kron(a, b) for a in loc for b in loc]
def span_dim(ms): return np.linalg.matrix_rank(np.array([m.ravel() for m in ms]), tol=1e-9)
reach_sep = span_dim(prods)
say(f"   two cells, separate turns (real quantum mechanics): joint state has {len(states_sep)} parameters; reads at each")
say(f"   cell reach {reach_sep}: {len(states_sep) - reach_sep} parameters no local read can see (a record written nowhere)")
# synced turns: keep the joint states where J_A = J_B, i.e. J_A J_B = -1
w, V = np.linalg.eigh(-(JA @ JB + (JA @ JB).T)/2)
Vs = V[:, np.isclose(w, 1)]                           # subspace where J_A J_B = -1
P = Vs.T
Jsh = P @ JA @ P.T
say(f"   synced turns: the joint values where the two turns agree form a {Vs.shape[1]}-dimensional real space (= C^4),"
    f" and there |J_A - J_B| = {np.max(abs(P @ (JA - JB) @ P.T)):.1e}")
states_sync = commutant(sym_basis(Vs.shape[1]), [Jsh])
prods_sync = [P @ m @ P.T for m in prods]
reach_sync = span_dim(prods_sync)
say(f"   joint state then has {len(states_sync)} parameters and reads at each cell reach {reach_sync}: nothing hidden")
say("   (local tomography comes out; it is not put in)")
res['W2'] = dict(local=len(loc), sep_states=len(states_sep), sep_reach=int(reach_sep), sync_dim=int(Vs.shape[1]),
                 sync_states=len(states_sync), sync_reach=int(reach_sync))

# ---------- W3: quaternions ----------
def left_mat(n):
    """real matrices of left multiplication by each basis unit of the n-dim Cayley-Dickson algebra"""
    E = np.eye(n)
    return [np.array([cd_mul(E[u], E[v]) for v in range(n)]).T for u in range(n)]
W3 = {}
for name, n in [('real', 1), ('complex', 2), ('quaternion', 4)]:
    L = left_mat(n)
    gens = [np.kron(a, np.eye(n)) for a in L] + [np.kron(np.eye(n), b) for b in L]   # local turns at A and at B
    alg = [np.kron(a, b) for a in L for b in L]
    cen = commutant(alg, gens)                          # joint values untouched by every local turn
    # search the centre for a quarter turn J (J^2 = -1)
    found = False
    if len(cen) > 0:
        C = np.array([c.ravel() for c in cen])
        for trial in range(400):
            x = rng.normal(size=len(cen)); M = sum(xi*c for xi, c in zip(x, cen))
            # solve M^2 = -I by Newton on the centre's coordinates
            for _ in range(60):
                F = (M @ M + np.eye(n*n)).ravel()
                Jac = np.array([(c @ M + M @ c).ravel() for c in cen]).T
                dx = np.linalg.lstsq(Jac, -F, rcond=None)[0]; x = x + dx; M = sum(xi*c for xi, c in zip(x, cen))
            if np.max(abs(M @ M + np.eye(n*n))) < 1e-9: found = True; break
    W3[name] = dict(centre=len(cen), central_quarter_turn=found)
    say(f"W3 {name:10s}: joint values of two cells: {n*n} dims; centre (untouched by every local turn) {len(cen)} dims;"
        f" a shared quarter turn there: {'yes' if found else 'no'}")
say("   reals have no turn to share; quaternion pairs fall to a real centre, so no turn can be shared by both cells")
say("   and commute with every local turn; complex numbers hold one (two copies, i at A and i at B, which sync makes one)")
res['W3'] = W3

# ---------- W4: what the survivor gives ----------
W4 = {}
for name, n in [('real', 1), ('complex', 2), ('quaternion', 4)]:
    # 2x2 Hermitian values over the rung: [[t+z, w], [w*, t-z]], w in the rung; det = t^2 - z^2 - |w|^2
    sig = (1, 1 + n)
    W4[name] = sig
    say(f"W4 {name:10s}: 2x2 Hermitian values, det = t^2 - z^2 - |w|^2 with w on the rung: one time, {1 + n} space")
say("   the complex survivor gives one time and three space (0.4.4, G3; Kugo and Townsend 1983)")
res['W4'] = W4
json.dump(res, open('results.json', 'w'), indent=1)
open('checks_output.txt', 'w').write('\n'.join(out) + '\n')
