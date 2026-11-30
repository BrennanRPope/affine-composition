"""0.4.5 The law across the Lie families: small checks of what the literature already says.

Each check is a few matrix products (numpy), well under a second. Known results are labelled with
their source in README.md; these checks only confirm the computable parts on random examples.
"""
import numpy as np

rng = np.random.default_rng(45)
results = []


def check(name, ok, detail=""):
    results.append((name, bool(ok)))
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  ({detail})" if detail else ""))


def lift(A, k):  # the law's slope m = I + kA
    return np.eye(len(A)) + k * A


def circ(A, B, k):  # the law a o_k b = a + b + k ab
    return A + B + k * A @ B


def law_inv(A, k):  # inverse in the law: -A (I + kA)^-1
    return -A @ np.linalg.inv(lift(A, k))


def cayley(A, k):  # (I + kA)(I - kA)^-1
    I = np.eye(len(A))
    return (I + k * A) @ np.linalg.inv(I - k * A)


def expm(A):  # scaling and squaring with a Taylor series (no scipy)
    s = max(0, int(np.ceil(np.log2(max(np.linalg.norm(A, 1), 1e-300)))) + 1)
    X = A / 2**s
    E, T = np.eye(len(A), dtype=A.dtype), np.eye(len(A), dtype=A.dtype)
    for j in range(1, 20):
        T = T @ X / j
        E = E + T
    for _ in range(s):
        E = E @ E
    return E


k = 0.7

# 1. The law on matrices is the multiplication of slopes (ring theory's circle operation).
A, B = rng.normal(size=(2, 4, 4))
check("slopes multiply: (I+kA)(I+kB) = I + k(A o B)",
      np.allclose(lift(A, k) @ lift(B, k), lift(circ(A, B, k), k)))

# 2. y = Mx + b with M = I + kA, b = A: composing the maps is the law (affine group = G x| V).
X = rng.normal(size=(4, 4))
f = lambda A, X: lift(A, k) @ X + A
check("maps x -> (I+kA)x + A compose as the law", np.allclose(f(A, f(B, X)), f(circ(A, B, k), X)))

# 3. The bare lift I + kA leaves the group: for antisymmetric A it is orthogonal only to first order.
n = 5
S = rng.normal(size=(n, n)); S = S - S.T
L = lift(S, k)
err = np.linalg.norm(L.T @ L - np.eye(n))
check("bare lift I + kA of so(5) is not orthogonal; the miss is exactly -k^2 A^2",
      err > 1e-3 and np.allclose(L.T @ L - np.eye(n), -k**2 * S @ S), f"miss {err:.3f}")

# 4. The Cayley transform is the law's own construction: lift of  A o (law inverse of -A).
check("Cayley_k(A) = lift(A o inv(-A)) on random 4x4",
      np.allclose(cayley(A, k), lift(circ(A, law_inv(-A, k), k), k)))

# 5. Classical families: Cayley sends the algebra into the group.
def is_orth(Q, G):
    return np.allclose(Q.T @ G @ Q, G)

check("so(5) -> SO(5)", is_orth(cayley(S, k), np.eye(n)) and np.isclose(np.linalg.det(cayley(S, k)), 1))
eta = np.diag([1.0, -1, -1])                       # so(1,2): A^T eta + eta A = 0
Y = rng.normal(size=(3, 3)); Bo = np.linalg.solve(eta, Y - Y.T)  # A = eta^-1 (antisym)
check("so(1,2) -> SO(1,2) (boosts included)", np.allclose(Bo.T @ eta + eta @ Bo, 0) and is_orth(cayley(Bo, k), eta))
J = np.block([[np.zeros((2, 2)), np.eye(2)], [-np.eye(2), np.zeros((2, 2))]])
Hs = rng.normal(size=(4, 4)); Hs = Hs + Hs.T; Sp = np.linalg.solve(J, Hs)   # sp(4,R): A = J^-1 (sym)
check("sp(4,R) -> Sp(4,R)", is_orth(cayley(Sp, k), J))
Z = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); U = Z - Z.conj().T
Cu = cayley(U, k)
check("u(3) -> U(3)", np.allclose(Cu.conj().T @ Cu, np.eye(3)))

# 6. The special unitary family already breaks: su(2) stays in SU(2), su(3) leaves SU(3).
def su(m):
    Z = rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m)); W = Z - Z.conj().T
    return W - np.trace(W) / m * np.eye(m)

d2 = np.linalg.det(cayley(su(2), k)); d3 = np.linalg.det(cayley(su(3), k))
check("su(2): det Cayley = 1", np.isclose(d2, 1), f"det {d2:.4f}")
check("su(3): det Cayley != 1 (lands in U(3), not SU(3))", abs(d3 - 1) > 1e-3, f"det {d3:.4f}")
# why: a weight i*theta goes to angle 2 arctan(k theta), and arctan does not add
a, b = 0.9, 1.3
phase = 2 * (np.arctan(k * a) + np.arctan(k * b) - np.arctan(k * (a + b)))
d = np.linalg.det(cayley(np.diag([1j * a, 1j * b, -1j * (a + b)]), k))
check("su(3) torus: det = exp(i*2[atan(ka)+atan(kb)-atan(k(a+b))])", np.isclose(d, np.exp(1j * phase)))
d0 = np.linalg.det(cayley(np.diag([1j * a, -1j * a, 0]), k))
check("su(3) torus with a zero weight: det = 1 (where Cayley still works)", np.isclose(d0, 1))

# 7. The wall: compact so(3) never meets it for real k; a boost generator meets it at k = 1/lambda.
ev = np.linalg.eigvals(S)
check("compact so(5): eigenvalues imaginary, I - kA never singular for real k", np.allclose(ev.real, 0))
K1 = np.array([[0.0, 1, 0], [1, 0, 0], [0, 0, 0]])   # boost generator in so(1,2), eigenvalues 0, +-1
check("boost generator: wall det(I - kK) = 0 at k = 1", np.isclose(np.linalg.det(np.eye(3) - 1.0 * K1), 0))

# 8. Exceptional G2 = automorphisms of the octonions. Cayley lands in SO(7) but not in G2.
# Octonion product from the Fano plane triples (e_i e_j = e_k for each cyclic triple).
triples = [(1, 2, 3), (1, 4, 5), (1, 7, 6), (2, 4, 6), (2, 5, 7), (3, 4, 7), (3, 6, 5)]
T = np.zeros((8, 8, 8))
for i in range(8):
    T[0, i, i] = T[i, 0, i] = 1
for i in range(1, 8):
    T[i, i, 0] = -1
for (i, j, l) in triples:
    for (p, q, r) in [(i, j, l), (j, l, i), (l, i, j)]:
        T[p, q, r] = 1; T[q, p, r] = -1
mul = lambda x, y: np.einsum("i,j,ijk->k", x, y, T)
E = np.eye(8)
alt_ok = all(np.allclose(mul(mul(x, x), y), mul(x, mul(x, y))) for x, y in rng.normal(size=(5, 2, 8)))
check("octonion table is alternative (sanity)", alt_ok)
# derivations D (8x8, D e0 = 0): D(xy) = D(x)y + xD(y) for all basis pairs -> linear system in 64 unknowns
rows = []
for i in range(8):
    for j in range(8):
        for c in range(8):  # component c of D(e_i e_j) - D(e_i) e_j - e_i D(e_j)
            r = np.zeros((8, 8))
            r[c, :] += T[i, j, :]                       # D(e_i e_j): sum_m T[i,j,m] D[c,m]
            r[:, i] -= T[:, j, c]                       # D(e_i) e_j: sum_p D[p,i] T[p,j,c]
            r[:, j] -= T[i, :, c]                       # e_i D(e_j): sum_q D[q,j] T[i,q,c]
            rows.append(r.ravel())
M = np.array(rows)
_, sv, Vt = np.linalg.svd(M)
null = Vt[np.sum(sv > 1e-9):]
check("derivations of the octonions: dimension 14 (= dim G2)", len(null) == 14, f"dim {len(null)}")
D = (rng.normal(size=len(null)) @ null).reshape(8, 8)
D = D / np.linalg.norm(D)
aut_err = lambda Q: max(np.linalg.norm(Q @ mul(E[i], E[j]) - mul(Q @ E[i], Q @ E[j])) for i in range(8) for j in range(8))
check("exp(2kD) is an automorphism (in G2)", aut_err(expm(2 * k * D)) < 1e-9)
C = cayley(D, k)
check("Cayley_k(D) is orthogonal (in SO(7)) ...", np.allclose(C.T @ C, np.eye(8)) and np.isclose(np.linalg.det(C), 1))
e = aut_err(C)
check("... but not an automorphism (outside G2)", e > 1e-3, f"miss {e:.3f}")
# the miss starts at order k^3, where Cayley and exp(2kD) first differ
ks = np.array([0.02, 0.04, 0.08])
errs = np.array([aut_err(cayley(D, kk)) for kk in ks])
slope = np.polyfit(np.log(ks), np.log(errs), 1)[0]
check("G2 miss grows like k^3 (Cayley = exp to second order)", abs(slope - 3) < 0.2, f"slope {slope:.2f}")

npass = sum(ok for _, ok in results)
print(f"\n{npass} of {len(results)} checks pass")
