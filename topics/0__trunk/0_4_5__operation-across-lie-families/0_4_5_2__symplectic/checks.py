"""0.4.5.2 The law on the symplectic family Sp(2n) (type C_n): small checks.

Law a o_k b = a + b + k*ab; element a is the map x -> (1 + k a) x + a (slope m = 1 + k a, intercept b = a).
sp(2n) = Hamiltonian matrices A = J S (S symmetric); Sp(2n) = {M : M^T J M = J}.
Each check is a few small matrix products (numpy), well under a second in all. Known results are
labelled with their sources in README.md; these checks confirm the computable parts on examples.
"""
import json
import numpy as np

rng = np.random.default_rng(451)
k = 0.7
results = []


def check(name, ok, detail=""):
    results.append({"name": name, "pass": bool(ok), "detail": detail})
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  ({detail})" if detail else ""))


def Jm(n):
    Z, I = np.zeros((n, n)), np.eye(n)
    return np.block([[Z, I], [-I, Z]])


def ham(n):  # random Hamiltonian matrix, an element of sp(2n)
    S = rng.normal(size=(2 * n, 2 * n))
    return Jm(n) @ (S + S.T) / 2


def in_sp_alg(A, n):
    return np.allclose(A.T @ Jm(n) + Jm(n) @ A, 0)


def in_Sp(M, n, tol=1e-9):
    return np.linalg.norm(M.T @ Jm(n) @ M - Jm(n)) < tol


def law(A, B, k=k):
    return A + B + k * A @ B


def lift(A, k=k):
    return np.eye(len(A)) + k * A


def undo(A, k=k):  # the law's inverse of A: -A (I + kA)^-1
    return -A @ np.linalg.inv(lift(A, k))


def cayley(A, k=k):
    I = np.eye(len(A))
    return (I + k * A) @ np.linalg.inv(I - k * A)


def expm(A):
    s = max(0, int(np.ceil(np.log2(max(np.linalg.norm(A, 1), 1e-300)))) + 1)
    X, E, T = A / 2**s, np.eye(len(A)), np.eye(len(A))
    for j in range(1, 22):
        T = T @ X / j
        E = E + T
    for _ in range(s):
        E = E @ E
    return E


# ---------------- A. The law with a in sp(2n)
A2, B2 = ham(2), ham(2)
check("sp(4): slopes multiply, (I+kA)(I+kB) = I + k(A o B)", np.allclose(lift(A2) @ lift(B2), lift(law(A2, B2))))
miss = lift(A2).T @ Jm(2) @ lift(A2) - Jm(2)
check("bare lift I + kA leaves Sp(4); the miss is exactly k^2 A^T J A",
      np.allclose(miss, k**2 * A2.T @ Jm(2) @ A2) and np.linalg.norm(miss) > 0.1, f"|miss| {np.linalg.norm(miss):.3f}")
A1 = ham(1)
check("sp(2) = sl(2): det(I + kA) = 1 + k^2 det A (the bare lift's area miss)",
      np.isclose(np.linalg.det(lift(A1)), 1 + k**2 * np.linalg.det(A1)) and np.isclose(np.trace(A1), 0))
check("sp(4) is not closed under the law (A o B leaves sp(4)) ...", not in_sp_alg(law(A2, B2), 2))
check("... but the law's commutator A o B - B o A = k[A,B] stays in sp(4)",
      np.allclose(law(A2, B2) - law(B2, A2), k * (A2 @ B2 - B2 @ A2)) and in_sp_alg(A2 @ B2 - B2 @ A2, 2))
check("Cayley (I+kA)(I-kA)^-1 lands in Sp(2n) for n = 1, 2, 3",
      all(in_Sp(cayley(ham(n)), n) for n in (1, 2, 3)))
check("Cayley_k(A) is the slope of A o_k undo(-A) (the law builds it)",
      np.allclose(cayley(A2), lift(law(A2, undo(-A2)))))

# Past rank 2 (the Lie map's gap 3): split sp(2n,R) and compact sp(n) up to n = 8
check("split sp(2n,R), n = 3..8: Cayley keeps the symplectic form to rounding",
      all(in_Sp(cayley(ham(n)), n, 1e-8) for n in range(3, 9)))


def compact_sp(n):                                   # quaternionic anti-Hermitian, as 2n x 2n complex
    X = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); X = (X - X.conj().T) / 2
    Y = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); Y = (Y + Y.T) / 2
    return np.block([[X, -Y.conj()], [Y, X.conj()]])


ok = True
for n in range(3, 9):
    A = compact_sp(n)
    M = cayley(A)
    ok &= np.allclose(A.T @ Jm(n) + Jm(n) @ A, 0) and np.allclose(A.conj().T, -A)
    ok &= np.allclose(M.T @ Jm(n) @ M, Jm(n)) and np.allclose(M.conj().T @ M, np.eye(2 * n))
check("compact sp(n), n = 3..8: Cayley lands in Sp(n) = Sp(2n,C) and U(2n) at once", ok)
S3 = rng.normal(size=(6, 6)); S3 = S3 @ S3.T + 6 * np.eye(6)   # positive energy, 3 degrees of freedom
A3 = Jm(3) @ S3
x3 = rng.normal(size=6); M3 = cayley(A3, 0.05); y3 = x3.copy()
for _ in range(1000):
    y3 = M3 @ y3
check("3 degrees of freedom: 1000 law-built midpoint steps keep the energy and the form",
      np.isclose(y3 @ S3 @ y3, x3 @ S3 @ x3, rtol=1e-10) and in_Sp(np.linalg.matrix_power(M3, 1000), 3, 1e-7))

# ---------------- B. The wall
same = all(np.isclose(np.linalg.det(lift(A, kk)), np.linalg.det(lift(-A, kk)))
           for n in (1, 2, 3) for A in [ham(n)] for kk in (0.3, 0.7, 1.9))
R = rng.normal(size=(4, 4))
check("the law's wall det(I+kA)=0 and Cayley's wall det(I-kA)=0 are the same set on all of sp(2n)",
      same and not np.isclose(np.linalg.det(lift(R)), np.linalg.det(lift(-R))), "a random non-Hamiltonian 4x4 fails")
ks = np.linspace(-20, 20, 4001)
w = 1.3
Ae = np.array([[0, w], [-w, 0]])                    # elliptic (det > 0): a rotation generator
check("sp(2) elliptic (det A > 0): no wall for any real k",
      min(abs(np.linalg.det(np.eye(2) - kk * Ae)) for kk in ks) >= 1 - 1e-12)
lam = 2.0
Ah = np.array([[lam, 0], [0, -lam]])                # hyperbolic (det < 0): a squeeze
check("sp(2) hyperbolic (det A = -lam^2): wall at k = +-1/lam",
      np.isclose(np.linalg.det(np.eye(2) - Ah / lam), 0) and np.isclose(np.linalg.det(np.eye(2) + Ah / lam), 0))
Ap = np.array([[0, 1.5], [0, 0]])                   # parabolic (det = 0): a shear
check("sp(2) parabolic (det A = 0): Cayley = I + 2kA = exp(2kA), no wall",
      np.allclose(cayley(Ap), np.eye(2) + 2 * k * Ap) and np.allclose(cayley(Ap), expm(2 * k * Ap)))
ang = np.arctan2(cayley(Ae)[0, 1], cayley(Ae)[0, 0])
check("elliptic Cayley turns by 2 arctan(k w), not k w", np.isclose(ang, 2 * np.arctan(k * w)), f"{ang:.4f} rad")
ok = True
for _ in range(50):                                  # sl(2) as Minkowski space: A = [[a, u+v], [u-v, -a]]
    a, u, v = rng.normal(size=3)
    A = np.array([[a, u + v], [u - v, -a]])
    kk = 1 / np.sqrt(abs(a * a + u * u - v * v)) if a * a + u * u > v * v else None
    if kk is not None:
        ok &= np.isclose(np.linalg.det(np.eye(2) - kk * A), 0)
    ok &= np.isclose(np.linalg.det(A), -(a * a + u * u - v * v))
check("in sl(2) = Minkowski 3-space the wall is the hyperboloid a^2 + u^2 - v^2 = 1/k^2", ok)
al, be = 0.8, 1.1                                    # sp(4) loxodromic quartet +-al +- i be
Dq = np.array([[al, -be], [be, al]])
Aq = np.block([[Dq, np.zeros((2, 2))], [np.zeros((2, 2)), -Dq.T]])
check("sp(4) has a type sp(2) lacks: the quartet +-a+-ib, which never meets the wall",
      in_sp_alg(Aq, 2) and min(np.linalg.det(np.eye(4) - kk * Aq) for kk in ks) > 1e-6)

# ---------------- C. The commutator in the group
A, B = ham(2), ham(2)
errs = []
for e in (0.02, 0.01, 0.005):
    CA, CB = cayley(e * A), cayley(e * B)
    G = CA @ CB @ np.linalg.inv(CA) @ np.linalg.inv(CB)
    errs.append(np.linalg.norm(G - np.eye(4) - 4 * k**2 * e**2 * (A @ B - B @ A)))
slope = np.polyfit(np.log([0.02, 0.01, 0.005]), np.log(errs), 1)[0]
check("group commutator of Cayley images = I + 4k^2[A,B] + O(k^3)", 2.8 < slope < 3.2, f"residual slope {slope:.2f}")

# ---------------- D. The law as a numerical integrator (harmonic oscillator, H = (p^2 + w^2 q^2)/2)
w = 1.0
Aho = np.array([[0, 1], [-w * w, 0]])                # x' = A x, x = (q, p)
h = 0.3
x0 = np.array([1.0, 0.0])
y = x0.copy()
for _ in range(60):                                  # implicit midpoint by fixed-point iteration
    y = x0 + h * Aho @ (x0 + y) / 2
check("one implicit-midpoint step = Cayley with k = h/2", np.allclose(y, cayley(Aho, h / 2) @ x0))
E = lambda x: (x[1] ** 2 + w * w * x[0] ** 2) / 2
check("explicit Euler is the bare lift (k = h); energy grows by 1 + h^2 w^2 every step",
      np.isclose(E(lift(Aho, h) @ x0), (1 + h * h * w * w) * E(x0)))
check("implicit Euler is the slope of undo(-hA); energy shrinks by 1/(1 + h^2 w^2) every step",
      np.allclose(lift(undo(-Aho, h), h), np.linalg.inv(np.eye(2) - h * Aho))
      and np.isclose(E(lift(undo(-Aho, h), h) @ x0), E(x0) / (1 + h * h * w * w)))
check("midpoint = explicit Euler half step after implicit Euler half step (law: A o undo(-A))",
      np.allclose(cayley(Aho, h / 2), lift(Aho, h / 2) @ np.linalg.inv(np.eye(2) - h / 2 * Aho)))
x = x0.copy()
M = cayley(Aho, h / 2)
for _ in range(1000):
    x = M @ x
check("midpoint keeps the energy exactly over 1000 steps; turns 2 arctan(wh/2) per step",
      abs(E(x) - E(x0)) < 1e-12 and np.isclose(-np.arctan2(M[1, 0], M[0, 0]), 2 * np.arctan(w * h / 2)))
lam = 1.5
Ainv = np.array([[0, 1], [lam * lam, 0]])            # inverted pendulum (hyperbolic)
check("integrator wall: the midpoint step is singular at h = 2/lam (the law's wall k = 1/lam)",
      np.isclose(np.linalg.det(np.eye(2) - (2 / lam) / 2 * Ainv), 0))


def mid_pendulum(z, h):                              # nonlinear pendulum H = p^2/2 - cos q
    f = lambda z: np.array([z[1], -np.sin(z[0])])
    y = z.copy()
    for _ in range(80):
        y = z + h * f((z + y) / 2)
    return y


z, d = np.array([1.2, 0.3]), 1e-6
Jac = np.column_stack([(mid_pendulum(z + d * e, 0.4) - mid_pendulum(z - d * e, 0.4)) / (2 * d) for e in np.eye(2)])
check("nonlinear pendulum: the midpoint step map is symplectic (det of Jacobian = 1)",
      np.isclose(np.linalg.det(Jac), 1, atol=1e-7), f"det {np.linalg.det(Jac):.9f}")

# ---------------- E. Heisenberg: the law on strictly upper-triangular matrices
def heis(x, y, z, n=1):                              # (n+2)x(n+2): first row x, last column y, corner z
    N = np.zeros((n + 2, n + 2))
    N[0, 1:n + 1], N[1:n + 1, n + 1], N[0, n + 1] = x, y, z
    return N


N1, N2, N3 = (heis(*rng.normal(size=3)) for _ in range(3))
P = law(N1, N2)
check("law on Heisenberg matrices: corner z = z1 + z2 + k x1 y2, associative",
      np.isclose(P[0, 2], N1[0, 2] + N2[0, 2] + k * N1[0, 1] * N2[1, 2])
      and np.allclose(law(law(N1, N2), N3), law(N1, law(N2, N3))))
check("no wall: I + kN is invertible for every k (N nilpotent, quasi-regular)",
      all(np.isclose(np.linalg.det(lift(N1, kk)), 1) for kk in (-50, -1, 0.7, 1e3)))
xa, ya, xb, yb = rng.normal(size=(4, 2))
Na, Nb = heis(xa, ya, 0, 2), heis(xb, yb, 0, 2)
om = xa @ yb - xb @ ya                               # symplectic form on (x, y) in R^4
C = law(Na, Nb) - law(Nb, Na)
check("H(2): the law's commutator is k * omega(v, w) in the corner, zero elsewhere",
      np.isclose(C[0, 3], k * om) and np.isclose(np.abs(C).sum(), abs(k * om)))
check("k = 0 makes it abelian (the dial k plays hbar)", np.allclose(law(Na, Nb, 0) - law(Nb, Na, 0), 0))


def hprod(g1, g2, k=k):                              # symmetric coordinates t = z - (k/2) x.y
    v1, t1 = g1
    v2, t2 = g2
    n = len(v1) // 2
    om12 = v1[:n] @ v2[n:] - v2[:n] @ v1[n:]
    return v1 + v2, t1 + t2 + k / 2 * om12


def from_mat(N, n):
    x, y = N[0, 1:n + 1], N[1:n + 1, n + 1]
    return np.concatenate([x, y]), N[0, n + 1] - k / 2 * x @ y


g1, g2 = from_mat(Na, 2), from_mat(Nb, 2)
gp = hprod(g1, g2)
gm = from_mat(law(Na, Nb), 2)
check("in symmetric coordinates the law is t1 + t2 + (k/2) omega(v1, v2)",
      np.allclose(gp[0], gm[0]) and np.isclose(gp[1], gm[1]))
Msp = cayley(ham(2))
Mgl = rng.normal(size=(4, 4))
act = lambda M, g: (M @ g[0], g[1])
flat = lambda g: np.append(g[0], g[1])
ok_sp = np.allclose(flat(hprod(act(Msp, g1), act(Msp, g2))), flat(act(Msp, hprod(g1, g2))))
ok_gl = np.allclose(flat(hprod(act(Mgl, g1), act(Mgl, g2))), flat(act(Mgl, hprod(g1, g2))))
check("Sp(4) acts on H(2) by automorphisms of the law; a random GL(4) does not (Jacobi group Sp x| H)",
      ok_sp and not ok_gl)
Ab, b = ham(2), rng.normal(size=4)
Cb, d = ham(2), rng.normal(size=4)
blk = lambda A, b: np.block([[A, b[:, None]], [np.zeros((1, 5))]])
L = law(blk(Ab, b), blk(Cb, d))
check("block law [[A,b],[0,0]] composes as y = (I+kA)x + b: intercept b + d + kAd (Sp(2n) x| R^2n)",
      np.allclose(L[:4, 4], b + d + k * Ab @ d) and np.allclose(L[:4, :4], law(Ab, Cb)))

# ---------------- F. The s dial: sp(2) -> Heisenberg
def brackets(s):                                     # [E,F] = H, [H,E] = 2sE, [H,F] = -2sF
    c = np.zeros((3, 3, 3))                          # basis 0=E, 1=F, 2=H; c[i,j,:] = [e_i, e_j]
    c[0, 1, 2], c[1, 0, 2] = 1, -1
    c[2, 0, 0], c[0, 2, 0] = 2 * s, -2 * s
    c[2, 1, 1], c[1, 2, 1] = -2 * s, 2 * s
    return c


def jacobi_ok(c):
    br = lambda u, v: np.einsum("i,j,ijk->k", u, v, c)
    e = np.eye(3)
    return all(np.allclose(br(e[a], br(e[b_], e[d_])) + br(e[b_], br(e[d_], e[a])) + br(e[d_], br(e[a], e[b_])), 0)
               for a in range(3) for b_ in range(3) for d_ in range(3))


def killing(c):
    ad = np.einsum("ijk->ikj", c)                    # ad(e_i)[k, j]
    return np.array([[np.trace(ad[i] @ ad[j]) for j in range(3)] for i in range(3)])


E_, F_, H_ = np.array([[0, 1], [0, 0]]), np.array([[0, 0], [1, 0]]), np.array([[1, 0], [0, -1]])
check("s = 1 is sp(2) itself: [E,F] = H, [H,E] = 2E in 2x2 matrices",
      np.allclose(E_ @ F_ - F_ @ E_, H_) and np.allclose(H_ @ E_ - E_ @ H_, 2 * E_))
check("Jacobi holds for every s (a one-parameter family of Lie algebras)",
      all(jacobi_ok(brackets(s)) for s in (-1, -0.3, 0, 0.5, 1)))
sig = lambda s: tuple(sorted(int(x) for x in np.sign(np.round(np.linalg.eigvalsh(killing(brackets(s))), 9))))
check("s > 0 and s < 0 are both sp(2) (Killing form nondegenerate, signature 2 + 1 -); no third stop",
      sig(1) == sig(-1) == sig(0.2) == (-1, 1, 1) or sig(1) == sig(-1) == sig(0.2) == (-1, -1, 1),
      f"{sig(1)} {sig(-1)}")
c0 = brackets(0)
check("s = 0 is the Heisenberg algebra: [E,F] = H with H central, Killing form zero",
      np.allclose(c0[2], 0) and np.allclose(c0[:, 2], 0) and c0[0, 1, 2] == 1 and np.allclose(killing(c0), 0))

n_pass = sum(r["pass"] for r in results)
print(f"\n{n_pass} of {len(results)} checks pass")
json.dump(results, open("results.json", "w"), indent=1)
