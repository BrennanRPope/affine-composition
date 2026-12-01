"""Tools for 4.5.5, Penrose's spin networks: from angles to distances.

Everything here is standard SU(2) recoupling (Racah 1942, Penrose 1971, Ponzano and Regge 1968)
and Lie algebra; the page says which readings are ours. numpy and sympy only.
"""
from fractions import Fraction as Fr
import bisect
import numpy as np
from sympy import Rational, sqrt
from sympy.physics.wigner import wigner_6j

HALF = Rational(1, 2)


# ---------------------------------------------------------------- Penrose's experiment
def transfer_prob(a, b, c, up=True):
    """Spin a and spin b are coupled to total c. Take one unit (spin 1/2) off a and add it to b.
    Return the chance that b goes up to b + 1/2 (or down, up=False). Exact, from the 6j symbol:
    ((a-1/2, 1/2)a, b)c  ->  (a-1/2, (1/2, b)b')c."""
    a, b, c = Rational(a), Rational(b), Rational(c)
    bp = b + HALF if up else b - HALF
    w = wigner_6j(a - HALF, HALF, a, b, c, bp)
    return (2 * a + 1) * (2 * bp + 1) * w ** 2


def transfer_prob_closed(a, b, c):
    """Closed form found here for the same chance: (b + c - a + 1)(a + c - b) / (2a(2b + 1))."""
    a, b, c = Fr(a), Fr(b), Fr(c)
    return (b + c - a + 1) * (a + c - b) / (2 * a * (2 * b + 1))


def transfer_prob_geometry(a, b, c):
    """The same chance as plain 3D geometry: (1 + cos θ)/2, θ the angle between two sides of a
    triangle with sides A = a, B = b + 1/2 and C = c + 1/2 (lengths are spin + 1/2; a is the
    length of spin a - 1/2, the giver after it has given)."""
    A, B, C = Fr(a), Fr(b) + Fr(1, 2), Fr(c) + Fr(1, 2)
    cos = (C * C - A * A - B * B) / (2 * A * B)
    return (1 + cos) / 2


def transfer_prob_classical(a, b, c):
    """The classical vector picture with lengths a, b, c (no +1/2): (1 + cos θ)/2."""
    cos = (c * c - a * a - b * b) / (2 * a * b)
    return (1 + cos) / 2


def admissible(a, b, c):
    a, b, c = Fr(a), Fr(b), Fr(c)
    return (abs(a - b) <= c <= a + b) and ((a + b + c).denominator == 1)


# ---------------------------------------------------------------- spin matrices
def spin_half_ops(n):
    """J_x, J_y, J_z for each of n spin-1/2 units on the 2^n space."""
    sx = np.array([[0, 1], [1, 0]], complex) / 2
    sy = np.array([[0, -1j], [1j, 0]], complex) / 2
    sz = np.array([[1, 0], [0, -1]], complex) / 2
    I = np.eye(2)
    ops = []
    for i in range(n):
        site = []
        for s in (sx, sy, sz):
            m = np.array([[1]], complex)
            for j in range(n):
                m = np.kron(m, s if j == i else I)
            site.append(m)
        ops.append(site)
    return ops


def singlet_space(ops):
    """Orthonormal basis of total spin 0 among the units."""
    n = len(ops)
    Jt = [sum(ops[i][a] for i in range(n)) for a in range(3)]
    J2 = sum(J @ J for J in Jt)
    w, v = np.linalg.eigh(J2)
    return v[:, np.abs(w) < 1e-9]


def triple_product(ops, i, j, l):
    """J_i · (J_j × J_l), the volume operator of a four-valent node (up to a constant)."""
    e = np.zeros((3, 3, 3))
    e[0, 1, 2] = e[1, 2, 0] = e[2, 0, 1] = 1
    e[0, 2, 1] = e[2, 1, 0] = e[1, 0, 2] = -1
    Q = 0
    for a in range(3):
        for b in range(3):
            for c in range(3):
                if e[a, b, c]:
                    Q = Q + e[a, b, c] * ops[i][a] @ ops[j][b] @ ops[l][c]
    return Q


# ---------------------------------------------------------------- Ponzano and Regge
def tet_from_6j(j):
    """Edge lengths (spin + 1/2) for {j1 j2 j3; j4 j5 j6}: j1 = P1P2, j2 = P2P3, j3 = P1P3,
    j4 = P3P4, j5 = P1P4, j6 = P2P4. Returns lengths keyed by vertex pair."""
    l = [float(x) + 0.5 for x in j]
    return {(0, 1): l[0], (1, 2): l[1], (0, 2): l[2], (2, 3): l[3], (0, 3): l[4], (1, 3): l[5]}


def tet_coords(L):
    """3D vertices from the six edge lengths (classical multidimensional scaling)."""
    D = np.zeros((4, 4))
    for (i, j), v in L.items():
        D[i, j] = D[j, i] = v * v
    G = np.array([[(D[0, i] + D[0, j] - D[i, j]) / 2 for j in range(4)] for i in range(4)])
    w, v = np.linalg.eigh(G)
    if w.min() < -1e-9 * max(1.0, w.max()):
        return None                      # no Euclidean tetrahedron: the classically forbidden region
    w = np.clip(w, 0, None)
    idx = np.argsort(w)[::-1][:3]
    return v[:, idx] * np.sqrt(w[idx])


def tet_volume_angles(L):
    """Volume and exterior dihedral angle at each edge (π minus the angle between the faces)."""
    P = tet_coords(L)
    if P is None:
        return 0.0, None
    V = abs(np.linalg.det(np.array([P[1] - P[0], P[2] - P[0], P[3] - P[0]]))) / 6
    ext = {}
    for (i, j) in L:
        k, l = [m for m in range(4) if m not in (i, j)]
        e = P[j] - P[i]
        e = e / np.linalg.norm(e)
        u = (P[k] - P[i]) - np.dot(P[k] - P[i], e) * e
        w = (P[l] - P[i]) - np.dot(P[l] - P[i], e) * e
        inner = np.arccos(np.clip(np.dot(u, w) / np.linalg.norm(u) / np.linalg.norm(w), -1, 1))
        ext[(i, j)] = np.pi - inner
    return V, ext


def ponzano_regge(j):
    """{6j} ≈ cos(Σ (j_e + 1/2) θ_e + π/4) / sqrt(12 π V)."""
    L = tet_from_6j(j)
    V, ext = tet_volume_angles(L)
    if ext is None or V < 1e-9:
        return float('nan')
    phase = sum(L[e] * ext[e] for e in L) + np.pi / 4
    return np.cos(phase) / np.sqrt(12 * np.pi * V)


def six_j(j):
    return float(wigner_6j(*[Rational(x) for x in j]))


# ---------------------------------------------------------------- the sky
def mobius(g, z):
    return (g[0, 0] * z + g[0, 1]) / (g[1, 0] * z + g[1, 1])


def sky_to_vec(z):
    """Stereographic coordinate ζ to a unit direction (Penrose and Rindler's convention)."""
    r2 = abs(z) ** 2
    return np.array([2 * z.real, 2 * z.imag, r2 - 1]) / (r2 + 1)


def cross_ratio(z1, z2, z3, z4):
    return (z1 - z3) * (z2 - z4) / ((z1 - z4) * (z2 - z3))


def rand_su2(rng):
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    a, b = q[0] + 1j * q[1], q[2] + 1j * q[3]
    return np.array([[a, -np.conj(b)], [b, np.conj(a)]])


def rand_sl2c(rng):
    g = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    return g / np.sqrt(np.linalg.det(g))


# ---------------------------------------------------------------- signature
def so_pq_basis(p, q):
    n = p + q
    eta = np.diag([1.0] * p + [-1.0] * q)
    B = []
    for i in range(n):
        for j in range(i + 1, n):
            X = np.zeros((n, n))
            X[i, j] = 1
            X[j, i] = -eta[i, i] * eta[j, j]
            # X^T eta + eta X = 0
            B.append(X)
    return B


def centroid(basis):
    """Linear maps T on the algebra that commute with every ad_X (its centroid)."""
    d = len(basis)
    M = np.array([b.ravel() for b in basis]).T
    pinv = np.linalg.pinv(M)

    def coords(X):
        return pinv @ X.ravel()

    ad = []
    for X in basis:
        ad.append(np.array([coords(X @ Y - Y @ X) for Y in basis]).T)
    rows = []
    I = np.eye(d)
    for A in ad:
        # T A - A T = 0  ->  (A^T ⊗ I - I ⊗ A) vec(T) = 0 (column-major vec)
        rows.append(np.kron(A.T, I) - np.kron(I, A))
    S = np.vstack(rows)
    u, s, vt = np.linalg.svd(S)
    null = vt[np.where(s < 1e-9)[0]]
    return [v.reshape(d, d, order='F') for v in null]


def has_complex_structure(cent):
    """Does the centroid hold a J with J² = −1? (Then the algebra is one complex algebra.)"""
    d = cent[0].shape[0]
    I = np.eye(d)
    if len(cent) < 2:
        return False
    # centroid is commutative here; find T independent of I and test its minimal polynomial
    for T in cent:
        c = np.trace(T) / d
        R = T - c * I
        if np.linalg.norm(R) < 1e-8:
            continue
        R2 = R @ R
        # R² = λ I for a 2-dimensional centroid
        lam = np.trace(R2) / d
        if np.linalg.norm(R2 - lam * I) < 1e-6 and lam < -1e-9:
            return True
    return False


# ---------------------------------------------------------------- causal sets
def longest_chain_1p1(N, rng):
    """N points sprinkled in a 1+1 causal diamond: in light-cone coordinates the order is
    'both coordinates larger', so the longest chain is the longest increasing subsequence."""
    u = rng.random(N)
    v = rng.random(N)
    seq = v[np.argsort(u)]
    tails = []
    for x in seq:
        i = bisect.bisect_left(tails, x)
        if i == len(tails):
            tails.append(x)
        else:
            tails[i] = x
    return len(tails)
