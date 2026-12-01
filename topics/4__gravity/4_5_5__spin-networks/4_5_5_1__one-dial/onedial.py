"""Library for 4.5.5.1, why only one complex dial? Small numpy helpers, no state.

Number systems on the sky. A two-dimensional unital algebra is x + y·u with u² = s: s = -1 complex, s = +1
split-complex, s = 0 dual. The quaternions are the four-dimensional division algebra. On the sky (the projective
line over the algebra) the motions that keep one axis fixed, the two points 0 and ∞, are z -> p·z·q⁻¹; their
generators are z -> x·z - z·y. For a commutative algebra that is multiplication by one element, the law's lift.
"""
import numpy as np


# ------------------------------------------------------------------ algebras as multiplication tables
def algebra(name):
    """Return (basis names, structure constants T) with e_i e_j = sum_k T[i, j, k] e_k."""
    if name in ("C", "split", "dual"):
        s = {"C": -1.0, "split": 1.0, "dual": 0.0}[name]
        T = np.zeros((2, 2, 2))
        T[0, 0, 0] = 1; T[0, 1, 1] = 1; T[1, 0, 1] = 1; T[1, 1, 0] = s
        return ["1", "u"], T
    if name == "R":
        return ["1"], np.ones((1, 1, 1))
    if name == "H":
        T = np.zeros((4, 4, 4))
        tbl = {(0, 0): (1, 0), (0, 1): (1, 1), (0, 2): (1, 2), (0, 3): (1, 3),
               (1, 0): (1, 1), (1, 1): (-1, 0), (1, 2): (1, 3), (1, 3): (-1, 2),
               (2, 0): (1, 2), (2, 1): (-1, 3), (2, 2): (-1, 0), (2, 3): (1, 1),
               (3, 0): (1, 3), (3, 1): (1, 2), (3, 2): (-1, 1), (3, 3): (-1, 0)}
        for (i, j), (sg, k) in tbl.items():
            T[i, j, k] = sg
        return ["1", "i", "j", "k"], T
    raise ValueError(name)


def mul(T, x, y):
    return np.einsum("i,j,ijk->k", x, y, T)


def left(T, x):
    """Matrix of z -> x z (columns = images of basis vectors)."""
    n = T.shape[0]
    return np.array([mul(T, x, np.eye(n)[j]) for j in range(n)]).T


def right(T, y):
    n = T.shape[0]
    return np.array([mul(T, np.eye(n)[j], y) for j in range(n)]).T


def span_dim(mats, tol=1e-9):
    M = np.array([m.ravel() for m in mats])
    return int(np.sum(np.linalg.svd(M, compute_uv=False) > tol))


def basis_of_span(mats, tol=1e-9):
    M = np.array([m.ravel() for m in mats])
    U, S, Vt = np.linalg.svd(M)
    r = int(np.sum(S > tol)); n = mats[0].shape[0]
    return [Vt[i].reshape(n, n) for i in range(r)]


def axis_algebra(name):
    """Generators z -> x z - z y of the motions fixing 0 and ∞, as real matrices (a basis)."""
    _, T = algebra(name)
    n = T.shape[0]
    gens = [left(T, e) for e in np.eye(n)] + [-right(T, e) for e in np.eye(n)]
    return basis_of_span(gens)


def is_abelian(B, tol=1e-9):
    return all(np.abs(a @ b - b @ a).max() < tol for a in B for b in B)


def trace_form(B):
    return np.array([[np.trace(a @ b) for b in B] for a in B])


def turn_count(B, tol=1e-9):
    """How many independent turns (directions where the trace form is negative: closed orbits)."""
    ev = np.linalg.eigvalsh(trace_form(B))
    return int(np.sum(ev < -tol))


def zero_divisor_directions(name, n_dir=3600, tol=1e-9):
    """Directions x on the unit circle (2D algebras) where z -> x z is not invertible: the law's walls."""
    _, T = algebra(name)
    if T.shape[0] != 2:
        return 0
    th = np.linspace(0, np.pi, n_dir, endpoint=False) + 1e-7
    det = np.array([np.linalg.det(left(T, np.array([np.cos(t), np.sin(t)]))) for t in th])
    return int(np.sum(np.sign(det[:-1]) != np.sign(det[1:])) + np.sum(np.abs(det) < tol))


def idempotents(name):
    """Nontrivial idempotents e (e² = e, e ≠ 0, 1) of a 2D algebra: they split the law into two."""
    _, T = algebra(name)
    s = T[1, 1, 0] if T.shape[0] == 2 else None
    if s is None or s <= 0:
        return []
    b = 1 / (2 * np.sqrt(s))
    return [np.array([0.5, b]), np.array([0.5, -b])]


def nilpotents(name):
    _, T = algebra(name)
    if T.shape[0] == 2 and T[1, 1, 0] == 0:
        return [np.array([0.0, 1.0])]
    return []


def law(T, k, a, b):
    """a ∘ b = a + b + k·a·b with the product taken as (k a) b."""
    return a + b + mul(T, mul(T, k, a), b)


def so_gen(m, i, j):
    X = np.zeros((m, m)); X[i, j] = 1; X[j, i] = -1
    return X


def rot(m, i, j, t):
    R = np.eye(m); c, s = np.cos(t), np.sin(t)
    R[i, i] = c; R[j, j] = c; R[i, j] = -s; R[j, i] = s
    return R


def timelike_components(p, q):
    """Components of {Q > 0} for Q = t1² + .. + tp² - x1² - .. - xq² (p time directions): 2 if p = 1, else 1.
    Shown by a path: for p ≥ 2 the circle cos θ e1 + sin θ e2 stays timelike and joins e1 to -e1; for p = 1 the
    time coordinate never vanishes on the timelike set, so its sign separates past from future."""
    if p == 0:
        return 0
    if p == 1:
        return 2
    return 1


SYSTEMS = ["R", "C", "split", "dual", "H"]
SPACETIME = {"R": "2 + 1", "C": "3 + 1", "split": "2 + 2", "dual": "degenerate", "H": "5 + 1", "O": "9 + 1"}
