"""Small helpers for the fractals-through-the-operation page (1.5.5).

A law element a at dial k acts on x as  a o_k x = a + x + k*a*x = (1 + k*a)*x + a,
an affine map with slope m = 1 + k*a (the lift) and shift b = a. Every such map fixes the
wall -1/k. Here a map is stored as (m, p): its slope and its wall (fixed point), so
f(x) = p + m*(x - p), and its dial is k = -1/p (k = 0 for a pure shift, p at infinity).
Works for real or complex numbers; matrices get their own helpers below.
"""
import itertools
import numpy as np


def law(a, b, k):
    return a + b + k * a * b


def law_map(a, k):
    """(slope, wall) of the map x -> a o_k x."""
    return 1 + k * a, -1 / k


def from_mb(m, b):
    """Every affine map m x + b with b != 0 is a law element: a = b at k = (m - 1)/b."""
    return b, (m - 1) / b


def apply(mp, x):
    m, p = mp
    return p + m * (x - p)


def compose(f, g):
    """(f o g) as (slope, wall). The new wall is a weighted average of the two walls."""
    m1, p1 = f
    m2, p2 = g
    m = m1 * m2
    p = ((1 - m1) * p1 + m1 * (1 - m2) * p2) / (1 - m)
    return m, p


def word_walls(maps, n):
    """Walls (fixed points) of every composite of n maps: the fractal's address points."""
    out = []
    for w in itertools.product(range(len(maps)), repeat=n):
        f = maps[w[0]]
        for i in w[1:]:
            f = compose(f, maps[i])
        out.append(f[1])
    return np.array(out)


def level_points(maps, n, seed=0.0):
    """Images of one point under every word of length n (all 'addresses' to depth n)."""
    pts = np.array([seed], dtype=complex if any(np.iscomplexobj(np.asarray(p)) for _, p in maps) else float)
    for _ in range(n):
        pts = np.concatenate([apply(f, pts) for f in maps])
    return pts


def box_count(pts, eps):
    pts = np.asarray(pts)
    if np.iscomplexobj(pts):
        pts = np.stack([pts.real, pts.imag], axis=1)
    if pts.ndim == 1:
        pts = pts[:, None]
    return len(np.unique(np.floor(pts / eps).astype(np.int64), axis=0))


def box_dim(pts, e1, e2):
    return np.log(box_count(pts, e2) / box_count(pts, e1)) / np.log(e1 / e2)


# --- matrix level: A o_K X = A + X + A K X (K a matrix dial). Wall: X = -K^-1.
def mat_law_map(A, K):
    n = A.shape[0]
    return (lambda X: A + X + A @ K @ X), np.eye(n) + A @ K
