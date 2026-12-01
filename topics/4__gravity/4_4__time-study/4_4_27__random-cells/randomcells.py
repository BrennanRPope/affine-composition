"""The self-writing log on randomly placed cells (a causal-set sprinkling in 1+1): helpers for checks.py and figures.py.

On the grid of 4.4.20 every cell is the top of exactly one small causal diamond (bottom x, sides a and b, top z), and
the log writes z by the law and its undo: L(z) o_k L(x) = L(a) o_k L(b). In lifts m = 1 + k*L that is
m(z) m(x) = m(a) m(b); in psi = ln m it is psi(z) + psi(x) = psi(a) + psi(b).

On randomly placed events the same small diamonds exist: an order interval [x, z] holding exactly two events, which
are unrelated to each other (Rideout and Sorkin's and Benincasa and Dowker's building block). This file finds them and
tries three ways of writing the log on them.
"""
import sys
import numpy as np

sys.setrecursionlimit(100000)

def sprinkle(n, rng, L=1.0):
    """n events placed at random (Poisson-like, fixed n) in a causal diamond; coordinates are light-line u, v."""
    return rng.uniform(0, L, (n, 2))

def grid(n):
    """The log's own grid: events at whole light-line coordinates (the even sites of 4.4.20, rotated)."""
    return np.array([(i, j) for i in range(n) for j in range(n)], float)

def order(P, weak=False):
    """M[x, z]: x is in the past of z."""
    u, v = P[:, 0], P[:, 1]
    if weak:   # on the grid, events on the same light line are related
        M = (u[:, None] <= u[None, :]) & (v[:, None] <= v[None, :])
        np.fill_diagonal(M, False)
        return M
    return (u[:, None] < u[None, :]) & (v[:, None] < v[None, :])

def diamonds(M):
    """All small diamonds (x, a, b, z): x before z with exactly two events between, a and b unrelated."""
    Mi = M.astype(np.float32)
    C = Mi @ Mi
    xs, zs = np.nonzero(M & (np.abs(C - 2) < 0.5))
    out = []
    for x, z in zip(xs, zs):
        y = np.nonzero(M[x] & M[:, z])[0]
        if not (M[y[0], y[1]] or M[y[1], y[0]]):
            out.append((x, y[0], y[1], z))
    return np.array(out, dtype=int).reshape(-1, 4)

def links_per_event(M):
    Mi = M.astype(np.float32)
    return (M & ((Mi @ Mi) < 0.5)).sum(axis=1)

def volume(P, D):
    """Spacetime area of each diamond's bounding interval (light-line extents multiplied)."""
    return (P[D[:, 3], 0] - P[D[:, 0], 0]) * (P[D[:, 3], 1] - P[D[:, 0], 1])

def all_rule_freedom(D, n):
    """Rule 1: every small diamond obeys the law. Number of free values left (null space of the linear system in psi)."""
    A = np.zeros((len(D), n))
    for r, (x, a, b, z) in enumerate(D):
        A[r, x] += 1; A[r, z] += 1; A[r, a] -= 1; A[r, b] -= 1
    s = np.linalg.svd(A, compute_uv=False)
    return n - int((s > 1e-9 * s[0]).sum())

def smallest_choice(P, D, end=3):
    """Rule 2: each event picks its smallest diamond, as top (end=3, writing forward) or as bottom (end=0, backward)."""
    vol = volume(P, D)
    best = {}
    for r in np.argsort(vol)[::-1]:
        best[D[r, end]] = r
    return best

def matching(P, D, n):
    """Rule 3: a one-to-one pairing, each event the top of at most one chosen diamond and the bottom of at most one,
    as many as possible (Kuhn's augmenting paths, smaller diamonds tried first). Returns {top: row}."""
    vol = volume(P, D)
    adj = [[] for _ in range(n)]
    for r in np.argsort(vol):
        adj[D[r, 0]].append((D[r, 3], r))
    mt = {}
    def aug(x, seen):
        for z, r in adj[x]:
            if z in seen:
                continue
            seen.add(z)
            if z not in mt or aug(D[mt[z], 0], seen):
                mt[z] = r
                return True
        return False
    for x in range(n):
        aug(x, set())
    return mt

def write_forward(P, D, chosen, k, start):
    """Run the log forward with the law: each chosen top z gets L(z) from L(z) o L(x) = L(a) o L(b).
    start: values for every event (only the unwritten ones are used). Returns the written values."""
    L = start.copy()
    order_ = np.argsort(P.sum(axis=1))           # birth order: by time t = (u + v)/2 (any order keeping the past first works)
    for z in order_:
        if z in chosen:
            x, a, b, _ = D[chosen[z]]
            m = (1 + k * L[a]) * (1 + k * L[b]) / (1 + k * L[x])
            L[z] = (m - 1) / k
    return L

def undo_backward(P, D, chosen, k, final):
    """Run it backward: each chosen bottom x gets L(x) from the same diamond, L(x) o L(z) = L(a) o L(b).
    final: values known at the start of the backward run (only the events that are no chosen bottom are used)."""
    bottom_of = {D[r, 0]: r for r in chosen.values()}
    L = final.copy()
    for x in np.argsort(P.sum(axis=1))[::-1]:
        if x in bottom_of:
            _, a, b, z = D[bottom_of[x]]
            m = (1 + k * L[a]) * (1 + k * L[b]) / (1 + k * L[z])
            L[x] = (m - 1) / k
    return L

def boost(P, eta):
    return np.c_[P[:, 0] * np.exp(eta), P[:, 1] * np.exp(-eta)]

def interior(P, lo=0.25, hi=0.75):
    return (P[:, 0] > lo) & (P[:, 0] < hi) & (P[:, 1] > lo) & (P[:, 1] < hi)

# ---------------------------------------------------------------- exact arithmetic: the law on integers mod a prime
PRIME = 2_147_483_647

def law_mod(k, a, b, p=PRIME):
    return (a + b + k * a * b) % p

def write_forward_mod(P, D, chosen, k, start, p=PRIME):
    """The log run forward with the law mod p: L(z) is the unique value with L(z) o L(x) = L(a) o L(b)."""
    L = list(start)
    for z in np.argsort(P.sum(axis=1)):
        if z in chosen:
            x, a, b, _ = D[chosen[z]]
            c = law_mod(k, L[a], L[b], p)
            L[z] = (c - L[x]) * pow(1 + k * L[x], -1, p) % p     # the undo: x o y = c  =>  y = (c - x)/(1 + k x)
    return L

def undo_backward_mod(P, D, chosen, k, final, p=PRIME):
    bottom_of = {D[r, 0]: r for r in chosen.values()}
    L = list(final)
    for x in np.argsort(P.sum(axis=1))[::-1]:
        if x in bottom_of:
            _, a, b, z = D[bottom_of[x]]
            c = law_mod(k, L[a], L[b], p)
            L[x] = (c - L[z]) * pow(1 + k * L[z], -1, p) % p
    return L
