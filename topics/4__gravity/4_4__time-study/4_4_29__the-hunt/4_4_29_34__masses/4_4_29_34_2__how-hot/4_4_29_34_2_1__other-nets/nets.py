"""4.4.29.34.2.1: the clock nets tested.  Each net is a set of points in a periodic
box joined by links; every clock sits on a point, cost 1 - cos per link.

Regular grids: simple cubic (6 neighbours), body-centred (8), face-centred (12).
Random nets: points dropped uniformly at random (Poisson) in the box, then
  'delaunay'   joined by their Delaunay triangulation (no knob, about 15.5 links each);
  'rgg6', 'rgg12'  joined to every point within a radius set for 6 or 12 links on
                   average (a random geometric graph; the radius is a knob), largest
                   connected piece kept.
  'sw02', 'sw10'   brain-like (small-world): the Delaunay net with 2% or 10% of its
                   links moved to join a uniformly random far point instead (Watts and
                   Strogatz 1998), so mostly short links plus a few long ones, all
                   syncing.  Axiom 4 says long threads carry no sync, so this is the
                   reading it rules out (C73), run to see what it would do.
  'cut10'          the same 10% moved onto axiom-4 threads instead: they carry no sync,
                   so the clock net sees the Delaunay net with those links gone.
build(name, n, seed) returns (N, A, colours): A a symmetric 0/1 sparse matrix,
colours a list of index arrays, no two linked points sharing one.
"""
import math
import numpy as np
from scipy.spatial import cKDTree, Delaunay
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

def _lattice(kind, L):
    base = {'sc': [(0, 0, 0)], 'bcc': [(0, 0, 0), (.5, .5, .5)],
            'fcc': [(0, 0, 0), (.5, .5, 0), (.5, 0, .5), (0, .5, .5)]}[kind]
    g = np.stack(np.meshgrid(*[np.arange(L)] * 3, indexing='ij'), -1).reshape(-1, 3)
    pts = np.concatenate([g + np.array(b) for b in base]).astype(float)
    r = {'sc': 1.0, 'bcc': math.sqrt(3) / 2, 'fcc': math.sqrt(2) / 2}[kind]
    pairs = cKDTree(pts, boxsize=L).query_pairs(r * 1.0001, output_type='ndarray')
    return len(pts), pairs

def _delaunay(n, seed):
    rng = np.random.default_rng(seed); Lb = n ** (1 / 3)
    p = rng.uniform(0, Lb, (n, 3))
    sh = np.stack(np.meshgrid(*[[-1, 0, 1]] * 3, indexing='ij'), -1).reshape(-1, 3)
    tiled = np.concatenate([p + s * Lb for s in sh]); idx = np.tile(np.arange(n), len(sh))
    centre = np.repeat((sh == 0).all(1), n)
    simp = Delaunay(tiled).simplices
    e = set()
    for a in range(4):
        for b in range(a + 1, 4):
            i, j = simp[:, a], simp[:, b]
            keep = centre[i] | centre[j]
            for u, v in zip(idx[i[keep]], idx[j[keep]]):
                if u != v: e.add((min(u, v), max(u, v)))
    return n, np.array(sorted(e))

def _rgg(n, deg, seed):
    rng = np.random.default_rng(seed); Lb = n ** (1 / 3)
    p = rng.uniform(0, Lb, (n, 3))
    r = (3 * deg / (4 * math.pi)) ** (1 / 3)        # density 1: mean links = (4/3) pi r^3
    pairs = cKDTree(p, boxsize=Lb).query_pairs(r, output_type='ndarray')
    A = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    _, lab = connected_components(A + A.T)
    big = np.argmax(np.bincount(lab)); keep = np.where(lab == big)[0]
    new = -np.ones(n, int); new[keep] = np.arange(len(keep))
    ok = (new[pairs[:, 0]] >= 0) & (new[pairs[:, 1]] >= 0)
    return len(keep), np.stack([new[pairs[ok, 0]], new[pairs[ok, 1]]], 1)

def _colour(N, pairs):
    nb = [[] for _ in range(N)]
    for i, j in pairs: nb[i].append(j); nb[j].append(i)
    c = -np.ones(N, int)
    for i in np.argsort([-len(x) for x in nb]):
        used = {c[j] for j in nb[i]}
        k = 0
        while k in used: k += 1
        c[i] = k
    return [np.where(c == k)[0] for k in range(c.max() + 1)]

def _rewire(N, pairs, frac, seed):
    rng = np.random.default_rng(seed + 1000)
    pairs = pairs.copy(); have = {tuple(p) for p in pairs}
    for k in rng.choice(len(pairs), int(frac * len(pairs)), replace=False):
        i = pairs[k, rng.integers(2)]
        while True:
            j = int(rng.integers(N)); e = (min(i, j), max(i, j))
            if j != i and e not in have: break
        have.discard(tuple(pairs[k])); have.add(e); pairs[k] = e
    return pairs

def build(name, n, seed=0):
    if name.startswith('cut'):
        N, pairs = _delaunay(n, seed)
        rng = np.random.default_rng(seed + 1000)
        pairs = np.delete(pairs, rng.choice(len(pairs), int(int(name[3:]) / 100 * len(pairs)), replace=False), 0)
    elif name.startswith('sw'):
        N, pairs = _delaunay(n, seed); pairs = _rewire(N, pairs, int(name[2:]) / 100, seed)
    elif name in ('sc', 'bcc', 'fcc'):
        L = round((n / {'sc': 1, 'bcc': 2, 'fcc': 4}[name]) ** (1 / 3))
        N, pairs = _lattice(name, L)
    elif name == 'delaunay':
        N, pairs = _delaunay(n, seed)
    else:
        N, pairs = _rgg(n, int(name[3:]), seed)
    A = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(N, N))
    A = (A + A.T).tocsr(); A.data[:] = 1.0
    return N, A, _colour(N, pairs)

def ball_dimension(A, starts=40, seed=0):
    """How a net's points spread out by links: the mean number within r links of a
    point, r = 1 to 8, and the growth exponent log2(count(4)/count(2)), read before
    the counts fill an 8000-point net: about 3 for a random 3D net (2.4 for the
    cubic grid, short of 3 because its small balls are lumpy), and larger for a net
    whose long links make it grow faster than any 3D space."""
    from scipy.sparse.csgraph import shortest_path
    rng = np.random.default_rng(seed); N = A.shape[0]
    D = shortest_path(A, unweighted=True, indices=rng.choice(N, starts, replace=False))
    c = [float((D <= r).sum(1).mean()) for r in range(1, 9)]
    return c, float(np.log2(c[3] / c[1]))
