"""3.3.3.1 R1: can a few syncing long links keep a random 3D net 3D at large scales?

Base net: points dropped at random in a periodic box (density 1), each joined to every
point within the radius that gives 12 links on average (largest connected piece).
Then p*N extra links are added, each joining two points picked at random anywhere
(long links that sync like any other).  For each p and net size N the mean number of
links between two clocks (from 24 starting clocks) is recorded.  In a 3D net it grows
as N^(1/3); with shortcuts it grows only as ln N once N passes about 1/p (Newman and
Watts 1999).  Writes reach_results.json.  About 3 minutes.
"""
import json, math, time
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, shortest_path

def net(n, p, seed):
    rng = np.random.default_rng(seed); Lb = n ** (1 / 3)
    pts = rng.uniform(0, Lb, (n, 3)); r = (3 * 12 / (4 * math.pi)) ** (1 / 3)
    pr = cKDTree(pts, boxsize=Lb).query_pairs(r, output_type='ndarray')
    A = coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(n, n)); A = A + A.T
    _, lab = connected_components(A); keep = np.where(lab == np.argmax(np.bincount(lab)))[0]
    A = A.tocsr()[keep][:, keep]; N = len(keep)
    m = int(round(p * N))
    if m:
        i = rng.integers(N, size=m); j = rng.integers(N, size=m)
        S = coo_matrix((np.ones(m), (i, j)), shape=(N, N)); A = A + S + S.T
    A = A.tocsr(); A.data[:] = 1
    return N, A

def mean_dist(A, seed, k=24):
    rng = np.random.default_rng(seed + 99)
    D = shortest_path(A, unweighted=True, indices=rng.choice(A.shape[0], k, replace=False))
    return float(D[np.isfinite(D)].mean())

if __name__ == '__main__':
    out = {'sizes': [1000, 4000, 16000, 64000, 256000], 'p': [0, 0.001, 0.01, 0.1], 'rows': []}
    for p in out['p']:
        for n in out['sizes']:
            t0 = time.time(); N, A = net(n, p, 1)
            d = mean_dist(A, 1)
            out['rows'].append(dict(p=p, n=n, N=N, links=A.nnz / N, dist=d))
            print(f"p={p:<6} N={N:>7}  mean links apart {d:7.2f}  ({time.time()-t0:.0f}s)", flush=True)
    json.dump(out, open('reach_results.json', 'w'), indent=1)
