"""Is it the square grid that pins the pair? (0.8, part 2.)

The same +1/-1 pair as C75 and knockout.py, now in 3D, where a kept turn is a line: two
straight lines along z (one turning each way), r apart, in a periodic box 64 x 64 x 4 at
one clock per unit volume. Every axiom in, sync only (x = 1), the cost 1 - cos per link.

Nets:
  cubic      the simple cubic grid (6 links each), the 3D version of C75's square grid
  delaunay   random points joined by their Delaunay triangulation (no knob, about 15.5
             links each), as in 4.4.29.34.2.1; two random draws
Update: theta_i += dt * sum_j sin(theta_j - theta_i), dt = 0.4 / (largest degree).
A run "meets" when the cost falls below 5% of its start, is "stuck" when the cost falls by
less than 1e-6 over 100 time units, and is "open" at t = 3000.
"""
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
from scipy.spatial import Delaunay

LX, LZ = 64, 4
DISTANCES = [6, 8, 10, 12, 14, 16, 20, 24]
TMAX, WINDOW = 3000.0, 100.0


def cubic():
    g = np.stack(np.meshgrid(np.arange(LX), np.arange(LX), np.arange(LZ), indexing='ij'), -1).reshape(-1, 3)
    pts = g.astype(float) + 0.5
    idx = np.arange(len(g)).reshape(LX, LX, LZ)
    e = []
    for ax in range(3):
        e.append(np.stack([idx.ravel(), np.roll(idx, -1, ax).ravel()], 1))
    return pts, np.concatenate(e)


def delaunay(seed):
    rng = np.random.default_rng(seed)
    n = LX * LX * LZ
    box = np.array([LX, LX, LZ], float)
    p = rng.uniform(0, 1, (n, 3)) * box
    sh = np.stack(np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1], indexing='ij'), -1).reshape(-1, 3)
    tiled = np.concatenate([p + s * box for s in sh])
    idx = np.tile(np.arange(n), len(sh))
    centre = np.repeat((sh == 0).all(1), n)
    simp = Delaunay(tiled).simplices
    pairs = []
    for a in range(4):
        for b in range(a + 1, 4):
            i, j = simp[:, a], simp[:, b]
            keep = centre[i] | centre[j]
            u, v = idx[i[keep]], idx[j[keep]]
            pairs.append(np.stack([np.minimum(u, v), np.maximum(u, v)], 1))
    e = np.unique(np.concatenate(pairs), axis=0)
    return p, e[e[:, 0] != e[:, 1]]


def net(name):
    return cubic() if name == 'cubic' else delaunay(int(name[-1]))


def start(pts, r):
    c, o = LX / 2, 0.37
    x, y = pts[:, 0], pts[:, 1]
    return np.arctan2(y - c - o, x - (c - r / 2 + o)) - np.arctan2(y - c - o, x - (c + r / 2 + o))


def run(args):
    name, r = args
    pts, e = net(name)
    i, j = e[:, 0], e[:, 1]
    n = len(pts)
    deg = np.bincount(i, minlength=n) + np.bincount(j, minlength=n)
    dt = 0.4 / deg.max()
    th = start(pts, r)
    cost = lambda: float((1 - np.cos(th[j] - th[i])).sum())
    c0 = cost()
    t, last_t, last_c, trace = 0.0, 0.0, c0, [(0.0, c0)]
    outcome = 'open'
    while t < TMAX:
        s = np.sin(th[j] - th[i])
        th = th + dt * (np.bincount(i, s, n) - np.bincount(j, s, n))
        t += dt
        if t - last_t >= WINDOW:
            c = cost()
            trace.append((round(t, 2), c))
            if c < 0.05 * c0:
                outcome = 'meets'; break
            if last_c - c < 1e-6:
                outcome = 'stuck'; break
            last_t, last_c = t, c
    # where the line cores sit at the end: local cost per point, summed over z, on the x axis row
    local = np.bincount(i, 1 - np.cos(th[j] - th[i]), n) + np.bincount(j, 1 - np.cos(th[j] - th[i]), n)
    band = np.abs(pts[:, 1] - LX / 2) < 2
    hist, edges = np.histogram(pts[band, 0], bins=LX, range=(0, LX), weights=local[band])
    return dict(net=name, r0=r, outcome=outcome, t=round(t, 2), c0=c0, c_end=cost(), mean_degree=float(deg.mean()),
                dt=dt, trace=trace, profile=hist.tolist())


if __name__ == '__main__':
    t0 = time.time()
    jobs = [(nm, r) for r in DISTANCES for nm in ('cubic', 'delaunay0', 'delaunay1')]
    with Pool(4) as pool:
        res = pool.map(run, jobs, chunksize=1)
    out = dict(box=[LX, LX, LZ], tmax=TMAX, window=WINDOW, distances=DISTANCES, seconds=round(time.time() - t0, 1), runs=res)
    Path(__file__).with_name('nets3d_results.json').write_text(json.dumps(out, indent=1))
    for x in res:
        print(f"{x['net']:10s} r0={x['r0']:3d} deg={x['mean_degree']:.1f}  {x['outcome']:6s} t={x['t']}  cost {x['c0']:.1f} -> {x['c_end']:.1f}")
    print('seconds', out['seconds'])
