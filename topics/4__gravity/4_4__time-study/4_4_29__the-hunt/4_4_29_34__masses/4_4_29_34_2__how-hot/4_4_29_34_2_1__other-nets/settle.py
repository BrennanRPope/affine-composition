"""Start each net with no shared zero (every clock's turn drawn uniformly, all at rest)
and run the lossless x = 2 update (leapfrog, dt = 0.05, unit inertia, cost 1 - cos per
link).  The settled temperature is the mean squared rate over the second half.  Also
records the net's effective dimension (nets.ball_dimension).  Writes settle_results.json."""
import json, math, time
import numpy as np
from multiprocessing import Pool
import nets

NETS = ['sc', 'bcc', 'fcc', 'delaunay', 'rgg6', 'rgg12', 'sw02', 'sw10', 'cut10']
dt, T_end, n = 0.05, 600, 8000

def force(th, A):
    return np.cos(th) * (A @ np.sin(th)) - np.sin(th) * (A @ np.cos(th))

def one(args):
    name, seed = args
    t0 = time.time()
    N, A, _ = nets.build(name, n, seed)
    rng = np.random.default_rng(seed + 7)
    th = rng.uniform(-math.pi, math.pi, N); v = np.zeros(N); f = force(th, A)
    rows = []
    for k in range(int(T_end / dt) + 1):
        if k % 100 == 0:
            U = 0.5 * float(np.cos(th) @ (A @ np.cos(th)) + np.sin(th) @ (A @ np.sin(th)))
            U = A.nnz / 2 - U
            rows.append(dict(t=k * dt, T=float((v ** 2).mean()), E=float(0.5 * (v ** 2).sum() + U) / N,
                             m=float(abs(np.exp(1j * th).mean()))))
        v += 0.5 * dt * f; th += dt * v; f = force(th, A); v += 0.5 * dt * f
    half = [r for r in rows if r['t'] >= T_end / 2]
    counts, dim = nets.ball_dimension(A)
    share6 = counts[5] / N
    out = dict(name=name, seed=seed, N=N, links=A.nnz / N, T=float(np.mean([r['T'] for r in half])),
               T_sd=float(np.std([r['T'] for r in half])), m=float(np.mean([r['m'] for r in half])),
               share6=share6, drift=(rows[-1]['E'] - rows[1]['E']) / rows[1]['E'], ball=counts, dim=dim, rows=rows)
    print(f"{name} s{seed}: N {N}, links {out['links']:.2f}, T {out['T']:.3f}, m {out['m']:.3f}, dim {dim:.2f}, within 6 links {share6:.0%}, drift {out['drift']:+.1e} ({time.time()-t0:.0f}s)", flush=True)
    return out

if __name__ == '__main__':
    plan = [(nm, 1) for nm in NETS] + [(nm, 2) for nm in ('delaunay', 'rgg6', 'rgg12')]
    with Pool(4) as p:
        res = p.map(one, plan, chunksize=1)
    json.dump(res, open('settle_results.json', 'w'))
