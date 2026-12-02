"""Find each net's own critical temperature with the heat-bath tool (mc.py): the ratio
R = <m^4>/<m^2>^2 for a small and a large net crosses at Tc.  Stage 1 scans widely at
1000 and 4000 points; stage 2 scans +-5% round the stage-1 crossing at 1000 and 8000.
Writes tc_results.json.  About 15 minutes on 4 cores."""
import json, sys, time
import numpy as np
from multiprocessing import Pool
import nets, mc

NETS = ['sc', 'bcc', 'fcc', 'delaunay', 'rgg6', 'rgg12', 'sw02', 'sw10']

def cross(Ts, Rs, Rl):
    d = np.array(Rs) - np.array(Rl)            # small net's R minus large net's R
    for a in range(len(Ts) - 1):
        if d[a] * d[a + 1] <= 0 and d[a] != d[a + 1]:
            return Ts[a] + (Ts[a + 1] - Ts[a]) * d[a] / (d[a] - d[a + 1])
    return None

def scan(name, sizes, Ts, therm, meas, seed):
    out = {}
    for n in sizes:
        N, A, col = nets.build(name, n, seed)
        out[n] = dict(N=N, deg=A.nnz / N, R=[], m2=[])
        for k, T in enumerate(Ts):
            R, m2 = mc.binder(A, col, T, therm, meas, seed * 100 + k)
            out[n]['R'].append(R); out[n]['m2'].append(m2)
    return out

def one(name):
    t0 = time.time()
    N, A, _ = nets.build(name, 1000, 1); z = A.nnz / N
    T1 = list(np.round(z / 2 * np.linspace(0.55, 1.0, 10), 4))
    s1 = scan(name, [1000, 4000], T1, 200, 600, 1)
    c1 = cross(T1, s1[1000]['R'], s1[4000]['R'])
    T2 = list(np.round(c1 * np.linspace(0.95, 1.05, 7), 4))
    s2 = scan(name, [1000, 8000], T2, 400, 2000, 2)
    c2 = cross(T2, s2[1000]['R'], s2[8000]['R'])
    print(f"{name}: links {z:.2f}, stage-1 Tc {c1}, Tc {c2}  ({time.time()-t0:.0f}s)", flush=True)
    return name, dict(links=z, T1=T1, s1=s1, c1=c1, T2=T2, s2=s2, Tc=c2)

if __name__ == '__main__':
    with Pool(4) as p:
        res = dict(p.map(one, NETS, chunksize=1))
    json.dump(res, open('tc_results.json', 'w'), default=float)
