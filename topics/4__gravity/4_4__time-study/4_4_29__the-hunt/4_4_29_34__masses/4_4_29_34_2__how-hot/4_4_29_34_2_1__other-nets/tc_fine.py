"""Stage 3 for the random nets: finer and steadier critical temperatures.  The ratio R
is averaged over 3 random nets of 1000 points and 2 of 8000 points (different seeds),
500 sweeps to settle and 3000 to measure, at 7 temperatures round the earlier
estimate.  Writes tc_fine_results.json.  About 15 minutes on 4 cores."""
import json, time
import numpy as np
from multiprocessing import Pool
import nets, mc
from tc import cross

RANGES = {'delaunay': (6.5, 7.1), 'rgg6': (1.3, 1.9), 'rgg12': (4.45, 4.85),
          'cut10': (5.8, 6.6), 'sw02': (6.7, 7.3)}

def job(a):
    name, n, seed, T = a
    N, A, col = nets.build(name, n, seed)
    return a, mc.binder(A, col, T, 500, 3000, seed * 1000 + int(T * 100))

if __name__ == '__main__':
    t0 = time.time()
    plan = []
    for name, (lo, hi) in RANGES.items():
        for T in np.round(np.linspace(lo, hi, 7), 4):
            plan += [(name, 1000, s, float(T)) for s in (11, 12, 13)] + [(name, 8000, s, float(T)) for s in (21, 22)]
    plan.sort(key=lambda a: -a[1])                     # big jobs first
    with Pool(4) as p:
        got = p.map(job, plan, chunksize=1)
    res = {}
    for (name, n, seed, T), (R, m2) in got:
        res.setdefault(name, {}).setdefault(str(n), {}).setdefault(str(T), []).append(R)
    out = {}
    for name, d in res.items():
        Ts = sorted(float(t) for t in d['1000'])
        Rs = [float(np.mean(d['1000'][str(t)])) for t in Ts]
        Rl = [float(np.mean(d['8000'][str(t)])) for t in Ts]
        out[name] = dict(T=Ts, R1000=Rs, R8000=Rl, raw=d, Tc=cross(Ts, Rs, Rl))
        print(name, out[name]['Tc'], [round(x, 3) for x in Rs], [round(x, 3) for x in Rl], flush=True)
    json.dump(out, open('tc_fine_results.json', 'w'))
    print(f"{time.time()-t0:.0f}s")
