"""One-time runs for 6.2.9.3.1 (about 8 minutes on four cores). Writes runs_results.json."""
import json, sys, os
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from momentum import run, relax, cost, pair, charges, toward, meets  # noqa: E402

L = 225
TIMES = [5, 10, 20, 40, 80, 160, 320, 640, 1280, 2560]
GAMMAS = [0.0, 0.02, 0.2]
SEEDS = [1, 2, 3, 4]
RELEASE = [12, 14, 16, 18, 20, 24]
KICKS = [0.2, 0.4, 0.6, 0.7, 0.8, 0.9]


def at_rest(_):
    th0 = relax(pair(L, 1, 14))
    w0 = np.zeros_like(th0)
    th, w, _ = run(th0, w0, 0.0, 1000)
    return {'before': np.argwhere(charges(th0) != 0).tolist(), 'after': np.argwhere(charges(th) != 0).tolist(),
            'cost_before': cost(th0, w0), 'cost_after': cost(th, w), 'max_rate': float(np.abs(w).max())}


def release(r):
    th = pair(L, 1, r)
    return r, meets(th, np.zeros_like(th), 0.0, 1500)


def kick(v):
    th = pair(L, 1, 60)
    w = toward(L, 60, v)
    path = []
    for k in range(31):
        q = np.argwhere(charges(th) == 1)
        path.append([5 * k, float(q[0][0]) if len(q) else None])
        if not len(q):
            break
        th, w, _ = run(th, w, 0.0, 5)
    return v, path


def gas(args):
    gamma, seed = args
    rng = np.random.default_rng(seed)
    th = rng.uniform(-np.pi, np.pi, (L, L))
    w = np.zeros_like(th)
    res = {'n': {}, 'heat': {}}

    def rec(T, th_, w_):
        res['n'][T] = int(np.abs(charges(th_)).sum())
        res['heat'][T] = float((w_ ** 2).mean())
    run(th, w, gamma, TIMES[-1], TIMES, rec)
    return gamma, seed, res


if __name__ == '__main__':
    out = {'L': L, 'times': TIMES, 'gammas': GAMMAS, 'seeds': SEEDS}
    with Pool(4) as pool:
        out['at_rest'] = pool.map(at_rest, [0])[0]
        out['release'] = pool.map(release, RELEASE, chunksize=1)
        out['kick'] = pool.map(kick, KICKS, chunksize=1)
        print('pairs done', out['release'], flush=True)
        g = {}
        for gamma, seed, res in pool.imap(gas, [(gm, s) for gm in GAMMAS for s in SEEDS], chunksize=1):
            g.setdefault(str(gamma), {})[seed] = res
        out['gas'] = g
    json.dump(out, open('runs_results.json', 'w'), indent=1)
    print('saved')
