"""One-time runs for 6.2.9.3 (about 5 minutes on four cores). Writes runs_results.json."""
import json, sys
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, '.')
from particles import charges, view, enclosed, energy, run_fine, run_engine, meet_time, P

L = 225
TIMES = [5, 10, 20, 40, 80, 160, 320, 640, 1280, 2560]
BS = [3, 5, 9, 15, 25, 45]
SEEDS = list(range(1, 9))
T0 = 20
ENGINE_BS = [3, 5, 9]
ENGINE_TIMES = [40, 80, 160, 320, 640, 1280, 2560]
EDGE_TIMES = [20, 80, 640]
EDGE_BS = [5, 9, 15, 25]


def edge_distance(q, b):
    """For each coarse plaquette: distance from its loop to the nearest fine particle, over b."""
    c, n = (b - 1) // 2, L // b
    pts = np.argwhere(q != 0) + 0.5
    out = np.full((n, n), np.inf)
    for I in range(n):
        dx = (pts[:, 0] - (b * I + c)) % L
        for J in range(n):
            dy = (pts[:, 1] - (b * J + c)) % L
            inside = (dx < b) & (dy < b)
            din = np.minimum(np.minimum(dx, b - dx), np.minimum(dy, b - dy))
            ex = np.where(dx < b, 0, np.minimum(dx - b, L - dx))
            ey = np.where(dy < b, 0, np.minimum(dy - b, L - dy))
            out[I, J] = np.where(inside, din, np.hypot(ex, ey)).min() if len(pts) else np.inf
    return out / b


def gas(seed):
    snap = run_fine(L, seed, TIMES)
    res = {'n': {}, 'E': {}, 'view': {}, 'edge': {}, 'engine': {}}
    for T, th in snap.items():
        q = charges(th)
        res['n'][T] = int(np.abs(q).sum())
        res['E'][T] = float(energy(th))
        res['view'][T] = {}
        for b in BS:
            v, z = view(th, b)
            res['view'][T][b] = {'n': int(np.abs(charges(v)).sum()), 'E': float(energy(v)),
                                 'z': float(z.mean())}
        if T in EDGE_TIMES:
            res['edge'][T] = {}
            for b in EDGE_BS:
                v, _ = view(th, b)
                ok = charges(v) == enclosed(q, b)
                d = edge_distance(q, b)
                res['edge'][T][b] = {'far': int((d >= 0.5).sum()), 'far_bad': int((~ok & (d >= 0.5)).sum()),
                                     'near': int((d < 0.5).sum()), 'near_bad': int((~ok & (d < 0.5)).sum())}
    for b in ENGINE_BS:
        v, _ = view(snap[T0], b)
        eng = run_engine(v, b, T0, ENGINE_TIMES, seed)
        res['engine'][b] = {T: int(np.abs(charges(th)).sum()) for T, th in eng.items()}
    return seed, res


def every_turn(seed):
    snap = run_fine(L, seed, [40, 160, 640], p=1)
    return seed, {T: int(np.abs(charges(th)).sum()) for T, th in snap.items()}


def pin(args):
    b, cells = args
    return b, cells, meet_time(L, b, cells * b, tmax=4000 * b * b)


if __name__ == '__main__':
    out = {'L': L, 'P': P, 'times': TIMES, 'bs': BS, 't0': T0, 'seeds': SEEDS}
    with Pool(4) as pool:
        pins = pool.map(pin, [(b, c) for b in (1, 3, 5) for c in (8, 9, 10, 11, 12, 13, 14)], chunksize=1)
        out['pin'] = [[b, c, t] for b, c, t in pins]
        print('pin', out['pin'], flush=True)
        out['gas'] = {s: r for s, r in pool.imap(gas, SEEDS, chunksize=1)}
        print('gas done', flush=True)
        out['every_turn'] = {s: r for s, r in pool.imap(every_turn, SEEDS[:4], chunksize=1)}
    json.dump(out, open('runs_results.json', 'w'), indent=1,
              default=lambda x: None if not np.isfinite(x) else x)
    print('saved')
