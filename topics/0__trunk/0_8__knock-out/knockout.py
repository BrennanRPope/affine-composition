"""Knock out the axioms one at a time and rerun the frozen-particle test (0.8).

The test is C75's (6.2.9.3): a +1 and a -1 kept turn started r0 cells apart on the
clock net, every cell syncing toward its neighbours (gradient flow, the sync cost
1 - cos per link). With every axiom in, pairs 11 or fewer cells apart meet and pairs
12 or more apart stop dead.

Each run changes exactly one thing:
  base      all axioms (x = 1), C75's setup
  vec2      the same net written as unit 2-vectors (a consistency check: must equal base)
  shared h  axiom 2 out: a shared clock, every clock also pulled toward one zero, strength h
  nosync    axiom 3 out: no sync, nothing pulls
  real      axioms 6 and 7 out, real values: the clock is a plain number (no wrap), cost (dθ)²/2
  quat      axioms 6 and 7 out, quaternion values: unit 4-vectors (unit quaternions)
Axiom 5 (x = 2, momentum) was rerun in 6.2.9.3.1 (C78); axiom 4's threads are not
used by this net; axiom 1 cannot be removed without removing the clock (see README).

A run ends one of three ways: "meets" (no kept turn left, or for vectors the cost
falls below 1, under a fifth of what any pair here costs), "stuck" (the cost stops
falling: less than 1e-9 drop over 2000 steps) or "open" (neither by t = 4000).
"""
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1].parent
                       / '6__big-problems/6_2_9__granularity-dial/6_2_9_3__particles-on-dial'))
from particles import pair, charges, wrap  # noqa: E402

L = 128
RATE, DT = 0.1, 0.1            # move per step = RATE * pull (C75: COEF * P), time per step
TMAX, EVERY = 4000.0, 2000
DISTANCES = [4, 6, 8, 10, 11, 12, 14, 16, 20, 24]
SHARED_H = [0.001, 0.003, 0.01]


def nb(a):
    return [np.roll(a, s, ax) for ax in (0, 1) for s in (1, -1)]


def cost_angle(th, h=0.0):
    c = (2 - np.cos(np.roll(th, -1, 0) - th) - np.cos(np.roll(th, -1, 1) - th)).sum()
    return c + h * (1 - np.cos(th)).sum()


def cost_real(th):
    return 0.5 * ((np.roll(th, -1, 0) - th) ** 2 + (np.roll(th, -1, 1) - th) ** 2).sum()


def cost_vec(s):
    return (2 - (np.roll(s, -1, 0) * s).sum(-1) - (np.roll(s, -1, 1) * s).sum(-1)).sum()


def to_vec(th, n, rng):
    s = np.zeros(th.shape + (n,))
    s[..., 0], s[..., 1] = np.cos(th), np.sin(th)
    if n > 2:                                   # a whisper off the plane so the extra directions can be used
        s[..., 2:] = 1e-3 * rng.standard_normal(th.shape + (n - 2,))
    return s / np.linalg.norm(s, axis=-1, keepdims=True)


def run(args):
    kind, h, r0 = args
    rng = np.random.default_rng(r0)
    th = pair(L, 1, r0)
    if kind in ('vec2', 'quat'):
        s = to_vec(th, 2 if kind == 'vec2' else 4, rng)
        cost = lambda: cost_vec(s)
    elif kind == 'real':
        cost = lambda: cost_real(th)
    else:
        cost = lambda: cost_angle(th, h)
    c0, t, k, c_old, trace = cost(), 0.0, 0, None, []
    while t < TMAX - 1e-9:
        if kind in ('base', 'shared'):
            p = sum(np.sin(x - th) for x in nb(th))
            th = th + RATE * (p - h * np.sin(th))
        elif kind == 'real':
            th = th + RATE * sum(x - th for x in nb(th))
        elif kind in ('vec2', 'quat'):
            f = sum(nb(s))
            f = f - (f * s).sum(-1, keepdims=True) * s      # the pull along the sphere
            s = s + RATE * f
            s /= np.linalg.norm(s, axis=-1, keepdims=True)
        # nosync: nothing pulls, nothing changes
        t += DT
        k += 1
        if k % 200 == 0:
            trace.append((round(t, 3), float(cost())))
        gone = (cost() < 1.0) if kind in ('vec2', 'quat', 'real') else not np.abs(charges(th)).any()
        if gone:
            return dict(kind=kind, h=h, r0=r0, outcome='meets', t=round(t, 3), c0=c0, trace=trace)
        if k % EVERY == 0:
            c = cost()
            if c_old is not None and c_old - c < 1e-9:
                return dict(kind=kind, h=h, r0=r0, outcome='stuck', t=round(t, 3), c0=c0, c_end=c, trace=trace)
            c_old = c
    return dict(kind=kind, h=h, r0=r0, outcome='open', t=TMAX, c0=c0, c_end=float(cost()), trace=trace)


def jobs():
    out = []
    for r0 in DISTANCES:
        out += [('base', 0.0, r0), ('vec2', 0.0, r0), ('nosync', 0.0, r0),
                ('real', 0.0, r0), ('quat', 0.0, r0)]
        out += [('shared', h, r0) for h in SHARED_H]
    return out


if __name__ == '__main__':
    t0 = time.time()
    with Pool(4) as pool:
        res = pool.map(run, jobs(), chunksize=1)
    out = dict(L=L, rate=RATE, dt=DT, tmax=TMAX, distances=DISTANCES, shared_h=SHARED_H,
               seconds=round(time.time() - t0, 1), runs=res)
    Path(__file__).with_name('runs_results.json').write_text(json.dumps(out, indent=1))
    for r in res:
        print(f"{r['kind']:7s} h={r['h']:<6} r0={r['r0']:3d}  {r['outcome']:6s} t={r['t']}")
    print('seconds', out['seconds'])
