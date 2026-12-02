"""4.4.29.34.2, H3: the same "no shared zero" start in 2 and 4 dimensions, for
comparison with 3.  Lossless x = 2 net as in runs.py.  Writes runs_dims_results.json.
About a minute."""
import json, math, time
import numpy as np
dt = 0.05
def force(th):
    f = np.zeros_like(th)
    for ax in range(th.ndim):
        f += np.sin(np.roll(th, -1, ax) - th) + np.sin(np.roll(th, 1, ax) - th)
    return f
out = {'runs': []}
for shape, T_end in (((128, 128), 600), ((24, 24, 24), 600), ((12, 12, 12, 12), 600)):
    rng = np.random.default_rng(5)
    th = rng.uniform(-math.pi, math.pi, shape); v = np.zeros_like(th); f = force(th)
    Ts, ms = [], []
    for n in range(int(T_end / dt)):
        v += 0.5 * dt * f; th += dt * v; f = force(th); v += 0.5 * dt * f
        if n * dt > T_end / 2 and n % 50 == 0:
            Ts.append(float((v ** 2).mean())); ms.append(float(abs(np.exp(1j * th).mean())))
    d = len(shape)
    out['runs'].append(dict(d=d, shape=shape, start_cost=float(d), T=float(np.mean(Ts)), Tsd=float(np.std(Ts)), m=float(np.mean(ms))))
    print(d, np.mean(Ts), np.mean(ms), flush=True)
json.dump(out, open('runs_dims_results.json', 'w'))
