"""4.4.29.33.3.1 control: the same 96 x 96 x 8 lossless net with NO wound pair (all clocks start together), warmed to
heat 1.0 and 1.5, tracked with the same band measure as runs.py. Whatever band it shows is thermal noise, the floor
against which the paired runs are read. About 90 seconds. Writes control_results.json."""
import json, math
import numpy as np
from runs import L, LZ, dt, force, band
out = {}
for h, seed in ((1.0, 9), (1.5, 9)):
    th = np.zeros((L, L, LZ)); v = np.random.default_rng(seed).normal(0, math.sqrt(2 * h), th.shape); f = force(th)
    rows = []
    for n in range(round(300 / dt) + 1):
        if n % round(20 / dt) == 0:
            w, m = band(th)
            rows.append(dict(t=n * dt, heat=float((v ** 2).mean()), width=float(np.median(w)), paired=float((w > 0).mean())))
        v += 0.5 * dt * f; th += dt * v; f = force(th); v += 0.5 * dt * f
    out[str(h)] = rows
    print(h, [(r['t'], r['width'], r['paired']) for r in rows], flush=True)
json.dump(out, open('control_results.json', 'w'), indent=0)
