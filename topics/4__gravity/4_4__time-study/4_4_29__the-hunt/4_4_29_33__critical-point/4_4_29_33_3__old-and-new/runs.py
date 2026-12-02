"""4.4.29.33.3: are today's level kept-turn counts frozen, or made and unmade?

A level count (O4, O5 of checks.py) could hide a frozen set. This run looks at which faces carry a kept turn.
Same net as 4.4.29.34.2: lossless x = 2 (Verlet, dt = 0.05), unit clocks on a 24^3 periodic grid, cost 1 - cos per
link, unit inertia, clocks at rest with turns drawn uniformly from (-A*pi, A*pi). A control adds loss gamma, applied
as e^(-gamma*dt/2) on each half kick, as on 6.2.9.3.1. At t = 300 the signed kept turn on every face (all three
planes) is recorded; at later times we count the share of those faces that still carry the same kept turn.
A frozen net keeps 1; a net that makes and unmakes them falls toward the share of faces pierced at all.
Writes runs_results.json (about a minute)."""
import json, math, time
import numpy as np
dt, L, T0, LAGS = 0.05, 24, 300.0, (1, 5, 20, 100)
def force(th):
    f = np.zeros_like(th)
    for ax in range(3):
        f += np.sin(np.roll(th, -1, ax) - th) + np.sin(np.roll(th, 1, ax) - th)
    return f
def wrap(d): return (d + math.pi) % (2 * math.pi) - math.pi
def faces(th):
    out = []
    for a, b in ((0, 1), (1, 2), (2, 0)):
        p = np.roll(th, -1, a); q = np.roll(p, -1, b); r = np.roll(th, -1, b)
        c = wrap(p - th) + wrap(q - p) + wrap(r - q) + wrap(th - r)
        out.append(np.rint(c / (2 * math.pi)).astype(int))
    return np.stack(out)
def run(A, gamma, seed):
    rng = np.random.default_rng(seed)
    th = rng.uniform(-A * math.pi, A * math.pi, (L, L, L)); v = np.zeros_like(th)
    fac = math.exp(-gamma * dt / 2); f = force(th)
    marks = {round(T0 / dt): 'ref'} | {round((T0 + g) / dt): g for g in LAGS}
    ref, res = None, {}
    for n in range(max(marks) + 1):
        if n in marks:
            q = faces(th)
            if marks[n] == 'ref':
                ref = q; res['T'] = float((v ** 2).mean()); res['density'] = float((q != 0).mean())
            else:
                held = (ref != 0)
                res[f'keep_{marks[n]}'] = float((q[held] == ref[held]).mean()) if held.any() else None
        v = fac * (v + 0.5 * dt * f); th += dt * v; f = force(th); v = fac * v + 0.5 * dt * f
    return res
if __name__ == '__main__':
    out = {'L': L, 'dt': dt, 't_ref': T0, 'lags': LAGS, 'runs': []}
    for A, gamma, seed in ((1.0, 0.0, 11), (0.5, 0.0, 12), (1.0, 0.2, 13)):
        t0 = time.time(); r = run(A, gamma, seed) | {'A': A, 'gamma': gamma, 'seed': seed}
        out['runs'].append(r); print(r, f'({time.time()-t0:.0f}s)', flush=True)
    json.dump(out, open('runs_results.json', 'w'), indent=1)
