"""4.4.29.34.2: how hot does the clock net get from the starts the axioms suggest?

Lossless x = 2 net (Verlet), unit clocks on an L^3 periodic grid, cost 1 - cos per
link, unit inertia.  Starts: clocks at rest with turns drawn uniformly from
(-A*pi, A*pi).  A = 1 is "no shared zero": every clock's turn independent.
Tracks the temperature read from the rates (mean squared rate), the link cost per
cell, the overall agreement |m| and the share of plaquettes with a kept turn.
Writes runs_results.json.
"""
import json, math, sys, time
import numpy as np
dt = 0.05
def force(th):
    f = np.zeros_like(th)
    for ax in range(3):
        f += np.sin(np.roll(th, -1, ax) - th) + np.sin(np.roll(th, 1, ax) - th)
    return f
def link_cost(th):
    return sum((1 - np.cos(np.roll(th, -1, ax) - th)).mean() for ax in range(3))
def vort(th):
    w = lambda d: (d + math.pi) % (2 * math.pi) - math.pi
    d1 = w(np.roll(th, -1, 0) - th); d2 = w(np.roll(th, -1, 1) - th)
    c = d1 + w(np.roll(np.roll(th, -1, 0), -1, 1) - np.roll(th, -1, 0)) - w(np.roll(np.roll(th, -1, 1), -1, 0) - np.roll(th, -1, 1)) - d2
    return float((np.abs(c) > 1).mean())
def run(L, A, T_end, seed, every=200):
    rng = np.random.default_rng(seed)
    th = rng.uniform(-A * math.pi, A * math.pi, (L, L, L)); v = np.zeros_like(th)
    f = force(th); rows = []
    for n in range(int(T_end / dt) + 1):
        if n % every == 0:
            K = 0.5 * (v ** 2).mean(); U = link_cost(th)
            rows.append(dict(t=n * dt, T=float((v ** 2).mean()), U=float(U), E=float(K + U),
                             m=float(abs(np.exp(1j * th).mean())), vort=vort(th)))
        v += 0.5 * dt * f; th += dt * v; f = force(th); v += 0.5 * dt * f
    return rows
if __name__ == '__main__':
    out = {'dt': dt, 'runs': []}
    plan = [(24, 1.0, 1500, s) for s in (1, 2)] + [(32, 1.0, 1500, 3)] + [(24, A, 600, 4) for A in (0.5, 0.7, 0.85)]
    for L, A, T_end, s in plan:
        t0 = time.time()
        rows = run(L, A, T_end, s)
        out['runs'].append(dict(L=L, A=A, seed=s, rows=rows))
        r = rows[-1]
        print(f"L={L} A={A} seed={s}: T={r['T']:.3f} U={r['U']:.3f} E drift={(r['E']-rows[1]['E'])/rows[1]['E']:+.2e} m={r['m']:.3f} vort={r['vort']:.4f}  ({time.time()-t0:.0f}s)", flush=True)
    json.dump(out, open('runs_results.json', 'w'))
