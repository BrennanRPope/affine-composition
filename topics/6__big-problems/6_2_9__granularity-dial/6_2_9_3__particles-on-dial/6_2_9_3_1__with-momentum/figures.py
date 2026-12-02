"""Pictures for 6.2.9.3.1: reads runs_results.json (and the parent page's for the sync-only net)."""
import json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

os.makedirs('figures', exist_ok=True)
R = json.load(open('runs_results.json'))
P = json.load(open('../runs_results.json'))
COL = {'0.0': '#d62728', '0.02': '#ff7f0e', '0.2': '#2ca02c'}
NAME = {'0.0': 'momentum, no loss', '0.02': 'momentum, light loss', '0.2': 'momentum, heavy loss'}

fig, ax = plt.subplots(2, 2, figsize=(11, 8))
# (a) pushes
a = ax[0, 0]
start = None
for v, path in R['kick']:
    t = [p[0] for p in path if p[1] is not None]
    x = [p[1] for p in path if p[1] is not None]
    start = x[0]
    met = path[-1][1] is None
    a.plot(t, np.array(x) - x[0], '-o', ms=3, label=f'push {v}' + (' (met)' if met else ''))
a.axhline(29.5, c='0.6', ls=':', lw=1)
a.text(2, 27.5, 'where the pair would meet (half of 60 cells)', fontsize=8, color='0.4')
a.set_xlabel('time'); a.set_ylabel('cells the +1 has moved')
a.set_title('(a) pushed toward each other from 60 cells apart:\neven near wave speed, a push carries only a few cells', fontsize=10)
a.legend(fontsize=7, ncol=2)
# (b) reach of a released pair
a = ax[0, 1]
pin = [p for p in P['pin'] if p[0] == 1]
for c, t in [(p[1], p[2]) for p in pin]:
    ok = t is not None and np.isfinite(t)
    a.scatter(c, 0, marker='o' if ok else 'x', c='k', s=50)
for r, t in R['release']:
    ok = t is not None and np.isfinite(t)
    a.scatter(r, 1, marker='o' if ok else 'x', c='#d62728', s=50)
a.set_yticks([0, 1]); a.set_yticklabels(['sync alone', 'with momentum'])
a.set_ylim(-0.6, 1.6)
a.set_xlabel('starting distance of a +/− pair, in cells (o meets, × never)')
a.set_title('(b) let go from rest: momentum stretches the reach\nfrom 11 cells to 18, then stops', fontsize=10)
# (c) counts
a = ax[1, 0]
ts = R['times']
sync = np.array([[r['n'][str(T)] for T in ts] for r in P['gas'].values()]).mean(0)
a.loglog(ts, sync, 'k-o', ms=4, label='sync alone (6.2.9.3)')
for gm, runs in R['gas'].items():
    n = np.array([[r['n'][str(T)] for T in ts] for r in runs.values()]).mean(0)
    a.loglog(ts, np.maximum(n, 0.5), '-s', ms=4, c=COL[gm], label=NAME[gm])
a.set_xlabel('time'); a.set_ylabel('kept turns in the 225 × 225 net')
a.set_title('(c) from a random start', fontsize=10)
a.legend(fontsize=8)
# (d) heat
a = ax[1, 1]
for gm, runs in R['gas'].items():
    h = np.array([[r['heat'][str(T)] for T in ts] for r in runs.values()]).mean(0)
    a.loglog(ts, np.maximum(h, 1e-8), '-s', ms=4, c=COL[gm], label=NAME[gm])
a.set_xlabel('time'); a.set_ylabel('motion per cell (mean rate², floored at 1e-8)')
a.set_title('(d) the motion the net keeps: without loss it never cools', fontsize=10)
a.legend(fontsize=8)
fig.tight_layout()
fig.savefig('figures/1-momentum.png', dpi=110)

# Friction check (Dec 2): friction.py -> friction_results.json -> figures/2-friction.png
Fr = json.load(open('friction_results.json'))
fig, ax = plt.subplots(1, 2, figsize=(12, 4.4))
fw = Fr['push']; bw = Fr['reverse']['trace']
tf = [r[0] for r in fw]; tb = [150 + r[0] for r in bw]
a = ax[0]
a.plot(tf, [r[1] for r in fw], 'k-o', ms=4, label='forward, no loss')
a.plot(tb, [r[1] for r in bw], '-o', c='#1f77b4', ms=4, label='every rate flipped, run back')
a.axvline(150, c='gray', ls=':')
a.set_xlabel('time'); a.set_ylabel('cell of the pushed +1')
a.set_title('(a) a push carries the +1 three cells, ripples back round the box add two;\nrun backwards, it walks home to the same cell (error 1e-14)', fontsize=10)
a.legend(fontsize=8)
a = ax[1]
a.semilogy(tf, [r[2] for r in fw], 'k-o', ms=4, label='forward')
a.semilogy(tb, [r[2] for r in bw], '-o', c='#1f77b4', ms=4, label='backward')
a.axvline(150, c='gray', ls=':')
a.set_xlabel('time'); a.set_ylabel('share of all motion within 8 cells of a particle')
a.set_title('(b) the push leaves as ripples (45% near the particles, then under 1%),\nand flipped, the ripples come back and push it home', fontsize=10)
a.legend(fontsize=8)
fig.tight_layout()
fig.savefig('figures/2-friction.png', dpi=110)
