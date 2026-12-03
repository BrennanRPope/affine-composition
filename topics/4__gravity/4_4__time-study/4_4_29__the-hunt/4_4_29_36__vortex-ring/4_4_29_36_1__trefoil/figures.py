"""Pictures for 4.4.29.36.1 from runs_results.json. python3 figures.py -> figures/*.png"""
import json, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R = json.load(open('runs_results.json'))
L = R['L']

def unwrap(p, ref):
    p = np.array(p)
    return ref + ((p - ref + L / 2) % L - L / 2) if len(p) else p

def knot_row(fig, row, runkey, title, ylab):
    shots = R[runkey]['shots']
    keys = sorted(shots, key=float)[:4]
    for j, k in enumerate(keys):
        ax = fig.add_axes([0.01 + 0.245 * j, 0.655 - row / 3, 0.24, 0.29], projection='3d')
        p = unwrap(shots[k], np.full(3, L / 2))
        if len(p):
            ax.scatter(p[:, 0], p[:, 1], p[:, 2], c=p[:, 2], cmap='viridis', s=3, vmin=20, vmax=44)
        ax.set_xlim(8, 56); ax.set_ylim(8, 56); ax.set_zlim(12, 52); ax.view_init(70, 30)
        ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])
        ax.text2D(0.05, 0.05, f't = {float(k):g}' + ('' if len(p) else ' (gone)'), transform=ax.transAxes, fontsize=10)
    fig.text(0.02, 0.975 - row / 3, title, fontsize=11, ha='left', va='top')

fig = plt.figure(figsize=(10, 8.5))
knot_row(fig, 0, 'x2_s10', 'Momentum (flagged axiom 5): the knot falls in', '')
knot_row(fig, 1, 'x1_s10', 'Plain sync: it shrinks more slowly, as one loop, and is gone', '')
knot_row(fig, 2, 'gp_s10', 'Borrowed fluid net (Gross–Pitaevskii): the line stays, but breaks and rejoins, so the knot is lost', '')
fig.savefig('figures/1-the-knot-over-time.png', dpi=120); plt.close(fig)

fig, axs = plt.subplots(1, 2, figsize=(10, 4))
sty = {'x2_s8': ('momentum, size 8', '#c1442e', '-'), 'x2_s10': ('momentum, size 10', '#7a1f12', '-'),
       'x1_s8': ('plain sync, size 8', '#4a7fc1', '-'), 'x1_s10': ('plain sync, size 10', '#1d3f75', '-'),
       'gp_s10': ('borrowed fluid net, size 10', '#3a9a5b', '--')}
for k, (lab, c, ls) in sty.items():
    rows = np.array(R[k]['rows'])
    axs[0].plot(rows[:, 0], rows[:, 1] / rows[0, 1], color=c, ls=ls, label=lab)
    axs[1].step(rows[:, 0], rows[:, 2], color=c, ls=ls, where='post', label=lab)
axs[0].set_xlabel('time'); axs[0].set_ylabel('length of the line of turn / start')
axs[0].set_title('Length of the knot', loc='left'); axs[0].legend(frameon=False, fontsize=8)
axs[1].set_xlabel('time'); axs[1].set_ylabel('separate loops')
axs[1].set_title('How many pieces it is in', loc='left')
for ax in axs: ax.set_xscale('symlog', linthresh=10)
fig.tight_layout(); fig.savefig('figures/2-length-and-pieces.png', dpi=120); plt.close(fig)
print('wrote 2 figures')
