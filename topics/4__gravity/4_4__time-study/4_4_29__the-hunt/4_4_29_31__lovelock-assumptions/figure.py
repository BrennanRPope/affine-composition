"""Draws figures/la1_lovelock_assumptions.png (run checks.py first)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
res = json.load(open('results.json'))
G, B, Gy, O, K, L, R = '#2a9d6f', '#3d7cc9', '#8a94a0', '#e08a1e', '#2b3440', '#c3cad3', '#c8553d'
def clean(ax):
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
fig, axs = plt.subplots(2, 2, figsize=(16, 11.5))
fig.suptitle("Lovelock's assumptions against the axioms: four are ours (metric and time sign, locality, two kinds of fairness); smoothness and second order hold\n"
             "at scales much larger than a cell; four dimensions follows from complex values (flagged axioms 6 and 7); fairness to sliding points is the hard one", fontsize=13)
ax = axs[0, 0]; ax.axis('off'); ax.set_title('1. The scorecard', fontsize=11.5, loc='left')
rows = [("A metric with one time direction", "ours: the frame is the metric; the operation's dial gives the time sign (C10, Lean)", G),
        ("Local", "ours: frames sync only with neighbours; long threads carry no sync (axioms 3, 4)", G),
        ("Fair to turning each frame", "ours: no shared clock, so each frame's zero is free; only loop turns can count", G),
        ("Fair to renaming cells", "ours: the log has neighbours, not coordinates", G),
        ("Smooth", "only at scales much larger than a cell", B),
        ("At most second derivatives", "only at scales much larger than a cell (corrections ~ h^2)", B),
        ("Four dimensions", "follows from complex values (flagged axioms 6 and 7, C82): 2x2 Hermitian values give 1 + 3 (0.4.4)", Gy),
        ("Fair to sliding points smoothly", "exact in 2D and for flat space; on a 4D lattice only approximate (borrowed)", O),
        ("Conserved source", "follows once the cost is fair (Bianchi identity, check L4)", O)]
for i, (a, b, c) in enumerate(rows):
    y = 1 - (i + 0.6)/len(rows)
    ax.scatter([0.02], [y], s=170, color=c, transform=ax.transAxes, clip_on=False)
    ax.text(0.06, y + 0.012, a, fontsize=10.5, weight='bold', color=K, transform=ax.transAxes, va='bottom')
    ax.text(0.06, y - 0.012, b, fontsize=9.3, color='#44505c', transform=ax.transAxes, va='top')
ax.text(0.0, -0.09, "green: ours   blue: large scales only   gray: from a flagged axiom   orange: borrowed for now", fontsize=9.3, color=K, transform=ax.transAxes)
ax = axs[0, 1]; d = res['L2']; h = np.array(d['h'])
ax.loglog(h, d['cost_err'], 'o-', color=B, lw=2, label='sync cost vs its smooth version')
ax.loglog(h, d['eq_err'], 's-', color=K, lw=1.6, label='field equation vs f\'\'')
ax.loglog(h, 0.3*h**2, color=L, ls='--', lw=1.2, label='slope 2 (h^2)')
ax.set_xlabel('cell size h'); ax.set_ylabel('relative error'); ax.legend(frameon=False, fontsize=9.5)
ax.set_title("2. Neighbour-only sync: higher derivatives fade as h^2", fontsize=11.5, loc='left'); clean(ax)
ax = axs[1, 0]; n = 20; s = np.linspace(0, 2*np.pi, 200); e = 0.4
for c0 in np.linspace(0, 2*np.pi, n, endpoint=False):
    ax.plot(c0 + e*np.sin(s), s + e*np.sin(c0), color=L, lw=0.9); ax.plot(s + e*np.sin(c0), c0 + e*np.sin(s), color=L, lw=0.9)
xs = np.linspace(0, 2*np.pi, 12, endpoint=False); X, Y = np.meshgrid(xs, xs, indexing='ij')
U, V = np.ones_like(X), e*np.cos(X); nrm = np.hypot(U, V)
ax.quiver(X + e*np.sin(Y), Y + e*np.sin(X), U/nrm, V/nrm, color=B, scale=26, width=0.004)
pl = res['L3c'][-1]
ax.set_title(f"3. Flat space, relabelled: loop turns {pl['loop']:.0e} (fair); plain sync cost {pl['plain']:.2f} (unfair)", fontsize=11.5, loc='left')
ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([]); clean(ax)
ax = axs[1, 1]; a = res['L3a']
ax.bar([0, 1], a['plain'], 0.35, color=[L, R]); ax.bar([2.2, 3.2], a['loop'], 0.35, color=[L, G])
ax.set_xticks([0, 1, 2.2, 3.2]); ax.set_xticklabels(['plain,\nbefore', 'plain, each\nframe turned', 'loop turns,\nbefore', 'loop turns, each\nframe turned'])
ax.set_yscale('log'); ax.set_ylabel('sync cost'); ax.set_title("4. Turning each frame by its own angle: the plain sum jumps 40x, loop turns don't move", fontsize=11.5, loc='left'); clean(ax)
plt.tight_layout(rect=[0, 0, 1, 0.94]); plt.savefig('figures/la1_lovelock_assumptions.png', dpi=110, facecolor='white')
