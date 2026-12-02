"""Draws figures/mb1_many_bodies.png (run checks.py first)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
d = np.load('traj.npz'); res = json.load(open('results.json'))
B, O, G, K, L, R = '#3d7cc9', '#e08a1e', '#2a9d6f', '#2b3440', '#c3cad3', '#c8553d'
def clean(ax):
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
fig, axs = plt.subplots(1, 4, figsize=(22, 5.8))
fig.suptitle("Many bodies on the exponential clock: bodies at rest fall together (Misner's 'nothing moves' misses us), and two or three bodies move like general relativity's\n"
             "only if each body's pull is weighted by its clock rate; built from bare masses, a pair pushes itself and the double pulsar's periastron comes out 8% fast", fontsize=12.5)
# 1. Misner's static test
ax = axs[0]; pos = np.array([[0., 0], [40., 0], [0, 30.]]); ms = np.array([1., 0.5, 0.3])
for i, (p, mm) in enumerate(zip(pos, ms)):
    ax.scatter(*p, s=500*mm, color=B, zorder=3)
    f = sum(ms[j]*(pos[j]-p)/np.linalg.norm(pos[j]-p)**3 for j in range(3) if j != i)
    f = f/np.linalg.norm(f)*9*d['M1'][i]
    ax.annotate('', p+f, p, arrowprops=dict(arrowstyle='-|>', color=O, lw=2.2))
ax.plot([0, 40, 0, 0], [0, 0, 30, 0], color=L, lw=1, zorder=1)
ax.text(-6, 37, "ours: each body reads its own clock,\nso bodies at rest start falling together", fontsize=9.5, color=O)
ax.text(-6, -12, "Yilmaz's field equations (Misner 1995):\nthe pull is cancelled, all stay at rest", fontsize=9.5, color=K)
ax.set_xlim(-10, 50); ax.set_ylim(-16, 44); ax.set_aspect('equal'); ax.axis('off')
ax.set_title("1. Misner's test: bodies at rest", fontsize=11, loc='left')
# 2. periastron
ax = axs[1]; per = d['per']; labs = ['equal masses', 'masses 0.8 and 0.2']; xs = np.arange(2)
ax.bar(xs-0.18, per[:, 0]/per[:, 0], 0.32, color=G, label='clock-weighted (= general relativity)')
ax.bar(xs+0.18, per[:, 1]/per[:, 0], 0.32, color=R, label='bare masses')
ax.scatter(xs+0.18, per[:, 2], marker='_', s=600, color=K, zorder=4, label='predicted 1 + nu/3')
for i in range(2): ax.text(xs[i]+0.18, per[i, 1]/per[i, 0]+0.004, f"+{100*(per[i,1]/per[i,0]-1):.1f}%", ha='center', fontsize=9.5, color=R)
ax.set_xticks(xs); ax.set_xticklabels(labs); ax.set_ylim(0.95, 1.16); ax.set_ylabel("periastron advance / general relativity's")
ax.text(0.5, 1.15, 'double pulsar: +8.3%, masses 11% off: ruled out', fontsize=9.5, color=R, ha='center')
ax.legend(frameon=False, fontsize=8.5, loc='upper left', bbox_to_anchor=(0, 0.95)); ax.set_title('2. Two bodies: the orbit turns too fast', fontsize=11, loc='left'); clean(ax)
# 3. two-body centre of mass
ax = axs[2]; t = d['ts2']; P = t[-1]/12
def stray(X, t):
    lin = np.polyfit(t, X, 1); return X - (np.outer(t, lin[0]) + lin[1])
X0w = d['X2w'] - d['X2w'][0] - np.outer(t, (d['X2w'][1]-d['X2w'][0])/(t[1]-t[0]))
X0b = d['X2b'] - d['X2b'][0] - np.outer(t, (d['X2b'][1]-d['X2b'][0])/(t[1]-t[0]))
ax.plot(t/P, X0b[:, 0], color=R, lw=2.2, label='bare masses')
ax.plot(t/P, 0.5*d['acc_pred']*t**2, color=K, lw=1.3, ls='--', label='predicted from the missing pull')
ax.plot(t/P, X0w[:, 0], color=G, lw=2.2, label='clock-weighted: stays on course')
ax.set_xlabel('orbits (masses 0.8 and 0.2, a = 2000 M, e = 0.3)'); ax.set_ylabel('centre of mass off its straight line (units of M)')
ax.legend(frameon=False, fontsize=9, loc='lower left'); ax.set_title('3. Bare masses: the pair pushes itself', fontsize=11, loc='left'); clean(ax)
# 4. three bodies
ax = axs[3]; t3 = d['ts3']
sw = np.linalg.norm(stray(d['X3w'], t3), axis=1); sb = np.linalg.norm(stray(d['X3b'], t3), axis=1)
ax.plot(t3/t3[-1]*0.5, sb, color=R, lw=2.2, label='bare masses')
ax.plot(t3/t3[-1]*0.5, sw, color=G, lw=2.2, label='clock-weighted')
ax.set_xlabel('outer orbits (pair 0.5 + 0.3 at 400 M, third body 0.2 at 4800 M)'); ax.set_ylabel('centre of mass off a straight line (units of M)')
ax.text(0.02, sb.max()*0.88, f"bare strays {res['M4']['dev_bare']/res['M4']['dev_weighted']:.0f} times more", fontsize=9.5, color=R)
ax.legend(frameon=False, fontsize=9, loc='upper right'); ax.set_title('4. Three bodies: the same, one level up', fontsize=11, loc='left'); clean(ax)
plt.tight_layout(rect=(0, 0, 1, 0.9)); plt.savefig('figures/mb1_many_bodies.png', dpi=110)
