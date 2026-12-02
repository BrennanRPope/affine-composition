"""Pictures for page 4.4.29.36 from runs_results.json (no runs here)."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).parent
OUT = HERE / 'figures'
OUT.mkdir(exist_ok=True)
RES = json.loads((HERE / 'runs_results.json').read_text())
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
COL = ['#9aa0a6', '#1f77b4', '#d62728', '#2ca02c', '#9467bd']


def find(kind, **kw):
    for r in RES:
        if r['kind'] == kind and all(abs(r['args'].get(k, -99) - v) < 1e-9 for k, v in kw.items()):
            return r
    raise KeyError((kind, kw))


def arr(r):
    rows = r['rows']
    t = np.array([q[0] for q in rows])
    n = np.array([q[1] for q in rows])
    R = np.array([q[2] for q in rows])
    z = np.array([q[3][2] if q[3] else np.nan for q in rows])
    return t, n, R, z


def gone(r):
    for q in r['rows']:
        if q[1] == 0:
            return q[0]
    return None


def quarter(r):
    R0 = r['rows'][0][2]
    for q in r['rows']:
        if q[2] < R0 / 4:
            return q[0]


def view(ax, r, title, axes=(0, 1), cut=None):
    """Plot the pierced faces at each snapshot time, projected onto two axes
    (0, 1 = seen from above; 0, 2 = seen side on). cut keeps only points within that
    distance of the centre along the third axis (for a slice)."""
    L = r['L']
    rows = {round(q[0], 3): q for q in r['rows']}
    third = 3 - sum(axes)
    for i, (ts, pts) in enumerate(sorted(r['shots'].items(), key=lambda kv: float(kv[0]))):
        p = np.array(pts)
        if len(p) == 0:
            continue
        q = rows.get(round(float(ts), 3))
        c = np.array(q[3]) if q and q[3] else np.full(3, L / 2)
        p = c + ((p - c + L / 2) % L - L / 2)
        if cut is not None:
            p = p[np.abs(p[:, third] - c[third]) < cut]
        h = p[:, axes[0]] - L / 2
        v = p[:, axes[1]] - (L / 2 if axes[1] != 2 else 0)
        ax.scatter(h, v, s=9, color=COL[i % len(COL)], label=f't = {float(ts):g}')
    names = 'xyz'
    ax.set_aspect('equal')
    ax.set_xlabel(f'{names[axes[0]]} (cells)')
    ax.set_ylabel(f'{names[axes[1]]} (cells)')
    ax.set_title(title, fontsize=10)
    ax.legend(fontsize=8, loc='upper right', frameon=False, markerscale=1.5)


# 1. three rings
fig, axs = plt.subplots(1, 3, figsize=(15, 5.2))
view(axs[0], find('x2', R=12), 'Momentum (axiom 5, flagged), seen from above:\na quarter of its size by t = %g' % quarter(find('x2', R=12)))
view(axs[1], find('x1', R=12), 'Plain sync (no momentum), seen from above:\na quarter of its size by t = %g' % quarter(find('x1', R=12)))
view(axs[2], find('gp', R=8, xi=1.0), 'Borrowed fluid net, seen side on:\ntravels, keeps its size', axes=(0, 2))
for ax in axs[:2]:
    ax.set_xlim(-15, 15); ax.set_ylim(-15, 15)
fig.suptitle('Where the ring of kept turn is, at four times (each dot is a face of the net the ring passes through)', fontsize=11)
fig.tight_layout()
fig.savefig(OUT / '1-three-rings.png', dpi=130)
plt.close(fig)

# 2. radius over time
fig, axs = plt.subplots(1, 3, figsize=(14, 4.2))
ax = axs[0]
s = np.linspace(0, np.pi / 2, 100)
ax.plot(s, np.cos(s), 'k--', lw=1, label='a thin string pulled by its own tension')
for i, R0 in enumerate((4, 6, 8, 10, 12, 16, 24)):
    t, n, R, z = arr(find('x2', R=R0))
    m = n > 0
    ax.plot(t[m] / R0, R[m] / R[0], color=plt.cm.viridis(i / 6), label=f'R = {R0}')
ax.set_xlabel('time / starting radius')
ax.set_ylabel('radius / starting radius')
ax.set_title('With momentum: collapses at about the speed of light', fontsize=10)
ax.legend(fontsize=7, frameon=False)
ax = axs[1]
for i, R0 in enumerate((6, 10, 12, 20, 28)):
    t, n, R, z = arr(find('x1', R=R0))
    m = n > 0
    ax.plot(t[m], R[m] ** 2, color=plt.cm.plasma(i / 5), label=f'R = {R0}')
ax.set_xlabel('time')
ax.set_ylabel('radius squared (cells²)')
ax.set_title('Plain sync: area shrinks at a steady rate', fontsize=10)
ax.legend(fontsize=7, frameon=False)
ax = axs[2]
for i, (R0, xi) in enumerate(((8, 1.0), (12, 1.0), (8, 0.7), (8, 1.5))):
    t, n, R, z = arr(find('gp', R=R0, xi=xi))
    ax.plot(t, R, color=COL[1 + i % 4], label=f'R = {R0}, thickness {xi:g}')
ax.set_ylim(0, 16)
ax.set_xlabel('time')
ax.set_ylabel('radius (cells)')
ax.set_title('Borrowed fluid net: radius holds', fontsize=10)
ax.legend(fontsize=7, frameon=False)
fig.tight_layout()
fig.savefig(OUT / '2-radius-over-time.png', dpi=130)
plt.close(fig)

# 3. how long a ring lasts
fig, ax = plt.subplots(figsize=(6.6, 4.6))
R2 = [r['args']['R'] for r in RES if r['kind'] == 'x2']
T2 = [quarter(r) for r in RES if r['kind'] == 'x2']
R1 = [r['args']['R'] for r in RES if r['kind'] == 'x1']
T1 = [quarter(r) for r in RES if r['kind'] == 'x1']
rr = np.linspace(2, 30, 50)
ax.loglog(R2, T2, 'o', color='#1f77b4', label='momentum (axiom 5)')
ax.loglog(rr, np.arccos(0.25) * rr, '--', color='#1f77b4', lw=1, label='a thin string pulled by its tension')
ax.loglog(R1, T1, 's', color='#d62728', label='plain sync')
sel = [i for i, R in enumerate(R1) if R >= 6]
k = np.polyfit(np.log(np.array(R1)[sel]), np.log(np.array(T1)[sel]), 1)
ax.loglog(rr, np.exp(k[1]) * rr ** k[0], ':', color='#d62728', lw=1, label=f'fit: radius^{k[0]:.2f}')
for r in RES:
    if r['kind'] == 'gp':
        ax.annotate('', xy=(r['args']['R'], 400), xytext=(r['args']['R'], 110),
                    arrowprops=dict(arrowstyle='->', color='#2ca02c'))
ax.text(13.5, 150, 'borrowed fluid ring:\nstill full size at t = 100', color='#2ca02c', fontsize=8)
ax.set_xlabel('starting radius (cells)')
ax.set_ylabel('time to shrink to a quarter of its radius')
ax.legend(fontsize=7, frameon=False, loc='upper left')
ax.set_title('Every ring from the axioms shrinks; bigger only takes longer', fontsize=10)
fig.tight_layout()
fig.savefig(OUT / '3-lifetimes.png', dpi=130)
plt.close(fig)

# 4. sent moving
fig, axs = plt.subplots(1, 2, figsize=(11, 4.0))
for i, (kind, kw, lab) in enumerate((('x2', dict(R=12), 'at rest'), ('boost', dict(R=12, v=0.6), 'pushed at 0.6 of light speed'),
                                     ('boost', dict(R=12, v=0.9), 'pushed at 0.9'))):
    t, n, R, z = arr(find(kind, **kw))
    m = n > 0
    axs[0].plot(t[m], z[m] - z[0], color=COL[i], label=lab)
    axs[1].plot(t[m], R[m], color=COL[i], label=lab)
axs[0].set_xlabel('time'); axs[0].set_ylabel('how far the ring has moved (cells)')
axs[1].set_xlabel('time'); axs[1].set_ylabel('radius (cells)')
axs[0].set_title('Pushed along its axis, the ring moves a cell or two', fontsize=10)
axs[1].set_title('... and collapses on the same clock as at rest', fontsize=10)
for ax in axs:
    ax.legend(fontsize=8, frameon=False)
fig.tight_layout()
fig.savefig(OUT / '4-sent-moving.png', dpi=130)
plt.close(fig)

# 5. linked and doubled
fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
view(axs[0], find('twist2', R=10, line=1), 'A ring linked with a straight kept turn\n(momentum), seen side on', axes=(0, 2), cut=1.0)
axs[0].set_xlim(-14, 14)
ax = axs[1]
for i, (kind, kw, lab) in enumerate((('x2', dict(R=10), 'plain ring, momentum'), ('twist2', dict(R=10, line=1), 'linked, momentum'),
                                     ('double2', dict(R=10, n=2), 'two turns wound in, momentum'),
                                     ('x1', dict(R=10), 'plain ring, sync'), ('twist1', dict(R=10, line=1), 'linked, sync'),
                                     ('double1', dict(R=10, n=2), 'two turns wound in, sync'))):
    t, n, R, z = arr(find(kind, **kw))
    ax.plot(t, n, color=COL[(i % 3) + 1], ls='-' if i < 3 else ':', label=lab)
ax.set_xscale('symlog', linthresh=10)
ax.set_xlabel('time'); ax.set_ylabel('length of ring (pierced faces)')
ax.set_title('Neither a link nor a second turn saves it', fontsize=10)
ax.legend(fontsize=7, frameon=False)
fig.tight_layout()
fig.savefig(OUT / '5-linked-and-doubled.png', dpi=130)
plt.close(fig)

# 6. where the ring's energy goes: a slice of the clocks
r = find('x2', R=12)
ks = sorted(r['slices'], key=float)
fig, axs = plt.subplots(1, len(ks), figsize=(3.4 * len(ks), 3.6))
for ax, k in zip(axs, ks):
    im = ax.imshow(np.array(r['slices'][k]).T, origin='lower', cmap='twilight', vmin=-np.pi, vmax=np.pi)
    ax.set_title(f't = {float(k):g}', fontsize=10)
    ax.set_xticks([]); ax.set_yticks([])
fig.suptitle('Clock readings on the plane through the ring, seen side on (colour wheel = the turn): the ring closes and leaves as waves', fontsize=10)
fig.tight_layout()
fig.savefig(OUT / '6-ring-to-waves.png', dpi=130)
plt.close(fig)
print('figures written')
