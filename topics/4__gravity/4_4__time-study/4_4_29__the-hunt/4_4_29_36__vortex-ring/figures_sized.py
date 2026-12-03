"""Pictures for round 2 of page 4.4.29.36 from sized_results.json and sized_snaps.npz (no runs here)."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).parent
OUT = HERE / 'figures'
RES = json.loads((HERE / 'sized_results.json').read_text())
PICS = np.load(HERE / 'sized_snaps.npz')
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})


def find(kind, p, R=8):
    return next(r for r in RES if r['kind'] == kind and abs(r['p'] - p) < 1e-9 and r['R'] == R)


def cols(r):
    a = np.array([[np.nan if v is None else v for v in q] for q in r['rows']], float)
    return a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4]


LAB = {('path', 0.0): 'path weight, size free, no size cost',
       ('lift', 0.05): "lift's own size cost, strength 0.05",
       ('lift', 0.25): "lift's own size cost, strength 0.25",
       ('lift', 1.0): "lift's own size cost, strength 1",
       ('width', 0.5): 'borrowed width cost, core 1.4 cells',
       ('width', 2.0): 'borrowed width cost, core 0.7 cells',
       ('width', 4.0): 'borrowed width cost, core 0.5 cells',
       ('phase', 0.0): 'path weight, sizes held at 1'}
COL = {('path', 0.0): '#9467bd', ('lift', 0.05): '#f4a582', ('lift', 0.25): '#d6604d', ('lift', 1.0): '#67001f',
       ('width', 0.5): '#2ca02c', ('width', 2.0): '#41ab5d', ('width', 4.0): '#a1d99b', ('phase', 0.0): '#7f7f7f'}

# 7: the ring's radius, and every pierced face (the tangle)
fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
ax = axs[0]
for key in [('width', 0.5), ('width', 2.0), ('width', 4.0), ('path', 0.0), ('lift', 0.05), ('lift', 0.25), ('lift', 1.0)]:
    t, nall, near, r, z = cols(find(*key))
    m = near > 0
    ax.plot(t[m], r[m], color=COL[key], lw=2, ls=':' if key[0] == 'path' else '-',
            label=LAB[key] + (' (lost among new loops)' if key[0] == 'path' else ''))
    if (~m).any():
        ax.plot(t[~m][0], 0, 'x', color=COL[key], ms=8, mew=2)
ax.set_xlabel('time'); ax.set_ylabel('ring radius (cells)'); ax.set_ylim(0, 10.5); ax.set_xlim(-2, 102)
ax.set_title('Radius of the ring (x: gone)')
ax.legend(fontsize=7.5, loc='lower left', frameon=False)
ax = axs[1]
for key in [('phase', 0.0), ('path', 0.0), ('lift', 0.25), ('width', 0.5)]:
    t, nall, near, r, z = cols(find(*key))
    ax.semilogy(t, np.maximum(nall, 0.8), color=COL[key], lw=2, label=LAB[key])
ax.axhline(64, color='k', lw=0.6, ls=':')
ax.text(2, 52, 'the ring alone', ha='left', va='top', fontsize=8)
ax.set_xlabel('time'); ax.set_ylabel('all pierced faces in the box')
ax.set_title('Everything that winds: the ring, or a tangle')
ax.legend(fontsize=8, loc='upper right', frameon=False)
fig.tight_layout()
fig.savefig(OUT / '7-sizes-free.png', dpi=130)

# 8: side views of each cell's size through the ring's axis
rows = [('path', 0.0), ('lift', 0.25), ('width', 0.5)]
fig, axs = plt.subplots(3, 4, figsize=(11, 8.6))
for i, key in enumerate(rows):
    for j, t in enumerate((0, 30, 60, 90)):
        ax = axs[i, j]
        s = PICS[f'{key[0]}_{key[1]}_t{t}_size'].astype(float)
        ax.imshow(s.T, origin='lower', cmap='gray', vmin=0, vmax=1.4)
        ax.set_xticks([]); ax.set_yticks([])
        if i == 0:
            ax.set_title(f't = {t}')
        if j == 0:
            ax.set_ylabel(LAB[key], fontsize=9)
fig.suptitle("Each cell's size on the plane through the ring's axis (dark = small). "
             'The ring crosses the plane twice.', fontsize=10)
fig.tight_layout()
fig.savefig(OUT / '8-size-side-views.png', dpi=130)
print('wrote figures 7 and 8')
