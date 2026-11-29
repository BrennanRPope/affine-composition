"""DRAFT. Round 9b picture: the zero-gap mirror sheet as a 3D video (one frame per horizontal plane), and how fast
neighbouring planes twist apart (the quantity Constantin-Fefferman 1993 needs bounded).
Needs the frames in /tmp/snaps from batch18.sh (not kept: about 30 MB). python3 video_figs.py -> figures/fig22-sheet-video.png, video_summary.json"""
import json, numpy as np, matplotlib, os
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

V = {k: json.load(open(f'runs/layers/{f}')) for k, f in (('sheet128', 'V_n128_g0_s-1.json'), ('sheet64', 'V_n64_g0_s-1.json'), ('one128', 'V_n128_g-1_s1.json'))}
ceil = {n: n/(2*np.pi) for n in (64, 128)}           # a full flip of direction between neighbouring grid planes: 2/(2*dz) = 1/dz
def series(d, key): return np.array([q['t'] for q in d['rows']]), np.array([q[key] for q in d['rows']])
def first_hit(d, n):
    t, y = series(d, 'twist_z'); i = np.nonzero(y >= 0.999*ceil[n])[0]; return float(t[i[0]]) if len(i) else None
summ = dict(ceiling=ceil, hits_ceiling={'sheet128': first_hit(V['sheet128'], 128), 'sheet64': first_hit(V['sheet64'], 64), 'one128': first_hit(V['one128'], 128)},
            twist_z_one128_range=[float(min(series(V['one128'], 'twist_z')[1][:40])), float(max(series(V['one128'], 'twist_z')[1][:40]))])
t, y = series(V['sheet128'], 'twist_z'); summ['sheet128_twist_z'] = {f'{tt:g}': float(np.interp(tt, t, y)) for tt in (0, 0.4, 0.8, 1.2, 1.4)}

times = [0, 0.95, 1.6, 2.0]; N = 128; dz = 2*np.pi/N; offs = [-0.25, -0.1, 0.0, 0.1, 0.25]
fig = plt.figure(figsize=(20, 12.5)); gs = GridSpec(4, 8, figure=fig, width_ratios=[1.25, 1, 1, 1, 1, 1, 0.55, 2.6], wspace=0.08, hspace=0.25)
for r, tt in enumerate(times):
    f = f'/tmp/snaps/snap_n{N}_g0_s-1_t{tt:g}.npz'
    if not os.path.exists(f): continue
    S = np.load(f); w = S['w'].astype(float); vmax = w.max()
    iy = int(np.unravel_index(w.argmax(), w.shape)[1])
    ax = fig.add_subplot(gs[r, 0])                                   # side view: x across, height up, through the hottest y
    ax.imshow(w[:, iy, N//2 - 16:N//2 + 17].T, origin='lower', cmap='magma', vmin=0, vmax=vmax, aspect='auto', extent=(0, 2*np.pi, -16*dz, 16*dz))
    for o in offs: ax.axhline(o, color='w', lw=0.6, ls=':')
    ax.set_ylabel(f't = {S["t"]:.2f}, peak spin {vmax:.1f}\nheight', fontsize=9); ax.set_xticks([]); ax.tick_params(labelsize=7)
    if r == 0: ax.set_title('side view through the sheet\n(dotted: the frames to the right;\neach row on its own colour scale)', fontsize=9)
    for c, o in enumerate(offs):
        k = N//2 + int(round(o/dz)); ax = fig.add_subplot(gs[r, c + 1])
        ax.imshow(w[:, :, k].T, origin='lower', cmap='magma', vmin=0, vmax=vmax, extent=(0, 2*np.pi, 0, 2*np.pi)); ax.set_xticks([]); ax.set_yticks([])
        if r == 0: ax.set_title(f'frame at height {o:+.2f}', fontsize=9)
ax = fig.add_subplot(gs[:, 7])
for k, c, lab in (('sheet128', '#a50f15', 'mirror sheet (gap → 0), 128³'), ('sheet64', '#fc9272', 'mirror sheet (gap → 0), 64³'), ('one128', 'k', 'one plane alone, 128³')):
    t, y = series(V[k], 'twist_z'); ax.plot(t, y, color=c, lw=1.8, label=lab)
for n, c in ((128, '#a50f15'), (64, '#fc9272')):
    ax.axhline(ceil[n], color=c, ls='--', lw=0.9); ax.text(0.02, ceil[n] + 0.3, f'{n}³ grid limit: the spin direction flips completely between neighbouring grid planes', fontsize=7, color=c)
ax.set_xlabel('time'); ax.set_ylabel('twist between neighbouring planes\n(fastest turning of the spin direction with height, where spin is strong)')
ax.set_title('how fast neighbouring planes twist apart\n(Constantin–Fefferman: no blow-up while this stays bounded)', fontsize=10)
ax.legend(fontsize=8, loc='center right'); ax.set_ylim(0, 23)
fig.text(0.01, 0.01, "DRAFT · Euler, periodic box 2π, mirror planes at zero gap (one spin-up/spin-down sheet), top speed 1. Frames: spin strength on horizontal planes "
         "(x across, y up). Twist = largest rate at which the spin direction turns from one plane to the next, over points with at least half the peak spin. "
         "Hitting the dashed line means the grid can no longer show how sharp the twist is.", fontsize=7.5, color='0.35')
plt.savefig('figures/fig22-sheet-video.png', dpi=110, bbox_inches='tight'); plt.close()
json.dump(summ, open('video_summary.json', 'w'), indent=1); print(json.dumps(summ, indent=1))
