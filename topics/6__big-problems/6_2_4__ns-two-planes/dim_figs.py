"""DRAFT. Round 9c picture: the plane -> volume dial (dimension 2 to 3 by Fourier decimation) on the zero-gap mirror sheet.
The same cross-section (a line across the plane, swept up and down through the sheet) at each dimension and time, plus
the twist between neighbouring planes and the spin growth against dimension.
Needs the frames in /tmp/snaps/dim from batch19.sh (not kept). python3 dim_figs.py -> figures/fig23-plane-to-volume.png, dim_summary.json"""
import json, os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

DIMS = [2.0, 2.25, 2.5, 2.75, 3.0]
def run(n, D):
    f = f'runs/layers/V_n{n}_g0_s-1.json' if D == 3 else f'runs/layers/D_n{n}_d{D:g}.json'
    return json.load(open(f))
R = {(n, D): run(n, D) for n in (64, 128) for D in DIMS}
def ser(d, k): return np.array([q['t'] for q in d['rows']]), np.array([q[k] for q in d['rows']])
def growth(d, t): tt, w = ser(d, 'wmax'); return float(np.interp(t, tt, w)/w[0])
def hit(d):
    tt, y = ser(d, 'twist_z'); i = np.nonzero(y >= 0.999*d['N']/(2*np.pi))[0]; return float(tt[i[0]]) if len(i) else None
TG = 2.0
summ = dict(t_growth=TG, growth={f'{n}': {f'{D:g}': growth(R[(n, D)], TG) for D in DIMS} for n in (64, 128)},
            twist_hits_grid_limit={f'{n}': {f'{D:g}': hit(R[(n, D)]) for D in DIMS} for n in (64, 128)},
            kept_fraction={f'{n}': {f'{D:g}': R[(n, D)].get('kept', 1.0) for D in DIMS} for n in (64, 128)},
            twist128_at_2={f'{D:g}': float(np.interp(2.0, *ser(R[(128, D)], 'twist_z'))) for D in DIMS})
# shell counts of kept modes grow like k^(D-1): fit the exponent on the 128 grid (from the same rule layers.py uses)
N = 128; k1 = np.fft.fftfreq(N, 1/N); kzv = np.fft.rfftfreq(N, 1/N); kx, ky, kz = k1[:, None, None], k1[None, :, None], kzv[None, None, :]
kk = np.sqrt(kx**2 + ky**2 + kz**2); dea = (np.abs(kx) < N/3) & (np.abs(ky) < N/3) & (np.abs(kz) < N/3)
hsh = np.sin(kx*12.9898 + ky*78.233 + kz*37.719)*43758.5453; hsh = hsh - np.floor(hsh); sh = np.rint(kk).astype(int)
fitD = {}
for D in DIMS[:-1]:
    keep = dea & ((kz == 0) | (kk <= 4) | (hsh < (np.maximum(kk, 4)/4)**(D - 3)))
    cnt = np.bincount(sh[keep & (kz > 0)].ravel(), minlength=N)[:int(N/3)]; ks = np.arange(len(cnt)); sel = (ks >= 8) & (ks <= 36)
    fitD[f'{D:g}'] = float(np.polyfit(np.log(ks[sel]), np.log(cnt[sel]), 1)[0] + 1)
summ['shell_count_dimension'] = fitD

times = [0, 1.0, 1.6, 2.0]; iy = N//4; zw = 20; dz = 2*np.pi/N
fig = plt.figure(figsize=(21, 12)); gs = GridSpec(4, 8, figure=fig, width_ratios=[1, 1, 1, 1, 1, 0.35, 1.5, 1.5], wspace=0.08, hspace=0.18)
have = os.path.exists('/tmp/snaps/dim/DONE')
for r, t in enumerate(times):
    fr = {D: f'/tmp/snaps/dim/snap_n128_g0_s-1_t{t:g}_d{D:g}.npz' for D in DIMS}
    if not all(os.path.exists(f) for f in fr.values()): continue
    W = {D: np.load(f)['w'].astype(float)[:, iy, N//2 - zw:N//2 + zw + 1] for D, f in fr.items()}; vmax = max(w.max() for w in W.values())
    for c, D in enumerate(DIMS):
        ax = fig.add_subplot(gs[r, c]); ax.imshow(W[D].T, origin='lower', cmap='magma', vmin=0, vmax=vmax, aspect='auto', extent=(0, 2*np.pi, -zw*dz, zw*dz))
        ax.set_xticks([]); ax.set_yticks([] if c else [-0.8, 0, 0.8]); ax.tick_params(labelsize=7)
        if r == 0: ax.set_title(('dimension 2 (a plane)' if D == 2 else 'dimension 3 (a volume)' if D == 3 else f'dimension {D:g}'), fontsize=10)
        if c == 0: ax.set_ylabel(f't = {t:g}\nheight\n(colour 0 to {vmax:.1f})', fontsize=9)
rg = gs[:, 6:].subgridspec(2, 2, hspace=0.32, wspace=0.38)
ax = fig.add_subplot(rg[0, :]); cols = plt.cm.viridis(np.linspace(0, 0.9, len(DIMS)))
for D, c in zip(DIMS, cols):
    t, y = ser(R[(128, D)], 'twist_z'); ax.plot(t, y, color=c, lw=1.8, label=f'dimension {D:g}')
ax.axhline(N/(2*np.pi), color='0.5', ls='--', lw=0.9); ax.text(2.4, N/(2*np.pi) + 0.4, 'limit of the 128³ grid (a full flip between neighbouring grid planes)', fontsize=7.5, color='0.4', ha='right')
ax.set_xlabel('time'); ax.set_ylabel('twist between neighbouring planes'); ax.set_ylim(0, 23)
ax.set_title('the twist rises smoothly with the dial (128³)', fontsize=10); ax.legend(fontsize=8, loc='lower right')
ax = fig.add_subplot(rg[1, 0]); x = np.array(DIMS)
for n, c in ((128, '#08519c'), (64, '#9ecae1')):
    ax.plot(x, [summ['growth'][f'{n}'][f'{D:g}'] for D in DIMS], 'o-', color=c, label=f'{n}³')
ax.axhline(1, color='0.7', lw=0.8); ax.set_xlabel('dimension (2 = plane, 3 = volume)'); ax.set_ylabel(f'peak spin growth by t = {TG:g}')
ax.set_title('spin growth switches on gradually', fontsize=10); ax.legend(fontsize=8)
ax = fig.add_subplot(rg[1, 1])
for n, c, off in ((128, '#08519c', -0.03), (64, '#9ecae1', 0.03)):
    hs = [summ['twist_hits_grid_limit'][f'{n}'][f'{D:g}'] for D in DIMS]
    ax.plot([D for D, h in zip(DIMS, hs) if h], [h for h in hs if h], 'o-', color=c, label=f'{n}³')
    for D, h in zip(DIMS, hs):
        if h is None: ax.annotate('', xy=(D + off, 2.6), xytext=(D + off, 2.3), arrowprops=dict(arrowstyle='->', color=c))
ax.text(1.92, 2.68, 'arrows: not reached by t = 2.4', fontsize=7.5, color='0.4'); ax.set_ylim(0, 2.85); ax.set_xlim(1.9, 3.1)
ax.set_xlabel('dimension'); ax.set_ylabel('time the twist outruns the grid'); ax.set_title('when the twist outruns the grid', fontsize=10); ax.legend(fontsize=8, loc='lower left')
fig.text(0.01, 0.01, "DRAFT · Euler, periodic box 2π, the zero-gap mirror sheet (section 15), top speed 1. The dial keeps every in-plane mode and every mode with |k| ≤ 4, and "
         "keeps each other mode with chance (|k|/4)^(D−3), fixed for all time (Fourier decimation, Frisch et al. 2012): mode counts then grow like k^(D−1). "
         "Cross-sections: spin strength on the slice y = π/2 (a line across the plane, swept up and down through the sheet).", fontsize=7.5, color='0.35')
plt.savefig('figures/fig23-plane-to-volume.png', dpi=110, bbox_inches='tight'); plt.close()
json.dump(summ, open('dim_summary.json', 'w'), indent=1); print(json.dumps(summ, indent=1))
