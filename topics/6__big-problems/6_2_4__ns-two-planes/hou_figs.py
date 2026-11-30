"""DRAFT. Round 8 picture: Hou's (2021) Navier-Stokes candidate run through our grid test.
python3 hou_figs.py -> figures/fig20-ns-candidate.png, hou_summary.json"""
import json, glob, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import visc_an as V

T_HOU = 0.0022868          # last time Hou followed with adaptive meshes down to about 1e-8 (no blow-up time fitted)
R = {}
for f in glob.glob('runs/hou/h_m*.json'):
    d = json.load(open(f)); R[d['M']] = d
gs = sorted(R)
col = {64: '#c6dbef', 128: '#9ecae1', 256: '#4292c6', 384: '#2171b5', 512: '#08306b'}
pairs = list(zip(gs, gs[1:]))
summ = {'grids': gs, 'stop': {g: R[g]['stop'] for g in gs}, 't_end': {g: R[g]['t_end'] for g in gs}}
for tol in (0.01, 0.03):
    summ[f'agree_{tol}'] = {f'{a}/{b}': V.agree(R[a], R[b], tol) for a, b in pairs}
from scipy.optimize import brentq


def close_in(ts, ns):
    """Fit t(n) = T - C rho^n through the last three agreement times, n = log2 of the finer grid (the grids are not all
    doublings: 256 -> 384 is 0.585 of one). Returns rho (the step ratio per doubling; below 1 = closing in) and T."""
    (t1, t2, t3), (n1, n2, n3) = ts[-3:], ns[-3:]
    obs = (t3 - t2)/(t2 - t1)
    f = lambda r: r**(n2 - n1)*(1 - r**(n3 - n2))/(1 - r**(n2 - n1)) - obs
    lim = (n3 - n2)/(n2 - n1)                      # the ratio when rho -> 1 (equal steps per doubling)
    if obs >= lim:
        return dict(ratio=None, T=None, obs=obs, equal_steps=lim)
    rho = brentq(f, 1e-9, 1 - 1e-9)
    C = (t2 - t1)/(rho**n1*(1 - rho**(n2 - n1)))
    return dict(ratio=float(rho), T=float(t3 + C*rho**n3), obs=float(obs), equal_steps=float(lim))


ns = [np.log2(b) for a, b in pairs]
for tol in (0.01, 0.03):
    summ[f'close_{tol}'] = close_in([summ[f'agree_{tol}'][f'{a}/{b}'] for a, b in pairs], ns) if len(pairs) >= 3 else None

fig, axs = plt.subplots(1, 3, figsize=(16, 4.8))
ax = axs[0]
for g in gs:
    t, w = V.curve(R[g]); ok = w < 5e6
    ax.semilogy(t[ok]*1e3, w[ok], color=col[g], lw=1.6, label=f'{g} × {2*g}')
ax.axvline(T_HOU*1e3, color='#c0392b', ls=':', lw=1)
ax.text(T_HOU*1e3 - 0.02, 1.2e4, 'last time Hou followed it\n(meshes near 1e-8)', fontsize=7.5, color='#c0392b', ha='right')
ax.set_xlabel('time (thousandths)'); ax.set_ylabel('peak spin (largest vorticity)')
ax.set_title('the known Navier–Stokes candidate: a sticky wall\nfar away, the spin runs into the axis', fontsize=10)
ax.legend(fontsize=7.5, loc='upper left')

ax = axs[1]
for tol, mk in ((0.01, 'o'), (0.03, 's')):
    y = [summ[f'agree_{tol}'][f'{a}/{b}']*1e3 for a, b in pairs]
    ax.plot(range(len(pairs)), y, mk + '-', color='#2171b5' if tol == 0.01 else '#6baed6', label=f'grids agree within {int(tol*100)}% until')
ax.axhline(T_HOU*1e3, color='#c0392b', ls=':', lw=1)
ax.text(0, T_HOU*1e3 - 0.03, 'last time Hou followed it', fontsize=7.5, color='#c0392b')
ax.set_xticks(range(len(pairs))); ax.set_xticklabels([f'{a} vs {b}' for a, b in pairs])
ax.set_xlabel('neighbouring grids'); ax.set_ylabel('time (thousandths)')
c1, c3 = summ['close_0.01'], summ['close_0.03']
ax.set_title('the box test: finer grids close in\n' + f"step ratio per doubling {c1['ratio']:.2f} (1%) and {c3['ratio']:.2f} (3%); "
             + f"closing in on {c1['T']*1e3:.2f} and {c3['T']*1e3:.2f}", fontsize=9.5)
ax.legend(fontsize=7.5, loc='lower right')

ax = axs[2]
for g in gs:
    rows = [q for q in R[g]['rows'] if q['wmax'] < 5e6]
    if R[g]['stop'] == 'diverged':
        rows = [q for q in rows if q['wmax'] < 0.5*max(x['wmax'] for x in rows) or q['r_peak'] < 0.5][:-2]
    ax.semilogy([q['t']*1e3 for q in rows], [q['r_peak'] for q in rows], color=col[g], lw=1.4, label=f'{g}: spin peak' if g == gs[-1] else None)
    dr = np.sin(np.pi/(2*(2*g - 1)))*2           # grid spacing next to the axis
    ax.axhline(dr, color=col[g], ls='--', lw=0.8)
ax.text(0.05, 0.45, 'dashed lines: grid spacing next to the axis\n(64, 128, 256 ... from top)', fontsize=7.5, color='0.35')
ax.set_xlabel('time (thousandths)'); ax.set_ylabel('distance of the spin peak from the axis')
ax.set_title('why the grids give out: the peak heads for\nthe axis, where these grids are coarsest', fontsize=10)
ax.set_ylim(None, 1); ax.legend(fontsize=7.5, loc='lower left')
fig.text(0.01, 0.01, "DRAFT · Navier–Stokes, viscosity 0.0005, sticky (no-slip) wall at radius 1, period 1 along the axis; start from Hou (2021). "
         "Hou's own runs used adaptive meshes and did not fit a blow-up time; this is numerical evidence, not a proof.", fontsize=7.5, color='0.35')
plt.tight_layout(rect=(0, 0.04, 1, 1)); plt.savefig('figures/fig20-ns-candidate.png', dpi=130); plt.close()
json.dump(summ, open('hou_summary.json', 'w'), indent=1, default=float)
print(json.dumps(summ, indent=1, default=float))
