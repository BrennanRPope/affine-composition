"""DRAFT. Pictures for round 7 (viscosity and wall stickiness): python3 visc_figs.py -> figures/fig19-stickiness.png, visc_summary.json"""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import visc_an as V, wall_an as A

R = V.load()
W = A.load('w')
ELLS = V.ELLS
lab = {0.0: 'sticky (no slip)', 0.001: 'slip length 0.001', 0.01: 'slip length 0.01', 0.1: 'slip length 0.1', np.inf: 'slippery (perfect slip)'}
col = {0.0: '#7b3294', 0.001: '#c2a5cf', 0.01: '#a6dba0', 0.1: '#5aae61', np.inf: '#00441b'}
summ = {}


def best(nu, ell):
    M = max(m for (m, n, e) in R if n == nu and e == ell)
    return M, R[(M, nu, ell)]


def trusted(d):
    """Rows up to the first time (after 5e-4) the strip width drops below 2 grid spacings."""
    rows = d['rows']; out = []
    for q in rows:
        if q['t'] > 5e-4 and min(q['zk'], q['rk']) < 2:
            return out, q['t']
        out.append(q)
    return out, None


fig, axs = plt.subplots(1, 3, figsize=(16, 4.8))
for ax, nu in zip(axs[:2], (1e-3, 1e-4)):
    rw = [q for q in W[(512, 1.0)]['rows'] if A.width(q) >= 2]
    ax.semilogy([q['t']*1e3 for q in rw], [q['wmax'] for q in rw], color='#c0392b', lw=2.2, alpha=0.5, label='no viscosity, slippery wall (blows up)')
    for ell in ELLS:
        M, d = best(nu, ell)
        ok, tlost = trusted(d)
        t = np.array([q['t'] for q in d['rows']]); w = np.array([q['wmax'] for q in d['rows']])
        n = len(ok)
        ax.semilogy(t[:n]*1e3, w[:n], color=col[ell], lw=1.8, label=f'{lab[ell]} ({M} grid)')
        if tlost:
            ax.semilogy(t[n - 1:]*1e3, w[n - 1:], color=col[ell], lw=1, ls=':')
            ax.plot(tlost*1e3, w[n - 1], 'x', color=col[ell], ms=8, mew=2)
        summ[f'nu={nu:g} ell={ell:g}'] = dict(grid=M, w_start=float(w[np.searchsorted(t, 2e-4)]), w_end=float(w[-1]), t_end=float(t[-1]),
                                             gain=float(w[-1]/w[np.searchsorted(t, 2e-4)]), trusted_until=tlost if tlost else float(t[-1]))
    ax.axvline(A.T_LUO_HOU*1e3, color='#c0392b', ls=':', lw=0.8)
    ax.text(A.T_LUO_HOU*1e3 + 0.05, 2.2e3, 'blow-up time\nwithout viscosity', fontsize=7.5, color='#c0392b')
    ax.set_ylim(2e3, 2e6); ax.set_xlim(0, 6.1)
    ax.set_xlabel('time (thousandths)'); ax.set_ylabel('peak spin (largest vorticity)')
    ax.set_title(f'viscosity {nu:g}: grip at the wall decides it' if nu == 1e-3 else f'viscosity {nu:g} (ten times thinner)', fontsize=10)
    ax.legend(fontsize=7, loc='upper left')
axs[1].text(0.2, 3e3, 'dotted after ×: past what the grid can follow', fontsize=7.5, color='0.4')

ax = axs[2]
xs = {e: i for i, e in enumerate(ELLS)}
for nu, mk in ((1e-3, 'o'), (1e-4, 's')):
    pts = [(xs[e], summ[f'nu={nu:g} ell={e:g}']) for e in ELLS]
    ax.plot([p[0] for p in pts], [p[1]['gain'] for p in pts], '-', color='0.6', lw=1)
    for x, s in pts:
        full = s['trusted_until'] >= 0.0059
        ax.plot(x, s['gain'], mk, color='#00441b' if nu == 1e-3 else '#2171b5', mfc=None if full else 'white', ms=9, mew=2,
                label=None)
ax.plot([], [], 'o', color='#00441b', label='viscosity 0.001'); ax.plot([], [], 's', color='#2171b5', label='viscosity 0.0001')
ax.plot([], [], 'o', color='0.4', mfc='white', mew=2, label='hollow: grid gave out before the end (growth is at least this)')
ax.set_yscale('log'); ax.set_xticks(range(len(ELLS))); ax.set_xticklabels(['0\nsticky', '0.001', '0.01', '0.1', '∞\nslippery'])
ax.set_xlabel('slip length (how far the fluid slides along the wall)'); ax.set_ylabel('growth of peak spin by t = 0.006')
ax.set_title('turning the stickiness down: the growth switches on\nbetween slip lengths 0.01 and 0.1 (the exact point moves with\nhow thin the spinning layer at the wall is)', fontsize=9.5); ax.legend(fontsize=7, loc='upper left')
fig.text(0.01, 0.01, 'DRAFT · Navier–Stokes in the Luo–Hou cylinder (start: Luo–Hou spin, brought to the wall condition in a layer of width 0.02). '
         'Slip length 0 = fluid sticks to the wall; ∞ = slides freely.', fontsize=7.5, color='0.35')
plt.tight_layout(rect=(0, 0.04, 1, 1)); plt.savefig('figures/fig19-stickiness.png', dpi=130); plt.close()
json.dump(summ, open('visc_summary.json', 'w'), indent=1, default=float)
for k, v in summ.items():
    print(k, {a: (round(b, 6) if isinstance(b, float) else b) for a, b in v.items()})
