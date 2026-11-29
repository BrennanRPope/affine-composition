"""DRAFT. Round 9 picture: two parallel planes pushed together, talking through the k dial on composition.
python3 layers_figs.py -> figures/fig21-parallel-planes.png, layers_summary.json"""
import json, glob, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

TRUST = 2.0                                     # trusted while delta*kmax >= 2 (the smallest swirls still sit well inside the grid)
R = {}
for f in glob.glob('runs/layers/L_n*.json'):
    d = json.load(open(f)); R[(d['N'], d['gap'], d['sign'], d['k'])] = d
def curve(d):
    t = np.array([q['t'] for q in d['rows']]); w = np.array([q['wmax'] for q in d['rows']]); dk = np.array([q['delta'] for q in d['rows']])*d['N']/3
    return t, w, dk
def t_trust(d):
    t, w, dk = curve(d); bad = np.nonzero(dk < TRUST)[0]; return float(t[bad[0]]) if len(bad) else float(t[-1])
def growth(d, tc):
    t, w, _ = curve(d); return float(np.interp(tc, t, w)/w[0])
one = R[(128, -1.0, 1.0, 1.0)]
same = {g: R[(128, g, 1.0, 1.0)] for g in (1.0, 0.5, 0.25) if (128, g, 1.0, 1.0) in R}
mirr = {g: R[(128, g, -1.0, 1.0)] for g in (1.0, 0.5, 0.25, 0.0) if (128, g, -1.0, 1.0) in R}
k0 = {(g, s): R[(128, g, s, 0.0)] for g in (1.0, 0.25) for s in (1.0, -1.0) if (128, g, s, 0.0) in R}
allr = [one] + list(same.values()) + list(mirr.values())          # the k = 1 runs set the common comparison time
tc = min(t_trust(d) for d in allr)
summ = dict(t_compare=tc, trust_rule=f'delta*kmax >= {TRUST}',
            one_layer=dict(growth=growth(one, tc), t_trust=t_trust(one), w0=one['rows'][0]['wmax']),
            same={str(g): dict(growth=growth(d, tc), t_trust=t_trust(d), w0=d['rows'][0]['wmax']) for g, d in same.items()},
            mirror={str(g): dict(growth=growth(d, tc), t_trust=t_trust(d), w0=d['rows'][0]['wmax']) for g, d in mirr.items()})
# grid check: until when do neighbouring grids agree on peak spin within 5%?
def agree(a, b, tol=0.05):
    ta, wa, _ = curve(a); tb, wb, _ = curve(b); ts = np.linspace(0, min(ta[-1], tb[-1]), 401)
    bad = np.nonzero(np.abs(np.interp(ts, ta, wa)/np.interp(ts, tb, wb) - 1) > tol)[0]; return float(ts[bad[0]]) if len(bad) else float(ts[-1])
gc = {}
for g in (-1.0, 1.0, 0.5, 0.25, 0.0):
    a, b = R.get((64, g, -1.0, 1.0)), R.get((128, g, -1.0 if g >= 0 else 1.0, 1.0))
    if a and b: gc[f'64/128 gap {g:g}'] = agree(a, b)
if (256, 0.0, -1.0, 1.0) in R: gc['128/256 gap 0'] = agree(R[(128, 0.0, -1.0, 1.0)], R[(256, 0.0, -1.0, 1.0)])
summ['grids_agree_5pct_until'] = gc

fig, axs = plt.subplots(1, 4, figsize=(20, 4.8))
ax = axs[0]
z = np.linspace(0, 2*np.pi, 801); sig = 0.3
G = lambda c: np.exp(-np.angle(np.exp(1j*(z - c)))**2/sig**2)
for g, c in ((1.0, '#08519c'), (0.25, '#6baed6')):
    ax.plot(z - np.pi, G(np.pi - g/2) + G(np.pi + g/2), color=c, lw=1.6, label=f'same flow, gap {g:g}')
    p = G(np.pi - g/2) - G(np.pi + g/2); ax.plot(z - np.pi, p/np.abs(p).max(), color='#a50f15' if g == 1 else '#fb6a4a', lw=1.6, ls='--',
                                                   label=f'mirror flow, gap {g:g} (rescaled)')
zc = z - np.pi; lim = -2*zc/sig**2*np.exp(-zc**2/sig**2); ax.plot(zc, lim/np.abs(lim).max(), color='k', lw=1.2, ls=':', label='mirror, gap → 0 (the limit)')
ax.set_xlim(-1.6, 1.6); ax.axhline(0, color='0.8', lw=0.6)
ax.set_xlabel('height z (across the planes)'); ax.set_ylabel('strength of the flat cell flow (sign = turning direction)')
ax.set_title('the starts: each plane carries the same flat cell flow;\nmirror = the cells turn the other way', fontsize=10)
ax.legend(fontsize=7, loc='lower left')

def panel(ax, runs, cols, title, lab):
    for (g, d), c in zip(runs, cols):
        t, w, dk = curve(d); ok = dk >= TRUST
        ax.plot(t[ok], w[ok]/w[0], color=c, lw=1.8, label=lab(g, d)); ax.plot(t[~ok], w[~ok]/w[0], color=c, lw=0.9, ls=':')
    ax.axvline(tc, color='0.6', lw=0.8, ls='--'); ax.text(tc + 0.03, 1.02, f'compare\nat t = {tc:.2f}', fontsize=7, color='0.4')
    ax.set_xlabel('time'); ax.set_ylabel('peak spin ÷ peak spin at the start'); ax.set_title(title, fontsize=10); ax.legend(fontsize=7, loc='upper left')
panel(axs[1], [(-1, one)] + sorted(same.items(), reverse=True), ['k', '#08519c', '#3182bd', '#6baed6'],
      'same flow on both planes, pushed together\n(they merge into one plane as the gap → 0)',
      lambda g, d: 'one plane (= gap → 0)' if g == -1 else f'gap {g:g}')
panel(axs[2], [(-1, one)] + sorted(mirr.items(), reverse=True), ['k', '#a50f15', '#de2d26', '#fb6a4a', '#fcae91'],
      'mirror flow on the two planes, pushed together\n(they leave a spin-up/spin-down sheet as the gap → 0)',
      lambda g, d: 'one plane' if g == -1 else ('gap → 0 (the limit)' if g == 0 else f'gap {g:g}') + (f', starts {d["rows"][0]["wmax"]/one["rows"][0]["wmax"]:.1f}× spin' if g != -1 else ''))
if (256, 0.0, -1.0, 1.0) in R:
    t, w, dk = curve(R[(256, 0.0, -1.0, 1.0)]); axs[2].plot(t, w/w[0], color='k', lw=0.9, ls='--', label='gap → 0 on the finer 256³ grid (check)'); axs[2].legend(fontsize=7, loc='upper left')
ax = axs[3]; labs, v1, v0, pair = [], [], [], {}
for (g, s) in sorted(k0, key=lambda x: (-x[1], -x[0])):
    d1 = (same if s > 0 else mirr)[g]; tp = min(t_trust(k0[(g, s)]), t_trust(d1)); t0_, _, _ = curve(k0[(g, s)])
    Ek = np.array([q['E'] for q in k0[(g, s)]['rows']]); ed = float(np.interp(tp, t0_, Ek)/Ek[0] - 1)
    labs.append(f'{"same" if s > 0 else "mirror"}, gap {g:g}\n(at t = {tp:.2f})'); v0.append(growth(k0[(g, s)], tp)); v1.append(growth(d1, tp))
    pair[f'{g}/{"same" if s > 0 else "mirror"}'] = dict(t=tp, k0=v0[-1], k1=v1[-1], k0_energy_change=ed)
summ['talk_vs_not'] = pair
xx = np.arange(len(labs))
ax.bar(xx - 0.2, v0, 0.4, color='#bdbdbd', label='k = 0: each plane only talks to itself')
ax.bar(xx + 0.2, v1, 0.4, color='#2171b5', label='k = 1: the planes talk (real flow)')
for i, kv in enumerate(pair.values()):
    ax.text(xx[i] - 0.2, v0[i] + 0.04, f"energy\n{kv['k0_energy_change']*100:+.0f}%", fontsize=6.5, ha='center', color='0.3')
ax.set_xticks(xx); ax.set_xticklabels(labs, fontsize=8); ax.set_ylabel('peak spin growth (×), at the time shown'); ax.set_ylim(0, 3.6)
ax.set_title('what talking through composition does\n(grey: energy drift when the planes ignore each other)', fontsize=9); ax.legend(fontsize=7, loc='upper left')
fig.text(0.01, 0.01, f"DRAFT · Euler (no viscosity), periodic box 2π, grid 128³; every start scaled to top speed 1. Solid = trusted "
         f"(smallest swirls well inside the grid, δ·kmax ≥ {TRUST:g}); dotted = past that. All runs reach the grid's limit by t ≈ 2–2.5, "
         "and the 256³ check shows 128³ under-counts the close mirror sheet after t ≈ 1.2. Not a blow-up test.", fontsize=7.5, color='0.35')
plt.tight_layout(rect=(0, 0.04, 1, 1)); plt.savefig('figures/fig21-parallel-planes.png', dpi=130); plt.close()
json.dump(summ, open('layers_summary.json', 'w'), indent=1)
print(json.dumps(summ, indent=1))
