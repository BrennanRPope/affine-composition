"""3.3.3.1 picture: syncing long threads break 3D and outrun light."""
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = json.load(open('reach_results.json')); L = json.load(open('leak_results.json'))
INK, MUTED, GRID = '#1f2328', '#59636e', '#d0d7de'
COL = {0: '#2a6fdb', 0.001: '#7d5bd6', 0.01: '#c2410c', 0.1: '#b91c1c'}
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': GRID, 'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': MUTED})
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
# 1: reach
a = ax[0]
for p in R['p']:
    rr = sorted([r for r in R['rows'] if r['p'] == p], key=lambda r: r['N'])
    N = [r['N'] for r in rr]; d = [r['dist'] for r in rr]
    lab = 'no long links (3D)' if p == 0 else f'{p:g} syncing long links per clock'
    a.plot(N, d, 'o-', color=COL[p], lw=2, ms=6, label=lab)
N = np.array([1e3, 2.6e5]); a.plot(N, 5.21 * (N / 1e3) ** (1 / 3), '--', color=MUTED, lw=1, label='3D growth, N^(1/3)')
a.set_xscale('log'); a.set_yscale('log'); a.set_xlabel('clocks in the net'); a.set_ylabel('mean links between two clocks')
a.set_title('1. Syncing long links end 3D', loc='left', color=INK)
a.legend(frameon=False, fontsize=8.5); a.grid(alpha=.3, color=GRID)
# 2: far clock
a = ax[1]; b = L['runs'][0]; t = np.array(b['t'])
arr = next(c['t'] for c in b['cone'] if c['d'] == L['Dmax'])
a.plot(t, np.maximum(np.abs(b['far']), 1e-40), color=COL[0], lw=2, label='no long link')
for r, c in zip(L['runs'][1:], ['#7d5bd6', '#c2410c', '#b91c1c']):
    a.plot(t, np.maximum(np.abs(r['far']), 1e-40), color=c, lw=2, label=f'one syncing long link, strength {r["eps"]:g}')
a.axvline(arr, color=MUTED, ls='--', lw=1); a.text(arr + .3, 1e-30, 'light cone\narrives', color=MUTED, fontsize=8.5)
a.set_yscale('log'); a.set_ylim(1e-40, 1); a.set_xlim(0, 20)
a.set_xlabel('time'); a.set_ylabel(f'turn of a clock {L["Dmax"]} links away')
a.set_title('2. Even a weak one sends ahead of light', loc='left', color=INK)
a.legend(frameon=False, fontsize=8.5, loc='lower right'); a.grid(alpha=.3, color=GRID)
# 3: cone
a = ax[2]; cone = b['cone']
d = [c['d'] for c in cone]; tt = [c['t'] for c in cone]
a.plot(d, tt, 'o-', color=COL[0], lw=2, ms=5, label='first arrival through the net')
first = {}
for r in L['runs'][1:]:
    tr = np.array(r['t']); f = np.abs(np.array(r['far'])); i = np.argmax(f > 1e-6)
    first[r['eps']] = tr[i]
for (e, tf), c in zip(first.items(), ['#7d5bd6', '#c2410c', '#b91c1c']):
    if e >= 1e-4: a.plot(L['Dmax'], tf, 's', color=c, ms=9, label=f'through a long link, strength {e:g}')
a.set_xlabel('distance in links'); a.set_ylabel('first time the clock moves (above 1e-6)')
a.set_title('3. The light cone, and what jumps it', loc='left', color=INK)
a.text(11, 1.2, 'below the blue line: earlier than\nanything can arrive through the net', color=MUTED, fontsize=8.5)
a.legend(frameon=False, fontsize=8.5, loc='upper left'); a.grid(alpha=.3, color=GRID)
for x in ax:
    for s in ('top', 'right'): x.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig('figures/ns1_no_sync.png', dpi=130)
