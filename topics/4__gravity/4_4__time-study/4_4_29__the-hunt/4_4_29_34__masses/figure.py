"""Draws figures/ms1_masses.png from results.json."""
import json, math, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = json.load(open('results.json'))
blue, dark, warm, grey, ink = '#3d7cc9', '#1f3f73', '#e08a1e', '#c3cad3', '#44505c'
def clean(ax):
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
fig, axs = plt.subplots(1, 4, figsize=(21, 5.6))
fig.suptitle("Does the clock net give anything a definite mass? No: a lone turn's cost is set by the box, a pair's by its distance,\n"
             "clock waves are massless, and the only gap and the only width come from the borrowed knob. The only knob-free numbers, squared counts, miss the leptons",
             fontsize=12.5)
ax = axs[0]; M = R['M1']; L = np.array(M['L'])
ax.semilogx(L, M['E'], 'o', color=dark, ms=8, label='relaxed lone turn')
x = np.logspace(np.log10(12), np.log10(340), 50)
ax.semilogx(x, math.pi * np.log(x) + (M['const'] + (M['slope'] - math.pi) * np.log(64)), color=grey, lw=1.5, label='π·ln(box)')
ax.set_xticks(L); ax.set_xticklabels([str(v) for v in L]); ax.minorticks_off()
ax.set_xlabel('box size (cells)'); ax.set_ylabel('cost (units of one link)')
ax.legend(frameon=False); ax.set_title('1. A lone turn: cost grows with the box', loc='left', fontsize=11); clean(ax)
ax = axs[1]; M = R['M2']; d = np.array(M['d'])
ax.semilogx(d, M['E'], 'o', color=dark, ms=8, label='turn and opposite turn')
x = np.logspace(np.log10(1.6), np.log10(40), 50)
ax.semilogx(x, M['slope'] * np.log(x) + M['const'], color=grey, lw=1.5, label='2π·ln(distance)')
ax.set_xticks(d); ax.set_xticklabels([str(v) for v in d]); ax.minorticks_off()
ax.set_xlabel('distance between them (cells)'); ax.set_ylabel('cost (units of one link)')
ax.legend(frameon=False); ax.set_title('2. A pair: any cost, set by its distance', loc='left', fontsize=11); clean(ax)
ax = axs[2]; q = np.linspace(0, 1.2, 200)
ax.plot(q, 2 * np.sin(q / 2), color=dark, lw=2.5, label='turn waves (axioms): start at 0')
for lam, c in ((0.1, warm), (0.5, '#b35c00')):
    ax.plot(q, np.sqrt(2 * lam + 4 * np.sin(q / 2) ** 2), color=c, lw=2, label=f'size waves, borrowed knob {lam}')
for r in R['M3']:
    qs = [2 * math.pi * k / 256 for k in (1, 2, 4)]
    ax.plot(qs, r['w'], 'o', color=ink, ms=4)
ax.set_xlabel('wave number'); ax.set_ylabel('frequency'); ax.set_ylim(0, 1.4)
ax.legend(frameon=False, fontsize=9, loc='upper left'); ax.set_title('3. Waves: a rest mass only from the knob', loc='left', fontsize=11); clean(ax)
ax = axs[3]; n = np.arange(1, 17)
ax.scatter(n ** 2, np.zeros_like(n), color=grey, s=40, zorder=2, label='squared counts n²')
H = R['M4']['measured']
for (k, h), c, yv in zip(H.items(), (warm, blue), (0.5, -0.5)):
    name = 'muon / electron' if k.startswith('muon') else 'tau / muon'
    ax.scatter([h['value']], [yv], color=c, s=70, zorder=3)
    ax.plot([h['value'], h['value']], [0, yv], color=c, lw=1)
    ax.text(h['value'], yv + (0.18 if yv > 0 else -0.32), f"{name} {h['value']:.2f}\nnearest {h['n']}² = {h['nearest_square']}, {100*h['off']:+.1f}%",
            ha='center', fontsize=9, color=ink)
ax.set_xscale('log'); ax.set_xlim(0.7, 400); ax.set_ylim(-1.2, 1.2); ax.set_yticks([])
ax.set_xlabel('mass ratio (log scale)'); ax.legend(frameon=False, loc='upper left')
ax.set_title('4. Knob-free numbers miss the measured ratios', loc='left', fontsize=11); clean(ax); ax.spines['left'].set_visible(False)
plt.tight_layout(rect=[0, 0, 1, 0.88]); plt.savefig('figures/ms1_masses.png', dpi=110, facecolor='white')
