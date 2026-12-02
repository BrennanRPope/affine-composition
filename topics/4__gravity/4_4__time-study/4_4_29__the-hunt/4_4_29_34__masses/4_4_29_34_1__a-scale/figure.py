"""Draws figures/sc1_a_scale.png from runs_results.json, runs_pair_results.json, results.json."""
import json, math, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = json.load(open('runs_results.json')); P = json.load(open('runs_pair_results.json')); C = json.load(open('results.json'))
blue, dark, warm, grey, ink = '#3d7cc9', '#1f3f73', '#e08a1e', '#c3cad3', '#44505c'
cols = ['#1f3f73', '#3d7cc9', '#6aa6e0', '#e08a1e', '#b35c00']
def clean(ax):
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
fig, axs = plt.subplots(1, 4, figsize=(21, 5.6))
fig.suptitle("Is there anything in the axioms that sets a scale between one cell and the whole net? One thing: how close the net sits to its critical point.\n"
             "Near it the clock waves get a mass that can be as small as you like, but how close is a cost per cell the axioms don't set, and the only knob-free ratio is two waves",
             fontsize=12.5)
ax = axs[0]
for r, c in zip(R['runs'], cols):
    G = np.array(r['G1']); g = G / G[0]; n = next((i for i in range(1, 13) if g[i] < 4e-3), 13); z = np.arange(0, n)
    ax.semilogy(z, g[z], 'o-', color=c, ms=4, lw=1.5, label=f"temperature {r['T']:.2f}")
ax.set_xlabel('distance (cells)'); ax.set_ylabel("how much two planes' clocks still agree")
ax.set_ylim(1e-3, 1.3); ax.legend(frameon=False, fontsize=9)
ax.set_title('1. Above the critical point agreement fades', loc='left', fontsize=11); clean(ax)
ax = axs[1]; A = C['A3']; t = np.array([(r['T'] - A['Tc']) / A['Tc'] for r in A['rows']]); m = np.array([r['m1'] for r in A['rows']])
ax.loglog(t, m, 'o', color=dark, ms=8, label='measured mass of a clock wave')
x = np.logspace(-2, np.log10(0.6), 50)
ax.loglog(x, A['A'] * x ** A['nu'], color=grey, lw=1.5, label=f"fit: falls as t^{A['nu']:.2f} (3D XY: t^0.67)")
ax.axhline(1, color=ink, lw=0.8, ls=':'); ax.text(0.011, 1.08, 'one cell wide', fontsize=9, color=ink)
ax.text(0.011, 0.45, 'nearer the critical point:\nas light (as wide) as you like', fontsize=9, color=ink)
ax.set_xlabel('distance above the critical point, t = (T − Tc)/Tc'); ax.set_ylabel('mass (1 / width in cells)')
ax.legend(frameon=False, fontsize=9, loc='lower right'); ax.set_title('2. The mass runs to zero at the critical point', loc='left', fontsize=11); clean(ax)
ax = axs[2]; q = np.linspace(0, 0.8, 300); gam = C['A2']['gamma']
w2 = (2 * np.sin(q / 2)) ** 2 - gam ** 2 / 4
ax.plot(q, np.sqrt(np.clip(w2, 0, None)), color=dark, lw=2.5, label=f'memory dial fading (rate {gam}): starts at 0')
ax.plot(q, 2 * np.sin(q / 2), color=grey, lw=1.5, ls='--', label='no fading')
ax.plot(q, np.sqrt(0.2 + 4 * np.sin(q / 2) ** 2), color=warm, lw=2, label='for contrast: borrowed knob 0.1')
ax.set_xlabel('wave number'); ax.set_ylabel('frequency'); ax.set_ylim(0, 1)
ax.legend(frameon=False, fontsize=9, loc='upper left'); ax.set_title("3. Axiom 5's memory dial: fading, not a mass", loc='left', fontsize=11); clean(ax)
ax = axs[3]; r = P['runs'][0]; G1 = np.array(r['G1']); Cc = np.array(r['C'])
zs = np.arange(1, 6)
m2 = [math.acosh((Cc[z-1] + Cc[z+1]) / (2 * Cc[z])) for z in zs]
m1 = C['A4'][0]['m1']
ax.plot(zs, np.array(m2) / m1, 'o-', color=warm, lw=2, ms=6, label='charge-2 state, in charge-1 masses')
ax.axhline(2, color=dark, lw=1.5, label='two charge-1 waves'); ax.axhline(1, color=grey, lw=1, ls=':')
ax.text(1.05, 2.9, 'leptons would need 16.8 or 206.8', fontsize=9.5, color=ink)
ax.text(1.05, 0.6, 'past 5 cells the signal is below the noise', fontsize=9, color=ink)
ax.set_ylim(0, 3.3); ax.set_xlabel('distance read at (cells), temperature 2.30'); ax.set_ylabel('mass ratio')
ax.legend(frameon=False, fontsize=9, loc='lower right'); ax.set_title('4. The only knob-free ratio: two waves', loc='left', fontsize=11); clean(ax)
plt.tight_layout(rect=[0, 0, 1, 0.88]); plt.savefig('figures/sc1_a_scale.png', dpi=110, facecolor='white')
