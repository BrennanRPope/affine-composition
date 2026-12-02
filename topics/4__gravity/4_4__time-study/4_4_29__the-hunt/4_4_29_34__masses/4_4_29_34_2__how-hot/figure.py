"""Draws figures/hh1_how_hot.png from runs_results.json, runs_dims_results.json, results.json."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = json.load(open('runs_results.json')); D = json.load(open('runs_dims_results.json')); C = json.load(open('results.json'))
A = json.load(open('../4_4_29_34_1__a-scale/results.json'))['A3']
blue, dark, warm, grey, ink = '#3d7cc9', '#1f3f73', '#e08a1e', '#c3cad3', '#44505c'
Tc = 2.2018
def clean(ax):
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
fig, axs = plt.subplots(1, 4, figsize=(21, 5.6))
fig.suptitle("What sets how hot the clock net is? Only the cost it starts with. Started blank it stays cold; started with no shared zero (every clock's turn its own, at rest)\n"
             "it settles about 2% below its critical point, with no knob, in 3D only. That gives a scale of a few cells, not the powers of ten masses would need",
             fontsize=12.5)
ax = axs[0]
for r, c in zip([x for x in R['runs'] if x['A'] == 1.0], (dark, blue, warm)):
    t = [x['t'] for x in r['rows']]; T = [x['T'] for x in r['rows']]
    ax.plot(t, T, color=c, lw=1.2, label=f"{r['L']}³ cells, run {r['seed']}")
ax.axhline(Tc, color=ink, lw=1, ls='--'); ax.text(900, Tc + 0.04, 'critical point 2.20', fontsize=9, color=ink)
ax.set_ylim(0, 2.6); ax.set_xlabel('time'); ax.set_ylabel('temperature (read from the clocks\' rates)')
ax.legend(frameon=False, fontsize=9, loc='lower right'); ax.set_title('1. No shared zero: settles just below it', loc='left', fontsize=11); clean(ax)
ax = axs[1]; H = C['H1']
ax.plot([x['start_cost'] for x in H], [x['T'] for x in H], 'o-', color=dark, ms=8, lw=1.5, label='settled temperature')
ax.annotate('no shared zero', (H[-1]['start_cost'], H[-1]['T']), textcoords='offset points', xytext=(-40, -45), fontsize=9, color=ink, ha='center', arrowprops=dict(arrowstyle='-', color=ink, lw=0.8))
ax.annotate('turns spread half as far', (H[0]['start_cost'], H[0]['T']), textcoords='offset points', xytext=(8, -4), fontsize=9, color=ink)
ax.axhline(Tc, color=ink, lw=1, ls='--'); ax.set_xlabel('starting cost per cell'); ax.set_ylabel('temperature')
ax.set_ylim(1.3, 2.4); ax.legend(frameon=False, fontsize=9, loc='lower right')
ax.set_title('2. Every start keeps its own heat', loc='left', fontsize=11); clean(ax)
ax = axs[2]; d = [r['d'] for r in D['runs']]; T = [r['T'] for r in D['runs']]
ax.plot(d, T, 'o', color=dark, ms=10, label='settled, no-shared-zero start')
ax.plot([2, 3], [0.893, Tc], '_', color=warm, ms=30, mew=3, label='where agreement sets in (known)')
for r in D['runs']:
    ax.annotate(f"agreement {r['m']:.2f}", (r['d'], r['T']), textcoords='offset points', xytext=(12, -4), fontsize=9, color=ink)
ax.text(1.75, 1.75, 'too hot', fontsize=9.5, color=ink); ax.text(3.05, 1.85, 'just below', fontsize=9.5, color=ink); ax.text(3.6, 2.6, 'agreeing side', fontsize=9.5, color=ink)
ax.set_xticks([2, 3, 4]); ax.set_xlim(1.7, 4.6); ax.set_ylim(0, 3.5); ax.set_xlabel('dimensions'); ax.set_ylabel('temperature')
ax.legend(frameon=False, fontsize=9, loc='lower right', markerscale=0.6); ax.set_title('3. Only in 3D does it land near the point', loc='left', fontsize=11); clean(ax)
ax = axs[3]; x = np.logspace(-2.2, np.log10(0.6), 60)
ax.loglog(x, 1 / (A['A'] * x ** A['nu']), color=grey, lw=2, label='width from 4.4.29.34.1')
h = C['H4']; ax.loglog([h['t']], [h['width']], 'o', color=warm, ms=11, label=f"no-shared-zero start: about {h['width']:.0f} cells")
ax.set_xlabel('distance from the critical point, |T − Tc|/Tc'); ax.set_ylabel('width (cells)')
ax.text(0.007, 0.6, 'a particle is about 10²⁰ cells\nif a cell is the Planck length', fontsize=9, color=ink)
ax.set_ylim(0.4, 40); ax.legend(frameon=False, fontsize=9, loc='upper right'); ax.set_title('4. The scale it gives: a few cells', loc='left', fontsize=11); clean(ax)
plt.tight_layout(rect=[0, 0, 1, 0.88]); plt.savefig('figures/hh1_how_hot.png', dpi=110, facecolor='white')
