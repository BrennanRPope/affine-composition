"""Draws figures/fs1_free_sizes.png from runs_results.json and vortex_profile.json."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = json.load(open('runs_results.json')); V = json.load(open('vortex_profile.json'))
cols = {12: '#9ab7dc', 16: '#3d7cc9', 24: '#1f3f73'}; grey = '#c3cad3'; ink = '#44505c'; warm = '#e08a1e'
def clean(ax):
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
fig, axs = plt.subplots(1, 4, figsize=(21, 5.6))
fig.suptitle("Letting each clock's size move as well as its turn: the axioms alone either never settle or keep cores one point wide;\n"
             "a borrowed size-holding cost gives cores a width, but its knob sets it, and near the critical point the turns multiply rather than widen",
             fontsize=12.5)
ax = axs[0]
b0, a0 = R['F1']['0.0']; b5, a5 = R['F1']['0.5']
ax.bar([0, 1], [max(a0, 1e-30), a5], color=[ink, warm], width=0.55)
ax.set_yscale('log'); ax.set_ylim(1e-30, 1)
ax.set_xticks([0, 1]); ax.set_xticklabels(['sync cost only\n(sizes free)', 'with a size-holding\ncost (borrowed)'])
ax.text(0, 3e-27, f'{a0:.0e}\nstays empty', ha='center', fontsize=9, color=ink)
ax.text(1, a5 * 3, f'{a5:.0%}', ha='center', fontsize=10, color=ink)
ax.set_ylabel('share of energy reaching short waves\n(all of it started in long waves)')
ax.set_title('1. Sync cost alone: the net never settles', loc='left', fontsize=11); clean(ax)
ax = axs[1]
F3 = R['F3']; lam = np.array([float(k) for k in F3]); rh = np.array([F3[k]['r_half'] for k in F3])
ax.loglog(lam, rh, 'o', color='#3d7cc9', ms=8, label='core radius at rest')
x = np.logspace(np.log10(0.015), np.log10(1.2), 50); c = json.load(open('results.json'))['F3_const']
ax.loglog(x, c / np.sqrt(x), color=warm, lw=2, label=f'{c:.2f} / √knob')
ax.axhline(1, color=grey, ls='--'); ax.text(3, 1.08, 'one cell', fontsize=9, color=ink)
ax.set_xlabel('knob of the borrowed size-holding cost'); ax.set_ylabel('core radius (cells), where size² = ½')
ax.legend(frameon=False); ax.set_title('2. The width is whatever the knob says', loc='left', fontsize=11); clean(ax)
ax = axs[2]
T = [v['T'] for v in V]; fr = [v['core_fraction'] for v in V]
ax.axvspan(1.05, 1.15, color='#f3e1c6'); ax.text(1.06, 0.05, 'critical\npoint', fontsize=9, color=ink)
ax.plot(T, fr, 'o-', color='#1f3f73', lw=2, ms=6)
ax.set_ylim(0, 1); ax.set_xlabel('temperature'); ax.set_ylabel('share of cells touching a kept turn')
ax.set_title('3. Near the critical point turns multiply', loc='left', fontsize=11); clean(ax)
ax = axs[3]
for L in sorted({r['L'] for r in R['F4']}):
    rr = sorted([r for r in R['F4'] if r['L'] == L], key=lambda r: r['T'])
    ax.errorbar([r['T'] for r in rr], [r['xi_size'] for r in rr], yerr=[r['xi_size_sd'] for r in rr], fmt='o-',
                color=cols[L], lw=2, ms=5, capsize=3, label=f'{L}³ cells')
ax.axvspan(1.05, 1.15, color='#f3e1c6'); ax.axhline(1, color=grey, ls='--')
ax.set_ylim(0, 4); ax.set_xlabel('temperature'); ax.set_ylabel('how far a size ripple reaches (cells)')
ax.legend(frameon=False); ax.set_title('4. Size ripples stay a few cells', loc='left', fontsize=11); clean(ax)
plt.tight_layout(rect=[0, 0, 1, 0.88]); plt.savefig('figures/fs1_free_sizes.png', dpi=110, facecolor='white')
