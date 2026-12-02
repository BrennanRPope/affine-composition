"""Draws figures/cp1_critical_point.png from runs_results.json and results.json."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = json.load(open('runs_results.json')); K = json.load(open('results.json'))
Ls = sorted({r['L'] for r in R}); cols = {8: '#9ab7dc', 12: '#3d7cc9', 16: '#1f3f73'}
def rows(L): return sorted([r for r in R if r['L'] == L], key=lambda r: r['e'])
def T(r): return 0.5 * (r['T_kin'] + r['T_conf'])
def clean(ax):
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
fig, axs = plt.subplots(1, 3, figsize=(17, 5.6))
fig.suptitle("The clock net built from the axioms (3D, no heat bath, nothing tuned) has one critical point: there its coarse-graining flow\n"
             "stands still and agreement spans the whole net; on either side the flow runs to all-agree or none-agree", fontsize=12.5)
ax = axs[0]
for L in Ls:
    rr = rows(L); ax.plot([T(r) for r in rr], [r['m2'] for r in rr], 'o-', color=cols[L], lw=2, ms=5, label=f'{L}³ cells')
ax.axvline(2.2017, color='#c3cad3', ls='--'); ax.text(2.215, 0.36, 'known 3D XY\ncritical point', fontsize=9, color='#44505c')
ax.set_xlabel('temperature, read off the clocks\' own rates'); ax.set_ylabel('agreement² (|mean of all clocks|²)')
ax.legend(frameon=False); ax.set_title('1. Agreement fades at one temperature', loc='left', fontsize=11); clean(ax)
ax = axs[1]
for L in Ls:
    rr = rows(L); ax.plot([T(r) for r in rr], [r['ratio'] for r in rr], 'o-', color=cols[L], lw=2, ms=5, label=f'{L}³ cells')
if 'K4' in K: ax.plot(K['K4']['Tc'], K['K4']['ratio'], '*', color='#e08a1e', ms=18, label='crossing (fixed point)')
ax.axhline(1, color='#c3cad3', lw=1); ax.axhline(2, color='#c3cad3', lw=1)
ax.text(1.93, 1.04, 'all agree', fontsize=9, color='#44505c'); ax.text(2.6, 2.03, 'none agree', fontsize=9, color='#44505c')
ax.set_xlabel('temperature'); ax.set_ylabel('shape of the agreement, ⟨m⁴⟩/⟨m²⟩²')
ax.legend(frameon=False, loc='center left'); ax.set_title('2. Sizes cross at one point', loc='left', fontsize=11); clean(ax)
ax = axs[2]
for L in Ls:
    rr = rows(L); ax.plot([r['T_kin'] for r in rr], [r['T_conf'] for r in rr], 'o', color=cols[L], ms=6, label=f'{L}³ cells')
x = np.linspace(1.85, 2.95, 2); ax.plot(x, x, color='#c3cad3', ls='--')
ax.set_xlabel('temperature from the rates (motion)'); ax.set_ylabel('temperature from the turns alone')
ax.legend(frameon=False); ax.set_title('3. The net settles by itself: two readings agree', loc='left', fontsize=11); clean(ax)
plt.tight_layout(rect=[0, 0, 1, 0.9]); plt.savefig('figures/cp1_critical_point.png', dpi=110, facecolor='white')
