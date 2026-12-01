"""Figure for 4.4.29.20: reads results.json from checks.py (run that first)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
r = json.load(open('results.json'))
B, O, G, K, L = '#3d7cc9', '#e08a1e', '#2a9d6f', '#44505c', '#c5ccd3'
col = {'clocks only': O, 'reciprocal cell': B, 'GR': G}
lab = {'clocks only': 'the axioms as they stand\n(clocks only)', 'reciprocal cell': 'one added rule\n(cell stretches as clock slows)', 'GR': 'general relativity'}
fig, axs = plt.subplots(2, 2, figsize=(12, 9))
fig.suptitle('Does space curve from the axioms alone?  No: moving the net\'s points never curves it.\n'
             'One added rule, a slow clock\'s cell is stretched by the same factor, gives the full measured values.', fontsize=12.5)

ax = axs[0, 0]
names = list(r['S1']['displacements']); vals = [r['S1']['displacements'][n]['curvature'] for n in names]
short = ['slack drawn in\nby a knot', 'a twist', 'a random\nwobble']
gr_val = r['S1']['gr_largest']
ax.bar(short + ['the stretch GR\nneeds (2U each way)'], vals + [gr_val], color=[O, O, O, G], width=0.55)
ax.set_yscale('log'); ax.set_ylim(1e-18, 1)
ax.axhspan(1e-18, 1e-14, color='#f1f3f5', zorder=0); ax.text(-0.3, 2.5e-14, 'below here: rounding error', ha='left', va='bottom', color=K, fontsize=9)
ax.set_ylabel('largest curvature on the grid'); ax.set_title('1. Moving points leaves space flat (Saint-Venant)', fontsize=11, loc='left')
for s in ['top', 'right']: ax.spines[s].set_visible(False)

ax = axs[0, 1]
x = np.linspace(2.2, 20, 300)
ax.plot(x, np.ones_like(x), color=O, lw=2, label=lab['clocks only'].replace('\n', ' '))
ax.plot(x, 1/(1-1/x), color=B, lw=2, label=lab['reciprocal cell'].replace('\n', ' '))
ax.plot(x, (1+0.5/x)/(1-0.5/x), color=G, lw=2, ls='--', label=lab['GR'])
ax.set_xlabel('distance from the mass (in units of GM/c², isotropic)'); ax.set_ylim(0.95, 1.9)
ax.set_ylabel('ruler gap between two circles ÷\ngap their circumferences imply')
ax.set_title('2. The ruler test: 1 means flat space', fontsize=11, loc='left'); ax.legend(frameon=False, fontsize=9)
for s in ['top', 'right']: ax.spines[s].set_visible(False)

ax = axs[1, 0]
ms = list(r['S2']); w = 0.25; xs = np.arange(2)
for i, m in enumerate(ms):
    v = [r['S2'][m]['bending_ratio'], r['S2'][m]['precession_ratio']]
    bb = ax.bar(xs + (i-1)*w, v, w*0.92, color=col[m], label=lab[m].replace('\n', ' '))
    ax.bar_label(bb, labels=[f"{r['S2'][m]['bending_arcsec']:.2f}\"", f"{r['S2'][m]['precession_arcsec_per_century']:.1f}\""], fontsize=8.5, color=K, padding=2)
ax.axhline(1, color=K, lw=1, ls=':'); ax.text(0.5, 1.015, 'measured', color=K, fontsize=9, ha='center')
ax.set_xticks(xs, ['light bent at the Sun\'s edge', 'Mercury\'s turn per century'])
ax.set_ylabel('share of the measured value'); ax.set_ylim(0, 1.5)
ax.set_title('3. Exact light paths and orbits', fontsize=11, loc='left'); ax.legend(frameon=False, fontsize=8.5, loc='upper center', ncol=1, bbox_to_anchor=(0.5, 1.0))
for s in ['top', 'right']: ax.spines[s].set_visible(False)

ax = axs[1, 1]; th = np.linspace(0, 2*np.pi, 400)
ax.fill(r['S3']['ring']['reciprocal cell']['b_crit']*1.10*np.cos(th), r['S3']['ring']['reciprocal cell']['b_crit']*1.10*np.sin(th), color='#eef3fa', zorder=0)
for m in ms:
    bc = r['S3']['ring'][m]['b_crit']
    ax.plot(bc*np.cos(th), bc*np.sin(th), color=col[m], lw=2.2, ls='--' if m == 'GR' else '-')
    ang = {'clocks only': -60, 'reciprocal cell': 35, 'GR': -30}[m]; a = np.radians(ang)
    ax.annotate(f"{lab[m].split(chr(10))[0]}: {bc:.2f} GM/c²", (bc*np.cos(a), bc*np.sin(a)), (7.0, 4.5 if m == 'reciprocal cell' else (-1.5 if m == 'GR' else -4.8)),
                color=col[m], fontsize=9, ha='left', va='center', arrowprops=dict(arrowstyle='-', color=col[m], lw=0.8))
ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-6.5, 15); ax.set_ylim(-6.5, 6.5)
ax.set_title('4. What the added rule predicts beyond: a black hole\'s shadow\n4.6% wider than GR (EHT allows about ±10%), and no horizon', fontsize=11, loc='left')
plt.tight_layout(rect=(0, 0, 1, 0.93)); plt.savefig('figures/sc1_space_curve.png', dpi=110, facecolor='white')
