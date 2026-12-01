"""Figure for 4.4.29.21: reads results.json from checks.py (run that first)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
r = json.load(open('results.json'))
B, O, G, K, L = '#3d7cc9', '#e08a1e', '#2a9d6f', '#44505c', '#c5ccd3'
fig, axs = plt.subplots(2, 3, figsize=(17, 9.5))
fig.suptitle('Can the stretch come free from clock sync?  Not from syncing rates.  Yes, if each point syncs a whole frame, its clock and its rulers together,\n'
             'with the cheapest-shape cost that doesn\'t charge for moving points: then γ = 1 with nothing tuned, and the fixed spacetime budget follows from it.', fontsize=12.5)

ax = axs[0, 0]
shades = ['#c9dbf0', '#93b7e3', '#5e93d4', B]
for (it, prof), col in zip(sorted(r['T1']['profile'].items(), key=lambda t: int(t[0])), shades):
    ax.plot(np.arange(len(prof)), prof, color=col, lw=2, label=f'after {it} sync steps')
ax.set_xlabel('cells from the held clock'); ax.set_ylabel('clock offset (held clock = 1)'); ax.set_yscale('log'); ax.set_ylim(1e-4, 1.5); ax.set_xlim(0, 18)
ax.set_title('1. Brennan\'s dance: the offset ripples outward', fontsize=11, loc='left'); ax.legend(frameon=False, fontsize=9)
for s in ['top', 'right']: ax.spines[s].set_visible(False)

ax = axs[0, 1]
rr = np.linspace(3, 30, 200); U0 = 0.01
ax.plot(rr, U0/rr, color=G, lw=2, ls='--', label='stretch GR needs (U, first order)')
ax.plot(rr, (U0/rr**2)**2, color=O, lw=2, label='stretch syncing rates gives (slope², second order)')
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('distance from the mass (cells)'); ax.set_ylabel('fractional stretch of a cell')
ax.set_title('2. Syncing rates alone: the stretch\nis far too small', fontsize=11, loc='left'); ax.legend(frameon=False, fontsize=9)
ax.text(3.1, 1.5e-5, 'only differences between clocks are real\n(no shared clock), so sync sees slopes,\nnever the offset itself', fontsize=9, color=K)
for s in ['top', 'right']: ax.spines[s].set_visible(False)

ax = axs[0, 2]
g3 = np.linspace(0.6, 6, 300); gam = (2 + g3)/(2*g3)      # the general formula with c2 = -2, c4 = -1 (see checks_output)
ax.plot(g3, gam, color=B, lw=2)
ax.axhline(1, color=K, lw=1, ls=':'); ax.text(5.9, 1.04, 'measured γ = 1', ha='right', color=K, fontsize=9)
ax.plot([2], [1], 'o', color=G, ms=9, zorder=5)
ax.annotate('the one cost that doesn\'t charge\nfor moving points (Fierz–Pauli)', (2, 1), (2.6, 1.55), color=G, fontsize=9.5,
            arrowprops=dict(arrowstyle='-', color=G, lw=0.8))
ax.set_xlabel('one of the sync cost\'s free numbers (c3, others held)'); ax.set_ylabel('γ: how much the rulers stretch per unit of clock slowing')
ax.set_ylim(0, 2.2); ax.set_title('3. Syncing frames: γ is free until the cost\nis fair to moving points', fontsize=11, loc='left')
for s in ['top', 'right']: ax.spines[s].set_visible(False)

ax = axs[1, 0]
t3 = r['T3']['cases']; nm = list(t3)
t5 = r['T5']['cases']; n5 = list(t5)
vals_b = [t3[n]['bending'] for n in nm] + [t5[n5[0]]['bending']]
vals_m = [t3[n]['mercury'] for n in nm] + [t5[n5[0]]['mercury']]
lab3 = ['budget along\nthe pull, lift\'s rate', 'budget along\nthe pull, rate²\n= 1 − 2M/r', 'budget every\nway (the patch)', 'frames + the\nlift (axioms\nnow)']
xs = np.arange(4); w = 0.36
b1 = ax.bar(xs - w/2, vals_b, w*0.92, color=B, label='light bending')
b2 = ax.bar(xs + w/2, vals_m, w*0.92, color=O, label='Mercury\'s turn')
ax.bar_label(b2, labels=[f"{v:.2f}" for v in vals_m], fontsize=9, color=K, padding=2)
ax.axhline(1, color=K, lw=1, ls=':'); ax.set_xticks(xs, lab3, fontsize=8.5); ax.set_ylim(0, 1.35)
ax.set_ylabel('share of the measured value'); ax.legend(frameon=False, fontsize=9, loc='upper right', ncol=2)
ax.set_title('4. Light and Mercury: the budget alone needs the\nright clock; frames + the lift give both', fontsize=11, loc='left')
for sd in ['top', 'right']: ax.spines[sd].set_visible(False)

ax = axs[1, 1]
t4 = r['T4']['runs']; nm4 = list(t4)
lab4 = ['frame sync\'s\nfair cost', '+ clock\nstiffness', 'half the\ncross term', 'separate\nsprings', 'size term\nflipped']
vals = [t4[n]['gamma'] for n in nm4]
cols = [G if abs(v - 1) < 1e-6 else L for v in vals]
bb = ax.bar(lab4, vals, color=cols, width=0.6); ax.bar_label(bb, labels=[f"{v:.2f}" for v in vals], fontsize=9, color=K, padding=2)
ax.axhline(1, color=K, lw=1, ls=':'); ax.axhline(0, color=L, lw=1)
ax.set_ylabel('γ at the cheapest shape'); ax.set_ylim(-1.3, 1.4); ax.tick_params(axis='x', labelsize=9)
ax.set_title('5. One cheapest-shape cost over the net:\nγ = −c/(2b), set by two of its numbers', fontsize=11, loc='left')
for sd in ['top', 'right']: ax.spines[sd].set_visible(False)

ax = axs[1, 2]; ax.axis('off')
ax.set_title('6. Three ways to get the stretch', fontsize=11, loc='left')
rows = [('', 'γ', 'what else it says'),
        ('sync rates only\n(axioms as they stand)', '≈ 0', 'half the light bending;\nruled out'),
        ('the patch\n(cell stretches as\nclock slows)', '1', 'no horizon; shadow 4.6%\nwider than GR; by hand'),
        ('sync whole frames,\ncheapest fair cost', '1', 'budget follows; waves at\nlight speed, two polarisations;\nknown completion: full GR')]
ys = [0.92, 0.7, 0.44, 0.14]
for (a_, b_, c_), y in zip(rows, ys):
    wgt = 'bold' if y == 0.92 else 'normal'
    colr = {0.7: O, 0.44: K, 0.14: G}.get(y, K)
    ax.text(0.0, y, a_, fontsize=9.5, va='center', color=colr, weight=wgt); ax.text(0.45, y, b_, fontsize=11, va='center', ha='center', color=colr, weight='bold')
    ax.text(0.53, y, c_, fontsize=9, va='center', color=K, weight=wgt)
for y in (0.82, 0.58, 0.3): ax.axhline(y, color='#e3e7eb', lw=1)
plt.tight_layout(rect=(0, 0, 1, 0.93)); plt.savefig('figures/ss1_sync_stretch.png', dpi=110, facecolor='white')
