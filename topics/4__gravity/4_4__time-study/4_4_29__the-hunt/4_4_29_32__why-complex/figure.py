"""Draws figures/wc1_why_complex.png (run checks.py first)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
res = json.load(open('results.json'))
G, B, O, K, L, R = '#2a9d6f', '#3d7cc9', '#e08a1e', '#2b3440', '#c3cad3', '#c8553d'
def clean(ax):
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
fig, axs = plt.subplots(2, 2, figsize=(16, 11))
fig.suptitle("Why complex: octonions break the operation's grouping; reals and quaternions can't hold one quarter turn shared by every cell,\n"
             "which the clock axioms ask for; complex numbers can, and then give one time and three space directions", fontsize=13)
ax = axs[0, 0]; ax.axis('off'); ax.set_title('1. The ladder of rungs', fontsize=11.5, loc='left')
rungs = [("octonions", "break the grouping a∘(b∘c) = (a∘b)∘c (axiom 1)", R, "ruled out"),
         ("quaternions", "a pair of cells has a real centre: no shared quarter turn", R, "ruled out"),
         ("complex", "one quarter turn, shared by sync; 1 + 3; nothing hidden from local reads", G, "survives"),
         ("reals", "no turn of its own; separate turns hide half the joint record", R, "ruled out")]
for i, (a, b, c, v) in enumerate(rungs):
    y = 0.86 - i*0.24
    ax.add_patch(plt.Rectangle((0.02, y - 0.08), 0.96, 0.16, transform=ax.transAxes, fc='white', ec=c, lw=2))
    ax.text(0.05, y + 0.025, a, fontsize=12, weight='bold', color=K, transform=ax.transAxes, va='center')
    ax.text(0.05, y - 0.035, b, fontsize=9.6, color='#44505c', transform=ax.transAxes, va='center')
    ax.text(0.95, y + 0.025, v, fontsize=10.5, color=c, transform=ax.transAxes, va='center', ha='right', weight='bold')
ax = axs[0, 1]; w = res['W1']; names = list(w)
ax.bar(range(4), [max(w[n], 1e-16) for n in names], color=[G, G, G, R]); ax.set_yscale('log')
ax.set_xticks(range(4)); ax.set_xticklabels(names); ax.set_ylabel('largest |(a∘b)∘c − a∘(b∘c)|')
ax.axhline(1e-12, color=L, ls='--', lw=1); ax.text(0.05, 3e-12, 'rounding', color='#44505c', fontsize=9)
ax.set_title("2. The operation's grouping on each rung (axiom 1)", fontsize=11.5, loc='left'); clean(ax)
ax = axs[1, 0]; d = res['W2']
x = np.arange(2); wd = 0.35
ax.bar(x - wd/2, [d['sep_states'], d['sync_states']], wd, color=K, label='parameters in the joint record')
ax.bar(x + wd/2, [d['sep_reach'], d['sync_reach']], wd, color=[O, G], label='parameters reads at each cell can reach')
ax.set_xticks(x); ax.set_xticklabels(['two cells, separate turns\n(real quantum mechanics)', 'two cells, turns synced to one\n(complex)'])
ax.text(wd/2, d['sep_reach'] + 1, f"{d['sep_states'] - d['sep_reach']} hidden", color=O, fontsize=10, ha='center')
ax.text(1 + wd/2, d['sync_reach'] + 1, 'nothing hidden', color=G, fontsize=10, ha='center')
ax.legend(frameon=False, fontsize=9.5, loc='upper right'); ax.set_ylim(0, 40)
ax.set_title("3. Syncing the turn (axiom 3) leaves no record that no cell can read", fontsize=11.5, loc='left'); clean(ax)
ax = axs[1, 1]; d = res['W3']; names = list(d)
ax.bar(range(3), [d[n]['centre'] for n in names], color=[R if not d[n]['central_quarter_turn'] else G for n in names])
for i, n in enumerate(names):
    ax.text(i, d[n]['centre'] + 0.15, 'shared quarter turn: ' + ('yes' if d[n]['central_quarter_turn'] else 'no'), ha='center', fontsize=10)
ax.set_xticks(range(3)); ax.set_xticklabels(names); ax.set_ylabel("size of the pair's centre (untouched by every local turn)")
ax.set_ylim(0, 5); ax.set_title("4. Can a pair of cells share one quarter turn?", fontsize=11.5, loc='left'); clean(ax)
plt.tight_layout(rect=[0, 0, 1, 0.93]); plt.savefig('figures/wc1_why_complex.png', dpi=110, facecolor='white')
