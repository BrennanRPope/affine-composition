"""DRAFT. Pictures for the mean-index test (figures 12-14). Run: python3 figures_mean.py (needs matplotlib).
Reads meanindex.json (meanindex.py) and meanindex_fit.json (meanindex_fit.py)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from meanindex_fit import feats

GR, RD, BL, OR, GY = '#2e9e4f', '#d43b3b', '#2a6fdb', '#e08a1e', '#888888'
CLS_COL = {'E-E': GR, 'E-H': '#9b59b6', 'E-IH': '#c39bd3', 'H-H': RD, 'H-IH': '#e67e22', 'IH-IH': '#a04000', 'CU': '#5d6d7e'}
M = [r for r in json.load(open('meanindex.json')) if r['passes']]
FIT = json.load(open('meanindex_fit.json'))
y = np.array([r['Delta_exact'] for r in M]); Lw = np.array([len(r['word']) for r in M])

def save(fig, name):
    fig.savefig('figures/' + name, dpi=130, bbox_inches='tight'); plt.close(fig); print(name)

# ---- Figure 12: the mean index against the word length ----
fig, ax = plt.subplots(1, 2, figsize=(15, 5.4))
for k in ['H-H', 'CU', 'H-IH', 'IH-IH', 'E-IH', 'E-H', 'E-E']:
    s = np.array([r['klass'] == k for r in M])
    if s.any():
        ax[0].scatter(Lw[s], y[s], s=14 if k != 'E-E' else 40, color=CLS_COL[k], label='%s (%d)' % (k, s.sum()),
                      zorder=3 if k == 'E-E' else 2, edgecolor='k' if k == 'E-E' else 'none', lw=0.5)
c = FIT['letters only']['coeffs'][0]; xx = np.array([0, Lw.max()])
ax[0].plot(xx, c * xx, 'k--', lw=1, label='Delta = %.3f x letters' % c)
ax[0].set_xlabel('letters in the free-group word'); ax[0].set_ylabel('mean index Delta (index gained per lap, on average)')
ax[0].set_title('The mean index grows with the word, about %.2f per letter' % c)
ax[0].legend(fontsize=8, title='stability class (count)')
pl = y / Lw
ax[1].hist(pl, bins=60, color=GY)
for k in ['E-E']:
    s = np.array([r['klass'] == k for r in M])
    for v in pl[s]: ax[1].axvline(v, color=GR, lw=1)
ax[1].set_xlabel('Delta per letter'); ax[1].set_ylabel('orbits')
ax[1].set_title('Delta per letter: mean %.3f, spread (sd) %.3f\ngreen lines: the stable (E-E) orbits'
                % (FIT['Delta_per_letter']['mean'], FIT['Delta_per_letter']['sd']))
save(fig, 'fig12-mean-index-vs-letters.png')

# ---- Figure 13: held-out misses of each model ----
names = ['letters only', 'letters + reversals', 'price per run length', 'period T* (not from the word)']
fig, ax = plt.subplots(figsize=(11, 5.2))
for i, nm in enumerate(names):
    res = np.array(FIT[nm]['res'])
    ax.scatter(res, i + (np.random.default_rng(i).random(len(res)) - 0.5) * 0.5, s=6, color=[OR, BL, GR, GY][i], alpha=0.6)
    ax.text(ax.get_xlim()[1] if False else 0, i + 0.38, 'sd %.2f, within 1/2: %.0f%%' %
            (FIT[nm]['heldout_abs_sd'], 100 * FIT[nm]['within_half']), ha='center', fontsize=9)
ax.axvspan(-0.5, 0.5, color=GR, alpha=0.12, label='within 1/2: close enough to say something about the fractional part')
ax.set_yticks(range(len(names))); ax.set_yticklabels(names)
ax.set_xlabel('held-out miss: true Delta minus predicted Delta (fit on 4/5 of the orbits, tested on the other 1/5)')
ax.set_title('How well does the word predict the mean index on orbits it has not seen?')
ax.legend(fontsize=8, loc='lower right')
save(fig, 'fig13-heldout-misses.png')

# ---- Figure 14: does the word know the fractional part, where stability lives? ----
ee = [i for i, r in enumerate(M) if r['klass'] == 'E-E']
pr = np.array(FIT['price per run length']['pred'])
fig, ax = plt.subplots(figsize=(6.4, 6))
ax.scatter(pr[ee] % 2, y[ee] % 2, s=45, color=GR, edgecolor='k', lw=0.5)
ax.plot([0, 2], [0, 2], 'k--', lw=0.8)
ax.set_xlim(0, 2); ax.set_ylim(0, 2)
ax.set_xlabel('predicted Delta mod 2 (price per run length, held out)'); ax.set_ylabel('true Delta mod 2')
ax.set_title('Stable orbits: the word would have to put each dot on the line\nmiss sd %.2f; a blind guess gives %.2f'
             % (FIT['stable_fraction_miss_sd'], FIT['uniform_miss_sd']))
save(fig, 'fig14-stable-fraction.png')
