"""Draws figures/on1_other_nets.png from results.json, settle_results.json and
tc_fine_results.json (run checks.py first)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import nets
C = json.load(open('results.json')); S = json.load(open('settle_results.json')); F = json.load(open('tc_fine_results.json'))
blue, dark, warm, grey, ink, light = '#3d7cc9', '#1f3f73', '#e08a1e', '#c3cad3', '#44505c', '#9aa4ae'
def clean(ax):
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
fig, axs = plt.subplots(1, 4, figsize=(22, 6.2))
fig.suptitle("Does the near-miss hold on other nets? No. On a random 3D net (no knob) the no-shared-zero start lands 12% below its critical point, and a sparser one 48% above:\n"
             "the cubic grid's 1.7% was a coincidence of the grid. Brain-like long links that sync stop the net looking 3D; read as entanglement threads (no sync) they change nothing",
             fontsize=12, y=1.01)
# 1: where each net settles
ax = axs[0]; R = C['rows']
order = [('sc', 'cubic grid', ink), ('bcc', 'body-centred grid', ink), ('fcc', 'face-centred grid', ink),
         ('delaunay', 'random net (no knob)', blue), ('rgg6', 'random, 6 links', blue), ('rgg12', 'random, 12 links', blue),
         ('sw02', 'brain-like, 2% long, syncing', warm), ('sw10', 'brain-like, 10% long, syncing', warm),
         ('cut10', 'brain-like, 10% as threads', warm)]
y = np.arange(len(order))[::-1]
ax.axvspan(-2, 2, color=grey, alpha=0.5, lw=0)
ax.axvline(0, color=ink, lw=1, ls='--')
for yy, (k, lab, c) in zip(y, order):
    v = 100 * (R[k]['ratio'] - 1)
    ax.barh(yy, v, color=c, height=0.6)
    ax.text(v + (1.5 if v > 0 else -1.5), yy, f"{v:+.0f}%", va='center', ha='left' if v > 0 else 'right', fontsize=9, color=ink)
ax.set_yticks(y); ax.set_yticklabels([o[1] for o in order], fontsize=9)
ax.set_xlim(-30, 60); ax.set_xlabel('settled temperature above (+) or below (−) the critical point, %')
ax.text(3, -0.85, '← within 2% (shaded)', ha='left', fontsize=8.5, color=ink)
ax.set_ylim(-1.2, len(order) - 0.4)
ax.set_title('1. Only the cubic grid lands within 2%', loc='left', fontsize=11); clean(ax)
# 2: a slice of the brain-like net
ax = axs[1]
n0 = 900; N, pairs = nets._delaunay(n0, 3); Lb = n0 ** (1 / 3)
rng = np.random.default_rng(3); p = rng.uniform(0, Lb, (n0, 3))
pr = nets._rewire(N, pairs, 0.05, 3); have = {tuple(e) for e in pairs}
sl = p[:, 2] < 1.6
for (i, j) in pr:
    if not (sl[i] and sl[j]): continue
    a, b = p[i], p[j]
    if (np.abs(a - b) > Lb / 2).any(): continue
    long = tuple((i, j)) not in have
    ax.plot([a[0], b[0]], [a[1], b[1]], color=warm if long else light, lw=1.6 if long else 0.6, zorder=2 if long else 1)
ax.scatter(p[sl, 0], p[sl, 1], s=9, color=dark, zorder=3)
ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
for s in ax.spines.values(): s.set_visible(False)
ax.plot([], [], color=light, lw=1, label='short links (Delaunay)'); ax.plot([], [], color=warm, lw=1.6, label='a few long links')
ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.02), ncol=2, frameon=False, fontsize=9)
ax.set_title('2. A brain-like net: random points, short links, a few long ones (a slice)', loc='left', fontsize=11)
# 3: does it still look 3D?
ax = axs[2]; r = np.arange(1, 9)
by = {x['name']: x for x in S if x['seed'] == 1}
for k, lab, c, ls in [('delaunay', 'random net', blue, '-'), ('cut10', '10% as entanglement threads', dark, '--'),
                      ('sw02', '2% long links that sync', warm, '-'), ('sw10', '10% long links that sync', '#b5530f', '-')]:
    ax.plot(r, by[k]['ball'], color=c, ls=ls, marker='o', ms=4, label=lab)
ax.plot(r, 16 * r ** 3 / 1.0 * 0.62, color=grey, lw=2, zorder=0, label='3D growth (r³)')
ax.axhline(8000, color=ink, lw=0.8, ls=':'); ax.text(1.05, 8800, 'whole net', fontsize=8.5, color=ink)
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xticks(r); ax.set_xticklabels(r)
ax.set_xlabel('links away (r)'); ax.set_ylabel('clocks within r links')
ax.legend(fontsize=8.5, frameon=False, loc='lower right')
ax.set_title('3. Syncing long links: no longer 3D; threads: still 3D', loc='left', fontsize=11); clean(ax)
# 4: how each critical point is found (random net)
ax = axs[3]; d = F['delaunay']
ax.plot(d['T'], d['R1000'], 'o-', color=light, label='1000 clocks')
ax.plot(d['T'], d['R8000'], 'o-', color=blue, label='8000 clocks')
ax.axvline(d['Tc'], color=ink, ls='--', lw=1); ax.text(d['Tc'] + 0.01, 1.85, f"critical point {d['Tc']:.2f}", fontsize=9, color=ink)
ax.annotate(f"no-shared-zero start settles at {R['delaunay']['T']:.2f},\noff this plot to the left", (6.5, 1.6), fontsize=9, color=warm)
ax.set_xlabel('temperature'); ax.set_ylabel('⟨m⁴⟩/⟨m²⟩²  (1 = agreeing, 2 = not)')
ax.legend(fontsize=9, frameon=False, loc='upper left')
ax.set_title('4. Random net: where the two sizes cross is its critical point', loc='left', fontsize=11); clean(ax)
plt.tight_layout(); plt.savefig('figures/on1_other_nets.png', dpi=110, bbox_inches='tight')
