"""Draws figures/rc1_ruler_check.png (run checks.py first)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
res = json.load(open('results.json'))
B, O, G, K, L, R = '#3d7cc9', '#e08a1e', '#2a9d6f', '#2b3440', '#c3cad3', '#c8553d'
def clean(ax):
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
fig, axs = plt.subplots(1, 3, figsize=(19, 5.9))
fig.suptitle("The ruler check: whole-frame sync, kept fair to relabelling at every order, gives the near-hole ruler stretch by itself (Einstein's, c = 1/2),\n"
             "and that frame rings exactly as GW250114 did; the exponential patch is that frame plus gravity's own energy counted a second time, as a negative source", fontsize=12.5)
ax = axs[0]; cs = np.linspace(0, 1, 101)
ax.axvspan(1/3, 1, color=G, alpha=0.15, lw=0); ax.text(0.68, 0.75, "GW250114 allows\nc >= 1/3", color=G, fontsize=10, ha='center')
ax.plot(cs, 2*cs - 1, color=K, lw=2.2); ax.axhline(0, color=L, lw=1)
ax.scatter([0], [-1], color=R, s=70, zorder=4); ax.text(0.04, -0.9, "exponential patch (c = 0):\nminus Newton's field energy", color=R, fontsize=9.5)
ax.scatter([0.5], [0], color=G, s=70, zorder=4); ax.text(0.52, -0.2, "frame sync (c = 1/2):\nempty space needs nothing", color=G, fontsize=9.5)
ax.set_xlabel("rulers e^(2U - cU^2): second-order term c"); ax.set_ylabel("extra source needed, in units of Newton's field energy")
ax.set_ylim(-1.2, 1.1); ax.set_title("1. What the fair sync cost needs in empty space", fontsize=11, loc='left'); clean(ax)
ax = axs[1]; Us = np.linspace(0, 2, 200)
ax.plot(Us, np.ones_like(Us), color=R, lw=2.2, label='exponential patch: budget kept at 1')
ax.plot(Us, 1 - Us**2/4, color=G, lw=2.2, label='frame sync (Einstein): leaks by U^2/4')
ax.plot(Us, 1 - Us**2/6, color=K, lw=1.2, ls='--', label='GW250114 needs at least this leak (second order)')
ax.scatter([2], [0], color=G, s=50, zorder=4); ax.text(1.62, 0.07, "horizon: the clock stops", fontsize=9.5, color=G)
ax.set_xlabel('U = M/r (isotropic r)'); ax.set_ylabel('clock rate x ruler length'); ax.set_ylim(-0.05, 1.12)
ax.legend(frameon=False, fontsize=9, loc='lower left'); ax.set_title('2. The clock-ruler budget near the hole', fontsize=11, loc='left'); clean(ax)
ax = axs[2]; xs = np.arange(2); w = 0.32
tone = [-15.3, 0.0]; cyc = [0.68, 1.0]
ax.bar(xs - w/2, tone, w, color=[R, G]); ax.set_ylabel('ringdown tone vs what was seen (%)', color=K)
ax.axhspan(-2, 2, color=G, alpha=0.15, lw=0)
ax2 = ax.twinx(); ax2.bar(xs + w/2, cyc, w, color=[R, G], alpha=0.45, hatch='//'); ax2.set_ylim(0, 1.25); ax2.set_ylabel('cycles before it fades, vs seen')
ax2.axhspan(0.9, 1.25, color=G, alpha=0.08, lw=0)
for i in range(2):
    ax.text(xs[i] - w/2, tone[i] - 1.2 if tone[i] < 0 else -1.6, f"{tone[i]:+.0f}%", ha='center', fontsize=10)
    ax2.text(xs[i] + w/2, cyc[i] + 0.03, f"{cyc[i]:.2f}", ha='center', fontsize=10)
ax.set_xticks(xs); ax.set_xticklabels(['exponential patch\n(4.4.29.29)', 'frame sync at every order\n(Kerr)']); ax.set_ylim(-19, 5)
ax.set_title('3. The ringing at spin 0.68 (solid: tone; hatched: cycles)', fontsize=11, loc='left')
for a in (ax, ax2): a.spines['top'].set_visible(False)
plt.tight_layout(rect=[0, 0, 1, 0.88]); plt.savefig('figures/rc1_ruler_check.png', dpi=110)
