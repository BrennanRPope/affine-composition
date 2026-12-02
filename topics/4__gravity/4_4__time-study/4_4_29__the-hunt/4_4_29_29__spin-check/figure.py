"""Draws figures/sc1_spin_check.png (run checks.py first)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
d = np.load('curves.npz'); res = json.load(open('results.json'))
B, O, G, K, L, R = '#3d7cc9', '#e08a1e', '#2a9d6f', '#2b3440', '#c3cad3', '#c8553d'
def clean(ax):
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
scale = 4.06/4.40; chis = d['chis']
fig, axs = plt.subplots(1, 4, figsize=(22, 5.8))
fig.suptitle("The spin check: spinning the throat widens the ringdown gap from about 4% to about 15%, and the ringing dies about a third too fast for any mass or spin,\n"
             "so reading LIGO's signal with our metric can't rescue it; the Sgr A* shadow stays allowed; the miss sits in the rulers' second-order term, which must be at least 2/3 of Einstein's", fontsize=12.5)
ax = axs[0]
ax.axhspan(0, 4, color=G, alpha=0.18, lw=0); ax.text(0.02, 4.6, "GW250114 allows 0 to +4%", color=G, fontsize=9.5)
ax.axhline(0, color=K, lw=1); ax.text(0.02, -1.6, "Einstein (Kerr)", color=K, fontsize=9.5)
ax.plot(chis, 100*d['row'][:, 1]*scale, color=R, lw=2.4, label='ours, same mass and spin')
g = res['S3']['gw_tone_l2']*100; ax.scatter([0.68], [g], color=R, s=60, zorder=4)
ax.annotate(f"GW250114's remnant\n(spin 0.68): {g:.0f}%", (0.68, g), (0.33, g - 2), fontsize=9.5, color=R,
            arrowprops=dict(arrowstyle='-', color=R, lw=1))
ax.set_xlabel('spin a/M'); ax.set_ylabel('ringdown tone vs Einstein (%)'); ax.set_ylim(-22, 7)
ax.set_title('1. Tone of the ringing: spin makes it worse', fontsize=11, loc='left'); clean(ax)
ax = axs[1]
ax.axhspan(res['S6']['Q_allowed_low'], 1.12, color=G, alpha=0.18, lw=0)
ax.text(0.02, 0.92, f"GW250114 allows {res['S6']['Q_allowed_low']:.2f} and up", color=G, fontsize=9.5)
ax.plot(chis, d['qs'], color=R, lw=2.4); ax.axhline(1, color=K, lw=1)
ax.text(0.02, 1.02, "Kerr at spin 0.68 (what was seen)", color=K, fontsize=9.5)
ax.text(0.25, 0.71, "ours, at any spin: best 0.68", color=R, fontsize=9.5)
ax.set_xlabel('spin a/M of our remnant'); ax.set_ylabel('cycles before the ringing fades, vs observed')
ax.set_ylim(0.5, 1.12); ax.set_title('2. How long it rings: mass cancels, so no refit helps', fontsize=11, loc='left'); clean(ax)
ax = axs[2]; tab = res['S4']['table']; sp_ = [0, 0.3, 0.68, 0.94]
for inc, ls in ((17, '-'), (90, '--')):
    ours = [res['S4']['zero'][1]/res['S4']['zero'][0] - 1] + [tab[f"{inc}_{c}"][1] for c in sp_[1:]]
    kerr = [0] + [tab[f"{inc}_{c}"][0] for c in sp_[1:]]
    ax.plot(sp_, 100*np.array(ours), color=R, ls=ls, lw=2.2, marker='o', label=f'ours, seen from {inc} deg')
    ax.plot(sp_, 100*np.array(kerr), color=K, ls=ls, lw=1.4, marker='o', label=f'Einstein, seen from {inc} deg')
ax.axhspan(-17, 1, color=G, alpha=0.15, lw=0); ax.axhspan(-13, 5, color=B, alpha=0.10, lw=0)
ax.text(0.5, -15.5, 'Sgr A*, 68%: VLTI (green), Keck (blue)', color=K, fontsize=9.5, ha='center')
ax.set_xlabel('spin a/M'); ax.set_ylabel("shadow size vs Schwarzschild's 3*sqrt(3) M (%)"); ax.set_ylim(-18, 8)
ax.legend(frameon=False, fontsize=8.5, loc='lower left', bbox_to_anchor=(0, 0.14), ncol=2); ax.set_title('3. The shadow: still allowed at every spin', fontsize=11, loc='left'); clean(ax)
ax = axs[3]
ax.plot(d['cs'], 100*d['tones']*scale, color=B, lw=2.2, label='no spin')
ax.plot(d['cs'], 100*d['tones']*scale*res['S5']['spin_amp'], color=R, lw=2.2, label='spin 0.68 (spinning construction)')
ax.axhspan(0, 4, color=G, alpha=0.18, lw=0); ax.axhline(0, color=K, lw=1)
c = res['S5']['c_needed']; ax.axvline(c, color=K, ls=':', lw=1.3); ax.axvline(0.5, color=K, ls='--', lw=1)
ax.text(c + 0.01, -6, f"needs c >= {c:.2f}", fontsize=9.5); ax.text(0.51, 6, "Einstein: c = 1/2", fontsize=9.5)
ax.text(0.01, -10, "c = 0: the\nexponential patch", fontsize=9.5, color=R)
ax.set_xlabel('rulers e^(2U - c U^2): second-order term c'); ax.set_ylabel('ringdown tone vs Einstein (%)'); ax.set_ylim(-20, 8)
ax.legend(frameon=False, fontsize=8.5, loc='lower right', bbox_to_anchor=(1, 0.02)); ax.set_title('4. Where it breaks: the rulers at second order', fontsize=11, loc='left'); clean(ax)
plt.tight_layout(rect=[0, 0, 1, 0.9]); plt.savefig('figures/sc1_spin_check.png', dpi=110)
