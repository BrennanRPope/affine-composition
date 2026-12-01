"""Draws figures/cr1_critics.png from results.json (run checks.py first)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.special import airy
r = json.load(open('results.json'))
B, O, G, K, L, R, P = '#3d7cc9', '#e08a1e', '#2a9d6f', '#2b3440', '#c3cad3', '#c8553d', '#8a63b8'
def clean(ax):
    for sd in ['top', 'right']: ax.spines[sd].set_visible(False)
fig, axs = plt.subplots(1, 4, figsize=(21, 5.6), gridspec_kw=dict(width_ratios=[1, 1, 1, 1.15]))
fig.suptitle("The critics of emergent gravity, run against ours: neutrons and free fall miss us; galaxies leave us where GR is;\n"
             "the entanglement test forces a choice, and a crowd force can entangle like one coherent bulk operation when the net rings.",
             fontsize=12.5)
ax = axs[0]; z = np.linspace(0, 50, 600)
for l, c in zip(r['K1']['levels'][:3], [B, G, O]):
    an = l['height_um']/5.87
    psi = airy(z/5.87 - an)[0]; psi = psi/np.abs(psi).max()*0.45
    ax.plot(z, l['E_peV'] + psi, color=c, lw=2); ax.axhline(l['E_peV'], color=L, lw=0.8)
    ax.text(51, l['E_peV'], f"{l['E_peV']:.2f} peV", va='center', fontsize=9, color=c)
ax.plot(z, z*0.1027, color=K, lw=1.2); ax.text(4.5, 0.25, "Earth's pull, m g z", fontsize=9, color=K, rotation=40)
ax.set_xlim(0, 60); ax.set_ylim(0, 5.0); ax.set_xlabel('height above the mirror, micrometres'); ax.set_ylabel('neutron energy, peV')
ax.text(1, 4.95, f"ours: shifted by 10⁻²¹, still sharp\nentropic picture: ~4×10¹¹ k_B of\nentropy across the first state,\nwhich would wash it out",
        fontsize=9, color=K, va='top')
ax.set_title('1. Neutrons in Earth\'s field: miss us', fontsize=11, loc='left'); clean(ax)
ax = axs[1]; rk = np.array(r['K2']['r_kpc'])
ax.axhspan(215, 235, color=L, alpha=0.5, lw=0); ax.text(1, 238, 'observed, roughly flat', fontsize=9, color=K)
ax.plot(rk, r['K2']['v_ours'], color=G, lw=2.2, label='ours (= Newton here)')
ax.axhline(r['K2']['v_flat_eg'], color=P, lw=1.5, ls='--', label="Verlinde 2016's extra pull (outer)")
ax.set_ylim(0, 270); ax.set_xlabel('distance from the centre, kpc'); ax.set_ylabel('orbital speed, km/s')
ax.legend(frameon=False, fontsize=9, loc='lower right'); ax.set_title('2. Galaxies: where GR is, dark matter unexplained', fontsize=11, loc='left'); clean(ax)
ax = axs[2]
cols = [G, '#5fb08c', B, O, R, '#7a2c1f']
for d, c in zip(r['K3']['bulk'], cols):
    t = (np.arange(len(d['curve'])) + 1)*0.1
    ax.plot(t, d['curve'], color=c, lw=2, label=f"loss {d['kappa']:g} x frequency")
ax.set_xlabel('time, in swings of the shared mode / 2π'); ax.set_ylabel('entanglement between the two masses')
ax.set_xticks([0, 2*np.pi, 4*np.pi]); ax.set_xticklabels(['0', '1', '2']); ax.set_ylim(0, 1.05)
ax.legend(frameon=False, fontsize=8.5, loc='upper right', bbox_to_anchor=(1.0, 0.92))
ax.text(0.2, 1.0, 'rings, keeps energy: full entanglement', fontsize=9, color=G)
ax.set_title('3. A bulk mode entangles when it rings', fontsize=11, loc='left'); clean(ax)
ax = axs[3]; ax.axis('off')
rows = [("Neutron quantum states, COW", "misses us", G, "no entropy per step; our pull is an energy"),
        ("Verlinde's galaxies", "misses us, gap", O, "no extra pull; dark matter unexplained, as in GR"),
        ("Gravity-mediated entanglement", "open", B, "entangles if the net rings coherently"),
        ("Mean-field gravity", "would hurt", R, "Page-Geilker 1981; we don't take this branch"),
        ("Speed of gravity", "misses us", G, "if the sync rings at c (needed anyway)"),
        ("Equivalence, Nordtvedt", "misses us", G, "same frame for all; 4β - γ - 3 = 0"),
        ("Grain of the net (Lorentz)", "misses us", G, "Planck grain: photon late by 10⁻¹⁹ s")]
ax.set_title('4. Scorecard', fontsize=11, loc='left')
for i, (a_, b_, c_, d_) in enumerate(rows):
    y = 0.92 - i*0.135
    ax.text(0.0, y, a_, fontsize=10, color=K, transform=ax.transAxes, weight='bold')
    ax.text(0.0, y - 0.055, d_, fontsize=9, color=K, transform=ax.transAxes)
    ax.text(0.98, y, b_, fontsize=10, color=c_, transform=ax.transAxes, ha='right', weight='bold')
plt.tight_layout(rect=[0, 0, 1, 0.88]); plt.savefig('figures/cr1_critics.png', dpi=110); plt.close()
