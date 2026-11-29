"""DRAFT picture for plug-ins/ (Nov 28, 2026)."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
R = json.load(open("results.json"))
fig = plt.figure(figsize=(17, 6.2))
# A: the sorting
ax = fig.add_axes([0.01, 0.05, 0.42, 0.8]); ax.axis("off"); ax.set_xlim(0, 4); ax.set_ylim(0, 5)
inv = R["U5"]["inventory"]
cols = [("#9e9e9e", "#f5f5f5"), ("#1565c0", "#e3f2fd"), ("#2e7d32", "#e8f5e9"), ("#ef6c00", "#fff3e0")]
heads = ["Unit choices\n(no theory derives them)", "Pure numbers\n(derivable in principle)", "Already follow\nfrom the model", "Starting\ncondition"]
short = {"size of hbar": "size of ħ", "size of c": "size of c", "size of G": "size of G", "one mass scale": "one mass scale",
         "alpha_s at the Planck scale ~0.019 (gravity's weakness, m_p/m_Pl)": "strong coupling at\nPlanck ≈ 0.019\n(gravity's weakness)",
         "alpha ~1/137 (atoms, record strength)": "α ≈ 1/137\n(atoms, records)", "mass ratios, e.g. m_e/m_p": "mass ratios\n(m_e/m_p ...)",
         "stable atoms (hbar + Coulomb; bulk also needs Pauli)": "stable atoms\n(ħ + Coulomb;\nbulk: + Pauli)",
         "record strength (from alpha)": "record strength\n(from α)", "a blank past (cosmology)": "a blank past\n(cosmology)"}
for i, (key, items) in enumerate(inv.items()):
    ec, fc = cols[i]
    ax.add_patch(FancyBboxPatch((i + 0.05, 0.1), 0.9, 4.1, boxstyle="round,pad=0.03", fc=fc, ec=ec, lw=2))
    ax.text(i + 0.5, 4.5, heads[i], ha="center", va="center", fontsize=10, weight="bold", color=ec)
    for j, it in enumerate(items):
        ax.text(i + 0.5, 3.7 - 0.95*j, short[it], ha="center", va="center", fontsize=9)
ax.set_title("A. The seven outside inputs, sorted (U5)", fontsize=11, loc="left")
# B: units change, pure numbers don't
ax2 = fig.add_axes([0.47, 0.14, 0.24, 0.66])
hbar = 1.054571817e-34; c = 299792458.0; G = 6.67430e-11; mp = 1.67262192369e-27
systems = {"SI": (1, 1, 1), "cm-g-s": (1e-2, 1, 1e-3), "odd units": (3.7, 0.02, 41.0)}
names = ["ħ", "c", "G", "m_p", "α", "α_G", "m_e/m_p"]
pure = R["U1"]["pure"]
for s, (L, T, M) in systems.items():
    vals = [hbar/(M*L**2/T), c/(L/T), G/(L**3/(M*T**2)), mp/M] + pure
    ax2.plot(range(7), np.log10(np.abs(vals)), "o-", label=s, ms=6)
ax2.axvspan(3.5, 6.5, color="#e3f2fd")
ax2.text(5, -6, "pure numbers:\nsame in every\nunit system", ha="center", fontsize=9, color="#1565c0")
ax2.text(2.0, -36, "sizes: change\nwith the units", ha="center", fontsize=9, color="#616161")
ax2.set_xticks(range(7)); ax2.set_xticklabels(names); ax2.set_ylabel("log10 of the value")
ax2.legend(fontsize=8, loc="lower left"); ax2.set_title("B. Change units: only the pure numbers stay (U1)", fontsize=11)
# C: stable matter from hbar
ax3 = fig.add_axes([0.76, 0.14, 0.23, 0.66])
a0 = 5.29177e-11; a = np.linspace(0.15, 5, 400)*a0
EH = 13.6057
Eq = EH*((a0/a)**2 - 2*a0/a); Ec = -2*EH*a0/a
ax3.plot(a/a0, Eq, color="#2e7d32", lw=2.5, label="with ħ: floor at −13.6 eV")
ax3.plot(a/a0, Ec, color="#ef6c00", lw=2, ls="--", label="without ħ: no floor")
ax3.plot(1, -EH, "o", color="#2e7d32"); ax3.text(1.15, -EH - 6, "Bohr radius", fontsize=9)
ax3.set_ylim(-60, 40); ax3.axhline(0, color="k", lw=0.6)
ax3.set_xlabel("size of the atom (Bohr radii)"); ax3.set_ylabel("energy (eV)")
ax3.legend(fontsize=8, loc="upper right"); ax3.set_title("C. Stable atoms follow from ħ (U3)", fontsize=11)
fig.suptitle("DRAFT · Which plug-in values could be derived? Sizes are unit choices; what's left to derive is three kinds of pure number",
             fontsize=12)
fig.savefig("figures/pl1_plug_ins.png", dpi=130)
