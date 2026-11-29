"""DRAFT figure for the curvature-miss round.  Run: python3 -I figures.py"""
import os, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
OL = 0.685
fig, ax = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
lines = [(OL, "tie read literally today (0.685)", "#b2182b", "-"),
         (0.003, "Planck + BAO limit, 2 sigma", "#444444", "--"),
         (0.001, "DESI + CMB limit, 3 sigma", "#444444", ":"),
         (1e-4, "cosmic-variance floor (~1e-4)", "#2166ac", "-.")]
zs = np.logspace(-1, 3, 400)
ax[0].loglog(1 + zs, OL / (1 + zs)**2, color="black", lw=2, label="tie set at z_set, then diluted")
ax[0].axvspan(1, 15.1, color="#b2182b", alpha=0.08)
ax[0].text(1.3, 2e-5, "ruled out\n(z_set < 14)", color="#b2182b", fontsize=9)
ax[0].set_xlabel("1 + z_set  (when the tie was set)")
ax[0].set_ylabel("closed curvature today, |Omega_k|")
ax[0].set_title("(a) tie set once, then diluted")
dN = np.linspace(0, 8, 400)
ax[1].semilogy(dN, np.exp(-2 * dN), color="black", lw=2, label="tie at the waist, then inflation")
ax[1].axvspan(0, 2.9, color="#b2182b", alpha=0.08)
ax[1].axvspan(2.9, 4.6, color="#1a9850", alpha=0.15)
ax[1].text(0.2, 2e-5, "ruled out", color="#b2182b", fontsize=9)
ax[1].text(3.0, 2e-5, "visible\nwindow", color="#1a9850", fontsize=9)
ax[1].text(6.1, 2e-4, "closed, but\ntoo small to see", color="#555555", fontsize=9)
ax[1].set_xlabel("extra e-folds of inflation beyond the minimum, dN")
ax[1].set_title("(b) tie at the moment of rest (no-boundary waist)")
for a_ in ax:
    for y, lab, c, ls in lines:
        a_.axhline(y, color=c, ls=ls, lw=1, label=lab)
    a_.set_ylim(1e-5, 2)
ax[0].legend(fontsize=8, loc="upper right")
fig.suptitle("DRAFT  Curvature miss: where the law's tie Lambda = 3/L^2 could hold", fontsize=12)
fig.text(0.5, 0.005, "Torsion today is not the answer: its term falls as a^-6 and must be below 6e-22 to spare nucleosynthesis (check C6).",
         ha="center", fontsize=9, color="#555555")
fig.tight_layout(rect=[0, 0.04, 1, 0.95])
fig.savefig(os.path.join(HERE, "figures", "cv1_curvature_miss.png"), dpi=130)
print("wrote figures/cv1_curvature_miss.png")
