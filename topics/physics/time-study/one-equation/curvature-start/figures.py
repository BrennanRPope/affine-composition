"""DRAFT figure for curvature round 2.  Run: python3 -I figures.py"""
import os, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
fig, ax = plt.subplots(1, 3, figsize=(16, 4.9), gridspec_kw={"width_ratios": [1, 1.25, 1]})

t = np.linspace(-2, 2, 400)
ax[0].plot(t, np.cosh(t), color="#b2182b", lw=2.2, label="closed: stops at its waist")
ax[0].plot(t, np.exp(t), color="#444444", lw=2, ls="--", label="flat (the cusp): never stops")
tp = t[t > 0.02]
ax[0].plot(tp, np.sinh(tp), color="#2166ac", lw=2, ls=":", label="open: never stops")
ax[0].scatter([0], [1], s=60, color="#b2182b", zorder=5)
ax[0].annotate("moment of rest:\nthe law's tie holds", (0, 1), (-1.9, 3.2), fontsize=9, color="#b2182b",
               arrowprops=dict(arrowstyle="->", color="#b2182b"))
ax[0].set_ylim(0, 5); ax[0].set_xlabel("time (units of sqrt(3/Lambda))"); ax[0].set_ylabel("size of space, a")
ax[0].set_title("(a) only closed space stands still"); ax[0].legend(fontsize=8, loc="upper right")

dN = np.linspace(-1.5, 8, 400)
ax[1].semilogy(dN, np.exp(-2 * dN), color="black", lw=2)
ax[1].axhline(0.003, color="#444444", ls="--", lw=1); ax[1].text(5.6, 0.0042, "Planck + BAO limit", fontsize=8)
ax[1].axhline(1e-4, color="#2166ac", ls="-.", lw=1); ax[1].text(5.6, 1.4e-4, "cosmic-variance floor", fontsize=8, color="#2166ac")
ax[1].axvspan(2.9, 4.6, color="#1a9850", alpha=0.15); ax[1].text(3.0, 2e-5, "visible\nwindow", fontsize=8, color="#1a9850")
x_hh = -0.5 * np.log(0.063)
ax[1].scatter([x_hh], [0.063], marker="X", s=110, color="#b2182b", zorder=5)
ax[1].annotate("Hartle-Hawking (weight e^+entropy):\nleast inflation, |Omega_k| ~ 0.06\nruled out", (x_hh, 0.063), (2.4, 0.12),
               fontsize=8, color="#b2182b", arrowprops=dict(arrowstyle="->", color="#b2182b"))
ax[1].errorbar([-0.5 * np.log(0.044)], [0.044], yerr=[[0.015], [0.018]], fmt="o", color="#7b3294", ms=5)
ax[1].text(1.75, 0.05, "Planck-only hint", fontsize=8, color="#7b3294")
ax[1].annotate("", (8.0, 1.5e-6), (-1.2, 1.5e-6), arrowprops=dict(arrowstyle="->", color="#1a9850", lw=2))
ax[1].text(-1.3, 2.4e-6, "tunneling (the law's settling sign):\nmany e-folds, closed but invisible", fontsize=8, color="#1a9850")
ax[1].set_ylim(1e-6, 2); ax[1].set_xlabel("extra e-folds of inflation, dN"); ax[1].set_ylabel("closed curvature today, |Omega_k|")
ax[1].set_title("(b) where each starting weight lands")

N = np.linspace(45, 70, 100)
ax[2].plot(N, 1 - 2 / N, color="black", lw=2, label="plateau with the law's slope sqrt(2/3)\n(Starobinsky)")
ax[2].axhspan(0.9649 - 0.0042, 0.9649 + 0.0042, color="#999999", alpha=0.3, label="Planck 2018 (1 sigma)")
ax[2].axhspan(0.9743 - 0.0034, 0.9743 + 0.0034, color="#e08214", alpha=0.3, label="ACT + Planck + DESI (1 sigma)")
ax[2].set_xlabel("e-folds before the end of inflation, N"); ax[2].set_ylabel("tilt of early ripples, n_s")
ax[2].set_title("(c) the law's slope as the inflation plateau"); ax[2].legend(fontsize=8, loc="lower right")
fig.suptitle("DRAFT  Curvature round 2: the law's sign picks the start that hides curvature", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(HERE, "figures", "cs1_curvature_start.png"), dpi=130)
print("wrote figures/cs1_curvature_start.png")
