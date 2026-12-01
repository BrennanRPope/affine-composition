"""Pictures for 6.2.9.2, from runs_results.json."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from checks import R, G, gaps, sl, b1, b4, s1, s4, cases  # noqa: E402

os.makedirs("figures", exist_ok=True)
TC = {2.0: "#8fb8ef", 4.0: "#2a6fdb", 6.0: "#d08a17", 8.0: "#c23b3b"}
LS = {0.002: "-", 0.0005: "--"}

fig, ax = plt.subplots(1, 2, figsize=(11, 4.8))
for (nu, T), g in gaps.items():
    ax[0].loglog(G, g, LS[nu], marker="o", ms=4, color=TC[T], label=f"t = {T:g}" if nu == 0.002 else None)
x = np.array([32, 768.0])
ax[0].loglog(x, 0.6 * 32 / x, "k:", lw=1, label="halve the grid spacing, halve the gap")
ax[0].plot([], [], "k-", label="viscosity 0.002"); ax[0].plot([], [], "k--", label="viscosity 0.0005")
ax[0].set_xlabel("grid points per side (finer to the right)"); ax[0].set_ylabel("gap to Navier–Stokes (velocity)")
ax[0].set_title("The graphics fluid closes on Navier–Stokes\nsmoothly: no kink, no floor down to 768²")
ax[0].legend(fontsize=8)
ax[1].loglog(G[:-1], b1, "o-", color="#18a058", label="no viscosity, out and back for t = 1")
ax[1].loglog(G[:-1], b4, "s-", color="#6b3fa0", label="no viscosity, out and back for t = 4")
ax[1].loglog(x, 0.04 * 32 / x, "k:", lw=1, label="first order")
ax[1].loglog(x, 0.17 * (32 / x) ** 0.4, "k-.", lw=1, label="h to the power 0.4")
ax[1].set_xlabel("grid points per side"); ax[1].set_ylabel("back-to-start miss (velocity)")
ax[1].set_title("With no viscosity: smooth too, but after roll-up\nit closes slowly (no smallest swirl to resolve)")
ax[1].legend(fontsize=8)
from matplotlib.ticker import NullFormatter
for a in ax:
    a.xaxis.set_minor_formatter(NullFormatter()); a.set_xticks([32, 64, 128, 256, 512]); a.set_xticklabels(["32", "64", "128", "256", "512"])
fig.tight_layout(); fig.savefig("figures/1-closes-smoothly.png", dpi=130); plt.close(fig)

fig, ax = plt.subplots(figsize=(6.4, 4.6))
mid = np.sqrt(G[1:] * G[:-1])
for (nu, T), s in sl.items():
    kk = R["k99"][str(nu)][str(T)]
    ax.semilogx(mid / kk, s, LS[nu], marker="o", ms=4, color=TC[T])
ax.axhline(1, color="k", lw=1, ls=":")
ax.set_xlabel("grid points per smallest swirl  (n ÷ k99)"); ax.set_ylabel("convergence rate (1 = first order)")
ax.set_ylim(0.4, 1.1)
from matplotlib.ticker import NullFormatter
ax.xaxis.set_minor_formatter(NullFormatter()); ax.set_xticks([2, 5, 10, 20, 50]); ax.set_xticklabels(["2", "5", "10", "20", "50"])
ax.set_title("The rate climbs smoothly toward first order\nas the grid gets finer than the smallest swirls")
from matplotlib.lines import Line2D
h = [Line2D([], [], color=TC[T], marker="o", label=f"t = {T:g}") for T in TC]
h += [Line2D([], [], color="k", ls="-", label="viscosity 0.002"), Line2D([], [], color="k", ls="--", label="viscosity 0.0005")]
ax.legend(handles=h, fontsize=8, loc="lower right")
fig.tight_layout(); fig.savefig("figures/2-rate-climbs.png", dpi=130); plt.close(fig)
print("ok")
