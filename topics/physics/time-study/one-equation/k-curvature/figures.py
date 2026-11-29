"""DRAFT figure: the law's k as curvature.  Run: python3 -I figures.py"""
import os, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
fig, ax = plt.subplots(1, 3, figsize=(16, 5.2))
u = np.linspace(0, 14, 2000)
cols = {90: "#b2182b", 75: "#e08214", 55: "#1a9850", 0: "#2166ac"}
for deg, c in cols.items():
    k = np.exp(1j * np.radians(deg))
    uu = u if deg == 90 else u[:int(len(u) * (0.35 if deg == 55 else 0.6))]
    if deg == 0: uu = np.linspace(0, 1.6, 100)
    A = (np.exp(-k * uu) - 1) / k if False else (np.exp(k * uu * 0.5) - 1) / k
    ax[0].plot(A.real, A.imag, color=c, lw=2, label=f"Wick angle {deg} deg" + (" (circle)" if deg == 90 else " (straight)" if deg == 0 else " (spiral)"))
ax[0].scatter([0], [0], color="black", s=25, zorder=5); ax[0].text(0.08, -0.25, "start", fontsize=8)
ax[0].scatter([0], [1], marker="*", s=160, color="#b2182b", zorder=5)
ax[0].text(-2.35, -0.95, "star: -1/k for the circle,\nits centre (his origin)", fontsize=8, color="#b2182b")
ax[0].set_aspect("equal"); ax[0].set_xlim(-2.4, 3.2); ax[0].set_ylim(-1.5, 3.2)
ax[0].set_title("(a) the law's chain at |k| = 1: k bends it", fontsize=10); ax[0].legend(fontsize=7.5, loc="upper right")
ax[0].set_xlabel("Re A"); ax[0].set_ylabel("Im A")
s = np.linspace(-np.pi, np.pi, 400)
for m, c in zip([1, 0.5, 0.25, 0.1], ["#b2182b", "#d6604d", "#f4a582", "#92c5de"]):
    A = (np.exp(1j * m * s * 1.0 / 1) - 1) / (1j * m)
    ax[1].plot(A.real, A.imag, color=c, lw=2, label=f"|k| = {m}: radius {1/m:g}")
ax[1].axhline(0, color="#2166ac", lw=2, ls="--", label="k -> 0: straight (flat, plain addition)")
ax[1].set_xlim(-4, 4); ax[1].set_ylim(-1.5, 6); ax[1].set_aspect("equal")
ax[1].set_title("(b) shrinking k: the circle flattens into a line", fontsize=10); ax[1].legend(fontsize=7.5, loc="upper right")
ax[1].set_xlabel("Re A"); ax[1].set_ylabel("Im A")
uu = np.linspace(0, 30, 400)
for deg, c in [(80, "#e08214"), (55, "#1a9850"), (30, "#7b3294")]:
    t = np.radians(deg)
    ax[2].semilogy(uu, np.sin(t) * np.exp(-np.cos(t) * uu), color=c, lw=2, label=f"law's chain, Wick angle {deg} deg")
a = np.exp(uu / 3)
ax[2].semilogy(uu, 1 / a**2, color="black", lw=1.5, ls="--", label="cosmic curvature share while accelerating")
ax[2].set_ylim(1e-12, 2); ax[2].set_xlabel("steps along the chain (or time)"); ax[2].set_ylabel("curvature")
ax[2].set_title("(c) limit at zero: always falling, never reaching 0", fontsize=10); ax[2].legend(fontsize=7.5, loc="lower left")
fig.suptitle("DRAFT  The law's dial k as curvature: circle at full Wick rotation, flat only in the limit", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.93])
fig.savefig(os.path.join(HERE, "figures", "kc1_k_curvature.png"), dpi=130)
print("wrote figures/kc1_k_curvature.png")
