"""DRAFT figure for the LIGO check."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open("results.json")); lo, med, hi = R["published"]
fig, ax = plt.subplots(figsize=(10, 3.8))
ax.axvspan(lo, hi, color="#1f6fb4", alpha=0.25, label=f"published range for α, LIGO–Virgo events to Oct 2019 ({lo:.1f} to {hi:.1f})")
ax.axvline(med, color="#1f6fb4", lw=2, label=f"published middle value α = {med}")
cols = {"2": "#2e9e4f", "3": "#c2189b", "4": "#e08a1e", "6": "#c8343a"}
for i, (D, a) in enumerate(R["alpha"].items()):
    y = 0.5; ty = 0.66 if i % 2 == 0 else 0.30
    ax.plot(a, y, "o", ms=11, color=cols[D]); ax.text(a, ty, f"D = {D}", ha="center", color=cols[D], fontsize=10)
ax.set_xlim(0, 40); ax.set_ylim(0, 1); ax.set_yticks([])
ax.set_xlabel("area step α (Planck areas per step) = 4 ln D")
sec = ax.secondary_xaxis("top", functions=(lambda a: np.exp(np.asarray(a)/4), lambda D: 4*np.log(np.clip(D, 1e-9, None))))
sec.set_xticks([1, 2, 3, 6, 10, 49, 1000, 8000]); sec.set_xlabel("states per step D")
ax.legend(fontsize=8, loc="lower right")
ax.set_title("lc1. The chain's counts against real ringdowns: 2, 3, 4 and 6 states all sit inside the allowed range,\n"
             "and the data don't prefer area steps over plain general relativity (log odds 0.1 ± 0.6)", fontsize=10, pad=34)
plt.tight_layout(); plt.savefig("figures/lc1_counts_vs_ligo.png", dpi=150); plt.close()
