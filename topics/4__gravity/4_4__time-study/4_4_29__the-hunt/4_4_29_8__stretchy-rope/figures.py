"""Figure for 4.4.29.8, drawn from results.json (run checks.py first)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S = json.load(open("results.json"))["store"]
INK, MUTED = "#222222", "#6b6b6b"
C1, C2, C3 = "#c2553a", "#2f6db5", "#3d8a6b"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "text.color": INK, "axes.labelcolor": INK})
fig, axs = plt.subplots(1, 3, figsize=(15, 4.3))

ax = axs[0]
lam = np.array([float(k) for k in S["radius_plain"]]); r = np.array(list(S["radius_plain"].values()))
ax.plot(lam, r, "o-", color=C3, label="one tangle")
l3 = np.array([float(k) for k in S["radius_triple"]]); r3 = np.array(list(S["radius_triple"].values()))
ax.plot(l3, r3, "s-", color=C1, label="merged electron (three turns, with link turns)")
ax.set_xscale("log"); ax.set_yscale("log"); ax.minorticks_off()
ax.set_xticks([0.125, 0.25, 0.5, 1, 2, 4]); ax.set_xticklabels(["⅛", "¼", "½", "1", "2", "4"])
ax.set_yticks([1, 2, 4, 6]); ax.set_yticklabels(["1", "2", "4", "6"])
ax.set_xlabel("stiffness λ  (stretchy ← → stiff)"); ax.set_ylabel("core radius"); ax.legend(frameon=False, fontsize=8.5)
ax.set_title("(a) A stretchier rope makes a bigger tangle\n(radius ∝ 1/√λ)", fontsize=9.5, loc="left")

ax = axs[1]
lp = [float(k) for k in S["ratio_plain"]]; rp = list(S["ratio_plain"].values())
lg = [float(k) for k in S["ratio"]]; rg = list(S["ratio"].values())
ax.plot(lp, rp, "o-", color=MUTED, label="rope alone")
ax.plot(lg, rg, "o-", color=C2, label="rope with a turn on every link")
ax.axhline(1, color=INK, lw=0.8, ls="--")
ax.text(0.27, 1.01, "repel ↑", fontsize=8.5, color=MUTED); ax.text(0.27, 0.975, "attract ↓", fontsize=8.5, color=MUTED, va="top")
ax.set_xscale("log"); ax.minorticks_off(); ax.set_xticks([0.25, 0.5, 1, 2, 4]); ax.set_xticklabels(["¼", "½", "1", "2", "4"])
ax.set_xlabel("stiffness λ"); ax.set_ylabel("double tangle ÷ two single ones (energy)"); ax.legend(frameon=False, fontsize=8.5, loc="lower right")
ax.set_ylim(0.88, 1.4)
ax.set_title("(b) With link turns, stretchiness decides:\nlike tangles attract below λ = 1, repel above", fontsize=9.5, loc="left")

ax = axs[2]
cols = {"0.25": C3, "1.0": MUTED, "4.0": C1}
labs = {"0.25": "stretchy (λ = ¼): merge into one", "1.0": "balanced (λ = 1): barely move", "4.0": "stiff (λ = 4): fly apart"}
for k, e in S["electron"].items():
    sp = e["spread_over_time"]; cores = e["cores_over_time"]
    vals = [s if c > 1 else 0.0 for s, c in zip(sp, cores)]
    ax.plot(np.arange(len(vals)) * 1000, vals, "o-", color=cols[k], label=labs[k])
ax.set_xlabel("relaxation steps"); ax.set_ylabel("spread of the three tangles"); ax.legend(frameon=False, fontsize=8.5, loc=(0.3, 0.12))
ax.set_title("(c) An electron's three like tangles", fontsize=9.5, loc="left")
for a in axs:
    a.spines["top"].set_visible(False); a.spines["right"].set_visible(False)
fig.tight_layout(); fig.savefig("figures/sr1_stretchy_rope.png", dpi=150, bbox_inches="tight"); plt.close(fig)
print("figure written")
