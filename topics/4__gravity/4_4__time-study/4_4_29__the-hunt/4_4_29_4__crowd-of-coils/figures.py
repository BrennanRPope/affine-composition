"""Figures for 4.4.29.4, drawn from results.json (run checks.py first)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = json.load(open("results.json"))
INK, MUTED, GRID = "#222222", "#6b6b6b", "#d9d9d9"
POS, NEG, ACC = "#c2553a", "#2f6db5", "#3d8a6b"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "text.color": INK, "axes.labelcolor": INK})

N = 64
yy, xx = np.mgrid[0:N, 0:N] - (N - 1) / 2
fig, axs = plt.subplots(1, 3, figsize=(12, 4.3))
def arrows(ax, th, col, step=4, title=""):
    s = slice(2, N, step)
    ax.quiver(xx[s, s], yy[s, s], np.cos(th[s, s]), np.sin(th[s, s]), color=col, pivot="mid", scale=22, width=0.006)
    ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([]); ax.set_title(title, fontsize=9.5, loc="left")
arrows(axs[0], np.full((N, N), 0.7), ACC, title="(a) Coils all lined up: no cost,\nthe same everywhere. Empty space?")
arrows(axs[1], np.array(R["bump_start"]) + 0.7, MUTED, title="(b) A misaligned spot with no net turn:\nit smooths away (cost 9.7 → 0.0003)")
v = np.array(R["vortex_relaxed"])
arrows(axs[2], v, POS, title="(c) A tangle: the coils turn once going\nround. It can't smooth away (winding stays 1)")
t = np.linspace(0, 2 * np.pi, 100)
axs[2].plot(12 * np.cos(t), 12 * np.sin(t), color=INK, lw=1, ls="--")
axs[2].text(0, -16, "any loop round it counts 1 turn", ha="center", fontsize=8.5)
fig.savefig("figures/cc1_empty_space_and_a_tangle.png", dpi=150, bbox_inches="tight"); plt.close(fig)

fig, axs = plt.subplots(1, 4, figsize=(14, 3.8))
ax = axs[0]
Rs, c = np.array(R["Rs"]), np.array(R["cost_R"])
ax.plot(Rs, c, "o-", color=POS); ax.set_xscale("log"); ax.minorticks_off(); ax.set_xticks(Rs); ax.set_xticklabels([str(x) for x in Rs]); ax.set_xlabel("size of the crowd R (log)"); ax.set_ylabel("cost of one tangle")
ax.set_title("(a) One tangle costs π ln R:\nits misfit reaches out forever", fontsize=9.5, loc="left")
ax = axs[1]
ds = np.array(R["ds"])
ax.plot(ds, np.array(R["opp"]) - R["opp"][0], "o-", color=ACC, label="+1 and −1: cost rises apart → attract")
ax.plot(ds, np.array(R["same"]) - R["same"][0], "o-", color=NEG, label="+1 and +1: cost falls apart → repel")
ax.set_xscale("log"); ax.minorticks_off(); ax.set_xticks(ds); ax.set_xticklabels([str(x) for x in ds]); ax.set_xlabel("separation d (log)"); ax.set_ylabel("change in cost"); ax.legend(fontsize=7.5, frameon=False, loc="lower left")
ax.set_title("(b) Two tangles: force 2π/d,\nsign decides pull or push", fontsize=9.5, loc="left")
ax = axs[2]
k5 = R["K5 miss: the pull is charge-like, not gravity-like"]
vals = [k5["clump_of_400_same_sign_pull"], k5["clump_of_400_mixed_sign_pull"]]
ax.bar([0, 1], vals, color=[POS, MUTED], width=0.55)
ax.set_xticks([0, 1]); ax.set_xticklabels(["400, one sign", "400, mixed signs"])
for i, vv in enumerate(vals): ax.text(i, vv + 0.3, f"{vv:.2f}", ha="center", fontsize=9)
ax.set_ylabel("pull on a test tangle 200 away")
ax.set_title("(c) Gravity test: mixed signs cancel,\nlike charge. Gravity never cancels", fontsize=9.5, loc="left")
ax = axs[3]
r = np.arange(1, 30)
ax.plot(r, R["prof_xi2"], color=POS, label="ξ = 2"); ax.plot(r, R["prof_xi4"], color=NEG, label="ξ = 4")
ax.axhline(1, color=GRID, lw=1); ax.set_xlabel("distance from the tangle's centre"); ax.set_ylabel("coil width")
ax.legend(frameon=False, fontsize=8.5)
ax.set_title("(d) The width dial sets the size:\nwidth 0 at the centre, back over ξ", fontsize=9.5, loc="left")
for a in axs:
    a.spines["top"].set_visible(False); a.spines["right"].set_visible(False)
fig.tight_layout()
fig.savefig("figures/cc2_pull_and_size.png", dpi=150, bbox_inches="tight"); plt.close(fig)
print("figures written")
