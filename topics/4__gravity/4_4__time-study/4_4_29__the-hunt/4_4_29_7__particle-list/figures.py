"""Figure for 4.4.29.7, drawn from results.json (run checks.py first)."""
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
st = S["states"]; x = np.arange(len(st))
ax.bar(x, [d["count"] for d in st], color=C3, width=0.6)
ax.set_xticks(x); ax.set_xticklabels([d["charge"] for d in st])
for i, d in enumerate(st):
    ax.text(i, d["count"] + 0.08, d["particle"].replace(" (3 colours)", "\n×3 colours"), ha="center", fontsize=7.8)
ax.set_ylim(0, 4.1); ax.set_yticks([0, 1, 2, 3]); ax.set_xlabel("charge (turns ÷ 3)"); ax.set_ylabel("states")
ax.set_title("(a) The 15 states left once opposite turns\ncancel: the first generation, in thirds", fontsize=9.5, loc="left")

ax = axs[1]
ax.step(S["pm"]["t"], S["pm"]["count"], where="post", color=C1, lw=2, label="+1 with −1: both go")
ax.step(S["mixed"]["t"], S["mixed"]["count"], where="post", color=C2, lw=2, ls="--", label="+1, −1, +1: one +1 is left")
ax.set_xlabel("relaxation steps"); ax.set_ylabel("tangles"); ax.set_yticks([0, 1, 2, 3]); ax.set_ylim(-0.2, 3.4)
ax.legend(frameon=False, fontsize=8.5)
ax.set_title("(b) Opposite tangles annihilate, so mixed\ntriplets decay (the 'no mixing' rule)", fontsize=9.5, loc="left")

ax = axs[2]
a = np.array(S["electron"]["start"]); b = np.array(S["electron"]["end"])
ax.scatter(a[:, 0], a[:, 1], s=40, color=MUTED, label="start")
ax.scatter(b[:, 0], b[:, 1], s=40, color=C1, label="after relaxing")
for p, q in zip(sorted(a.tolist(), key=lambda v: np.arctan2(v[1], v[0])), sorted(b.tolist(), key=lambda v: np.arctan2(v[1], v[0]))):
    ax.annotate("", q, p, arrowprops=dict(arrowstyle="->", color=MUTED, lw=0.8))
ax.set_xlim(-40, 40); ax.set_ylim(-40, 40); ax.set_aspect("equal"); ax.legend(frameon=False, fontsize=8.5, loc="lower right")
ax.set_xticks([]); ax.set_yticks([])
ax.set_title("(c) Miss: an electron's three like tangles\nfly apart; nothing in the crowd holds them", fontsize=9.5, loc="left")
for a_ in axs[:2]:
    a_.spines["top"].set_visible(False); a_.spines["right"].set_visible(False)
fig.tight_layout(); fig.savefig("figures/pl1_the_particle_list.png", dpi=150, bbox_inches="tight"); plt.close(fig)
print("figure written")
