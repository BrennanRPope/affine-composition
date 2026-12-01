"""Figure for 4.4.29.13: the suspect, drawn. Panels (b) and (c) read 4.4.29.10's results.json."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Circle

INK, MUTED = "#222222", "#6b6b6b"
STIFF, STRETCHY, LINK = "#c2553a", "#2f6db5", "#3d8a6b"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "text.color": INK})
fig, axs = plt.subplots(1, 3, figsize=(16, 5.2), gridspec_kw={"width_ratios": [1.35, 1, 1]})

ax = axs[0]; ax.set_xlim(-0.6, 3.6); ax.set_ylim(-1.15, 2.9); ax.set_aspect("equal"); ax.axis("off")
pts = [(0, 0), (1.5, 0), (3, 0), (0, 1.5), (1.5, 1.5), (3, 1.5)]
for (x, y) in pts:
    for dx, dy in ((1.5, 0), (0, 1.5)):
        if (x + dx, y + dy) in pts:
            ax.plot([x, x + dx], [y, y + dy], color=LINK, lw=2.2, zorder=1)
rng = np.random.default_rng(3)
for k, (x, y) in enumerate(pts):
    a1, a2 = (0.25, 0.9) if k != 4 else (2.2, 3.6)
    for ang, r, col in ((a1, 0.36, STIFF), (a2, 0.26, STRETCHY)):
        ax.add_patch(Circle((x, y), r, fill=False, ec=col, lw=1.3, zorder=2))
        ax.add_patch(FancyArrowPatch((x, y), (x + r * np.cos(ang), y + r * np.sin(ang)), arrowstyle="-|>", mutation_scale=9, color=col, lw=1.4, zorder=3))
ax.text(1.5, 2.25, r"every point: two of the law's coils at k = i, $u = w\,e^{i\theta}$", ha="center", fontsize=9)
ax.text(1.5, 2.6, "red: stiff (width costly to change)   blue: stretchy (width cheap)", ha="center", fontsize=8.5, color=MUTED)
ax.text(1.5, -0.62, r"every link (green): one shared law turn $U = e^{-ihA}$", ha="center", fontsize=9, color=LINK)
ax.text(1.5, -0.95, "cost = mismatch across links + width away from 1 + twist round each square", ha="center", fontsize=8.5, color=MUTED)
ax.set_title("(a) The rope: two coils per point, joined by a shared turn", fontsize=10, loc="left")

S = json.load(open("../4_4_29_10__held-electron/results.json"))["store"]["maps"]
for ax, key, t in ((axs[1], "w1", "(b) A particle: the held electron, stiff coil.\nThree tangles, each a whole turn"),
                   (axs[2], "w2", "(c) Same electron, stretchy coil: one shared\nthin bag that holds the three at one size")):
    ax.imshow(np.array(S[key]).T, origin="lower", cmap="Greys_r", vmin=0, vmax=1.05, extent=[-15, 15, -15, 15])
    ax.set_xlim(-8, 8); ax.set_ylim(-8, 8); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(t + " (width; dark = thin)", fontsize=9.5, loc="left")
fig.tight_layout(); fig.savefig("figures/su1_the_suspect.png", dpi=150, bbox_inches="tight"); plt.close(fig)
print("figure written")
