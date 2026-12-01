"""Figure for 4.4.29.10, drawn from results.json (run checks.py first)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S = json.load(open("results.json"))["store"]
INK, MUTED = "#222222", "#6b6b6b"
C1, C2, C3 = "#c2553a", "#2f6db5", "#3d8a6b"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "text.color": INK, "axes.labelcolor": INK})
fig, axs = plt.subplots(1, 4, figsize=(19, 4.3), gridspec_kw={"width_ratios": [1.15, 1.15, 1, 1]})

ax = axs[0]
ax.plot(S["ds"], S["rel"]["stiff+stretchy"], "o-", color=C1, label="one stiff coil + one stretchy coil")
ax.plot(S["dsc"], S["rel"]["both stiff"], "o-", color=C2, label="both coils stiff")
ax.plot(S["dsc"], S["rel"]["both stretchy"], "o-", color=C3, label="both coils stretchy")
ax.axhline(0, color=INK, lw=0.8, ls="--")
ax.set_ylim(-1.0, 1.3); ax.set_xlabel("distance between two like tangles"); ax.set_ylabel("energy (relative to far apart)")
ax.legend(frameon=False, fontsize=8.5, loc="upper right")
ax.set_title("(a) Only the mixed pair has a favourite distance:\nattract far off, repel close up", fontsize=9.5, loc="left")

ax = axs[1]
e = S["electron"]; steps = np.arange(len(e["0.8"]["spread"])) * 1000
ax.plot(steps, e["0.8"]["spread"], "o-", color=C1, label="started close")
ax.plot(steps, e["3.0"]["spread"], "o-", color=C2, label="started wide")
ax.set_xlabel("relaxation steps"); ax.set_ylabel("spread of the three tangles"); ax.set_ylim(0, 3.4)
ax.legend(frameon=False, fontsize=8.5, loc="lower right")
ax.set_title("(b) An electron's three tangles settle at one size\nfrom either side, still three", fontsize=9.5, loc="left")

for ax, key, title in ((axs[2], "w1", "(c) Stiff coil: three separate cores"), (axs[3], "w2", "(d) Stretchy coil: one shared dip, a bag")):
    w = np.array(S["maps"][key])
    ax.imshow(w.T, origin="lower", cmap="Greys_r", vmin=0, vmax=1.05, extent=[-15, 15, -15, 15])
    ax.set_xlim(-8, 8); ax.set_ylim(-8, 8); ax.set_xlabel("x"); ax.set_ylabel("y")
    ax.set_title(title + "\n(width; dark = thin)", fontsize=9.5, loc="left")
for a in axs[:2]:
    a.spines["top"].set_visible(False); a.spines["right"].set_visible(False)
fig.tight_layout(); fig.savefig("figures/he1_held_electron.png", dpi=150, bbox_inches="tight"); plt.close(fig)
print("figure written")
