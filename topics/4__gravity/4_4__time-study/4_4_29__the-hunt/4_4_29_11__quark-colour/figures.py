"""Figure for 4.4.29.11, drawn from results.json (run checks.py first)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S = json.load(open("results.json"))["store"]
INK, MUTED = "#222222", "#6b6b6b"
SLOT = ["#c2553a", "#2f6db5", "#3d8a6b"]
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "text.color": INK, "axes.labelcolor": INK})
fig, axs = plt.subplots(1, 4, figsize=(19, 4.5))
R0 = 1.8

def tup(q): return tuple(q) if isinstance(q, list) else eval(q) if isinstance(q, str) else q

ax = axs[0]
for s in ("0", "1", "2"):
    k = int(s); a = 0.2 + 2 * np.pi * k / 3
    ax.plot(R0 * np.cos(a), R0 * np.sin(a), "o", mfc="none", mec=SLOT[k], ms=11, mew=1.5)
    end = S["q3_ends"][s]
    full = [(x, y) for x, y, q in end if tup(q) == (1, 1)]
    ax.plot([full[0][0], full[1][0]], [full[0][1], full[1][1]], "-", color=SLOT[k], lw=2,
            label=f"odd strand started at place {k + 1}")
    ax.plot(*zip(*full), "o", color=SLOT[k], ms=8)
ax.plot(0, 0, "*", color=INK, ms=15, label="odd strand ends here, every time")
ax.set_xlim(-3.5, 3.5); ax.set_ylim(-3.5, 3.5); ax.set_aspect("equal")
ax.legend(frameon=False, fontsize=8, loc="lower left"); ax.set_xlabel("x"); ax.set_ylabel("y")
ax.set_title("(a) Held quark: the odd strand always takes the middle;\nrings = three starting places, lines = where the full strands end", fontsize=9.5, loc="left")

for ax, i, title in ((axs[1], 0, "(b) Stiff coil: two cores (the full strands)"), (axs[2], 1, "(c) Stretchy coil: three dips, the middle one is\nthe odd strand")):
    w = np.array(S["q3_w"][i])
    ax.imshow(w.T, origin="lower", cmap="Greys_r", vmin=0, vmax=1.05, extent=[-15, 15, -15, 15])
    ax.set_xlim(-7, 7); ax.set_ylim(-7, 7); ax.set_xlabel("x"); ax.set_ylabel("y")
    ax.set_title(title + " (width; dark = thin)", fontsize=9.5, loc="left")

ax = axs[3]
mk = {(1, 0): ("s", "#c2553a", "stiff-only half-tangle (1,0)"), (0, 1): ("^", "#2f6db5", "stretchy-only half-tangle (0,1)"),
      (1, 1): ("o", INK, "full strand (1,1)"), (1, -1): ("D", "#8a6bbf", "uncharged odd strand (1,-1)")}
first = {}
start = S["q1"][0]; end = S["q1"][-1]
for x, y, q in start:
    m, col, lab = mk.get(tup(q), ("x", MUTED, str(q)))
    ax.plot(x, y, m, mfc="none", mec=col, ms=9, mew=1.4, label=(lab + ", at the start") if lab not in first else None); first[lab] = 1
first = {}
for x, y, q in end:
    m, col, lab = mk.get(tup(q), ("x", MUTED, str(q)))
    ax.plot(x, y, m, color=col, ms=9, label=lab if lab not in first else None); first[lab] = 1
ax.set_xlim(-11, 11); ax.set_ylim(-11, 11); ax.set_aspect("equal"); ax.set_xlabel("x"); ax.set_ylabel("y")
ax.legend(frameon=False, fontsize=8, loc="lower left")
ax.set_title("(d) Miss: the uncharged odd strand splits, and its\nhalves drift away (filled = end of the run)", fontsize=9.5, loc="left")
for a in (axs[0], axs[3]):
    a.spines["top"].set_visible(False); a.spines["right"].set_visible(False)
fig.tight_layout(); fig.savefig("figures/qc1_quark_colour.png", dpi=150, bbox_inches="tight"); plt.close(fig)
print("figure written")
