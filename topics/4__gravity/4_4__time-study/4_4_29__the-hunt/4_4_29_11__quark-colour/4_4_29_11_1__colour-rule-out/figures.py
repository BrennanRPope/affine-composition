"""Draws figures/cr1_colour_rule_out.png from results.json."""
import json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle, Circle

R = json.load(open("results.json"))
GOOD, BAD, NONE, INK, MUTED = "#0aac23", "#dc3c3d", "#f2f2f2", "#1a1a1a", "#6b6b6b"
os.makedirs("figures", exist_ok=True)
fig = plt.figure(figsize=(13.5, 7))

# panel 1: the two kinds of three
ax = fig.add_axes([0.02, 0.12, 0.25, 0.8]); ax.set_xlim(0, 10); ax.set_ylim(0, 12); ax.axis("off")
ax.set_title("1. Two kinds of \"three\"", loc="left", fontsize=12, color=INK)
o = (3.0, 8.2)
for (dx, dy), lab in [((2.6, 0), "x"), ((0, 2.6), "y"), ((-1.6, -1.4), "z")]:
    ax.add_patch(FancyArrowPatch(o, (o[0]+dx, o[1]+dy), arrowstyle="-|>", mutation_scale=14, lw=2, color=INK))
    ax.text(o[0]+dx*1.12, o[1]+dy*1.12, lab, fontsize=11, ha="center", va="center")
ax.text(5.2, 7.0, "a frame's three rulers\n(turned by SO(3))\nruled out", fontsize=9.5, color=BAD, va="top")
pts = [(2.0, 2.6), (5.0, 2.6), (3.5, 5.0)]
for i, (x, y) in enumerate(pts):
    ax.add_patch(Circle((x, y), 0.75, fill=False, lw=2, color=INK))
    import math
    a = math.pi/2 - i*2*math.pi/3
    ax.plot([x, x+0.6*math.cos(a)], [y, y+0.6*math.sin(a)], lw=2, color=INK)
ax.text(0.2, 0.9, "three places, each with its own clock hand,\nthe hands' turns adding to zero: passes", fontsize=9.5, color=GOOD, va="top")
ax.text(0.2, -0.6, "Hands a third of a turn apart: the shared third (ω)\nthat the places have and the rulers don't.", fontsize=8.5, color=MUTED, va="top")

# panel 2: the grid
ax2 = fig.add_axes([0.46, 0.2, 0.52, 0.68])
names = list(R["results"].keys()); combos = R["combos"]
short = {"frame rulers (SO(3))": "frame's three rulers (SO(3))",
         "two slots + a spare (SU(2) on 2, 1 left alone)": "two slots + one left alone",
         "three places, real values (swaps only)": "three places, real values",
         "three places, own phase each (U(1)^3 + swaps)": "three places, own phase each",
         "three places, phases with fixed product (torus of SU(3) + swaps)": "three places, phases sum to zero",
         "smooth turns of three complex slots (SU(3))": "smooth complex turns (SU(3))"}
for i, nm in enumerate(names):
    y = len(names) - 1 - i
    for j, c in enumerate(combos):
        n, m = int(c[0]), int(c[2]); k = R["results"][nm]["counts"][c]
        frac = (n - m) % 3 != 0
        col = NONE if k == 0 else (BAD if frac else GOOD)
        ax2.add_patch(Rectangle((j+0.04, y+0.04), 0.92, 0.92, color=col, lw=0))
        txt = "–" if k == 0 else (f"{k} ✕" if frac else f"{k}")
        ax2.text(j+0.5, y+0.5, txt, ha="center", va="center", fontsize=10,
                 color=INK if k == 0 else "white", fontweight="bold" if k else None)
    v = R["results"][nm]["verdict"]
    ax2.text(len(combos)+0.15, y+0.5, "passes" if v == "passes" else "ruled out", va="center", fontsize=9.5,
             color=GOOD if v == "passes" else BAD)
ax2.set_xlim(0, len(combos)+1.6); ax2.set_ylim(0, len(names))
ax2.set_yticks([len(names)-0.5-i for i in range(len(names))]); ax2.set_yticklabels([short[n] for n in names], fontsize=9.5)
ax2.set_xticks([j+0.5 for j in range(len(combos))])
ax2.set_xticklabels([f"{c[0]}q {c[2]}q̄" for c in combos], fontsize=9.5)
for s in ax2.spines.values(): s.set_visible(False)
ax2.tick_params(length=0)
ax2.set_title("2. Colour-neutral states of n quarks and m antiquarks (counts)", loc="left", fontsize=12, color=INK)
ax2.text(0, -0.9, "green: neutral, whole charge (allowed)    red ✕: neutral with fractional charge (never seen)    "
         "grey –: no neutral state", fontsize=8.8, color=MUTED, transform=ax2.transData)
ax2.text(0, -1.35, "\"own phase each\" fails differently: no neutral three-quark state, so no proton in our particle list.\n"
         "The two survivors part at 2q 2q̄ (3 vs 2).", fontsize=8.8, color=MUTED, transform=ax2.transData)
fig.savefig("figures/cr1_colour_rule_out.png", dpi=130)
