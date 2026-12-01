"""Static picture of the hunt map for the README (the live page is visual-map/index.html). Run from this folder."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

INK, MUTED, GREEN, AMBER, GREY = "#16181c", "#5d6470", "#2e8b62", "#b9770e", "#8a919b"
fig = plt.figure(figsize=(14, 7.6)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 14); ax.set_ylim(0, 7.6); ax.axis("off")
chain = ["The law", "Coils (k = i)", "The woven rope", "Tangles", "Particles"]
for i, t in enumerate(chain):
    x = 0.5 + i * 2.7
    ax.add_patch(FancyBboxPatch((x, 6.4), 2.1, 0.75, boxstyle="round,pad=0.02,rounding_size=0.15", fc=INK, ec=INK))
    ax.text(x + 1.05, 6.775, t, color="white", ha="center", va="center", fontsize=13, weight="bold")
    if i: ax.annotate("", (x, 6.775), (x - 0.6, 6.775), arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1.5))
for i, t in enumerate(["Gravity: heavy knots", "Colour: quark in 3D", "Spin one half", "Reading and writing"]):
    x = 0.5 + i * 3.4
    ax.add_patch(FancyBboxPatch((x, 5.3), 3.0, 0.6, boxstyle="round,pad=0.02,rounding_size=0.12", fc="white", ec=GREY, ls="--"))
    ax.text(x + 1.5, 5.6, t, ha="center", va="center", fontsize=11.5, color=INK)
ax.text(0.5, 6.05, "open branches:", fontsize=10, color=MUTED)
cols = [("Found", GREEN, ["Charge = whole turns, kept", "A qubit from two dials", "Mass = tangle energy, sized", "Exactly 15 ribbon particles", "Held electron, three strands", "Quark told from electron", "A happy valley with an edge"]),
        ("Missed, kept", AMBER, ["Gravity fades fast, cancels", "No three colours (2D)", "Charge 5/6, not 2/3", "Figure-eight dies", "No knot locks the electron", "Two coils, turns, stiffness by hand"]),
        ("Open tests", GREY, ["Electron stable by kept turns?", "Radioactivity: half-lives?", "Heavy knots: 1/r² pull?", "Quark in 3D: three colours?", "Who may read or write?", "Spin ½, generations, confinement"])]
for k, (h, col, items) in enumerate(cols):
    x = 0.5 + k * 4.55
    ax.plot([x, x + 4.2], [4.75, 4.75], color=col, lw=6, solid_capstyle="butt")
    ax.text(x, 4.4, h, fontsize=14, weight="bold", color=INK, va="center")
    for j, it in enumerate(items):
        ax.text(x + 0.1, 3.95 - j * 0.5, "• " + it, fontsize=11.5, color=INK, va="center")
fig.savefig("../figures/ob2_hunt_map.png", dpi=130, bbox_inches="tight"); print("figure written")
