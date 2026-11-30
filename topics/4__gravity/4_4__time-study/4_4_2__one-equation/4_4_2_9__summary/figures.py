"""DRAFT summary picture for one-equation/ (Nov 28, 2026): the one equation, the five jobs of -1/k, what the law gives for
quantum mechanics, and what still comes from outside. Built from the seven rounds' results.json files."""
import json, os, matplotlib
matplotlib.use("Agg"); matplotlib.rcParams["mathtext.fontset"] = "cm"; import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

base = ".."
rounds = [(".", "One equation"), ("sign", "Sign of k and E"), ("quantum", "More quantum"), ("adding", "Law adds"),
          ("born", "Born square"), ("decohere", "Decoherence"), ("record-arrow", "Record arrow")]
counts = []
for d, name in rounds:
    last = open(os.path.join(base, d, "checks_output.txt")).read().strip().splitlines()[-1]
    p, _, n, _ = last.split()[:4]; counts.append((name, int(p), int(n)))

fig = plt.figure(figsize=(16, 10))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 16); ax.set_ylim(0, 10); ax.axis("off")
def box(x, y, w, h, text, fc, ec, fs=10, bold=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.08", fc=fc, ec=ec, lw=1.8))
    ax.text(x + w/2, y + h/2, text, ha="center", va="center", fontsize=fs, weight="bold" if bold else "normal", wrap=True)
def arrow(x1, y1, x2, y2, c="grey"):
    ax.annotate("", (x2, y2), (x1, y1), arrowprops=dict(arrowstyle="->", color=c, lw=1.5))

ax.text(8, 9.6, "DRAFT · The one equation: what it ties, what it gives, what it still needs", ha="center", fontsize=15, weight="bold")
# centre
box(5.3, 4.6, 5.4, 1.5, "", "#fce4ec", "#c2185b")
ax.text(8, 5.62, r"$1 + k\,A = \exp\!\left(-\frac{k\,E\,t}{\hbar}\right),\quad k = e^{i\theta}$", ha="center", va="center", fontsize=17)
ax.text(8, 4.92, r"$-1/k$: where the lift is 0, the one value exp never takes", ha="center", va="center", fontsize=11, weight="bold")
# five jobs (top row), known physics in green boxes, the tie in magenta arrows
jobs = [("Arrow of time\none step onto −1/k\nerases for good", 0.4),
        ("Speed of light\nDoppler lift is 0\nonly at v = c", 3.5),
        ("Wick switch\nθ = 90°: circles −1/k\nθ = 0°: falls in", 6.6),
        ("Hawking temperature\nsmooth loop round the\nhorizon: ħc³/(8πGMk_B)", 9.7),
        ("Decoherence\nrecords compose at k = −1;\noverlap 0 is −1/k", 12.8)]
for t, x in jobs:
    box(x, 7.3, 2.8, 1.5, t, "#e8f5e9", "#2e7d32", fs=9.5)
    arrow(8, 6.15, x + 1.4, 7.25, "#c2185b")
ax.text(8, 9.0, "Five jobs of the one point −1/k (each job is known physics; seeing them as one point is his)", ha="center",
        fontsize=10, color="#2e7d32")
# quantum from the law (bottom left), blue
q = ["Helix: i at θ = 90°; axis is −1/k; one turn h/(mc²)",
     "Levels: the helix must close (ring, oscillator, horizon)",
     "Superposition: lift 1 + k·a = 'nothing' + 'step', a sum over histories",
     "Born square: only q = 2 keeps odds on the two-axis helix",
     "Entanglement: half a turn round the horizon; heat = hidden half",
     "Signs of k and E are one fact (only k·E counts)"]
box(0.3, 0.5, 7.4, 3.5, "", "#e3f2fd", "#1565c0")
ax.text(4.0, 3.7, "What the law gives for quantum mechanics (checked)", ha="center", fontsize=11, weight="bold", color="#1565c0")
for i, line in enumerate(q):
    ax.text(0.6, 3.2 - 0.47*i, "• " + line, fontsize=9.5, va="center")
arrow(6.5, 4.6, 5.0, 4.05, "#1565c0")
# outside (bottom right), orange
o = ["G (inside the horizon's κ)", "Sizes of ħ, c and m (the equation fixes shapes)",
     "Stable matter: energy stops on one side", "How strongly the world writes records",
     "A blank past (sets which way the arrow points)"]
box(8.3, 0.5, 4.6, 3.5, "", "#fff3e0", "#ef6c00")
ax.text(10.6, 3.7, "Still from outside", ha="center", fontsize=11, weight="bold", color="#ef6c00")
for i, line in enumerate(o):
    ax.text(8.55, 3.2 - 0.55*i, "• " + line, fontsize=9.5, va="center")
arrow(9.5, 4.6, 10.6, 4.05, "#ef6c00")
# scoreboard
box(13.3, 0.5, 2.4, 3.5, "", "#f5f5f5", "#616161")
ax.text(14.5, 3.7, "Checks by round", ha="center", fontsize=11, weight="bold")
tot_p = tot_n = 0
for i, (name, p, n) in enumerate(counts):
    ax.text(13.45, 3.25 - 0.36*i, f"{name}", fontsize=8.8, va="center")
    ax.text(15.6, 3.25 - 0.36*i, f"{p}/{n}", fontsize=8.8, va="center", ha="right")
    tot_p += p; tot_n += n
ax.text(14.5, 0.7, f"all pass: {tot_p}/{tot_n}", ha="center", fontsize=9.5, weight="bold")
ax.text(8, 0.12, "Not unification of quantum mechanics and gravity: G and the scales enter from outside. Green = known physics, "
        "magenta = his tie, blue = checked here, orange = outside.", ha="center", fontsize=9, color="#555")
fig.savefig("figures/sm1_one_equation_summary.png", dpi=120)
json.dump({"rounds": counts, "total": [tot_p, tot_n]}, open("summary.json", "w"), indent=1)
print(counts, tot_p, tot_n)
