"""DRAFT pictures: f10_leftovers.png (several k's, holes knob, K3 along the chi_y dial), f11_number_systems_and_plane.png."""
import os, json, math, itertools
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
HERE = os.path.dirname(os.path.abspath(__file__)); FIG = os.path.join(HERE, "figures"); os.makedirs(FIG, exist_ok=True)
GREY, BLUE, ORANGE, RED, PURPLE, GREEN = "#777777", "#1f6fc5", "#e08a1e", "#c8372d", "#7b4fa8", "#2e9e4f"
ns = {"__file__": os.path.join(HERE, "checks.py")}
exec(open(os.path.join(HERE, "checks.py")).read().split("# L11")[0], ns)
chi_ci = ns["chi_ci"]

# ---------- f10 ----------
fig = plt.figure(figsize=(22, 7.2))
fig.suptitle("f10 (DRAFT). A: two equations at once (two k's).  B: the holes knob, now built between whole counts.  C: K3 along one count that slides from Euler number to signature.",
             fontsize=14.5)
gs = fig.add_gridspec(1, 3, width_ratios=[1.1, 1.0, 1.05], left=0.04, right=0.985, top=0.82, bottom=0.12, wspace=0.25)
a = fig.add_subplot(gs[0])
names = {(1, 1): "CP²", (1, 2): "S²×S²", (1, 3): "cubic\nsurface", (1, 4): "K3", (2, 2): "two\nquadrics", (2, 3): "K3", (2, 4): "", (3, 3): "", (3, 4): "", (4, 4): ""}
for i in range(1, 5):
    for j in range(1, 5):
        if j < i: continue
        chi = chi_ci(2, [i, j]); hot = names.get((i, j)) == "K3"
        a.add_patch(FancyBboxPatch((j - 1 + 0.06, i - 1 + 0.06), 0.88, 0.88, boxstyle="round,pad=0.01", fc=GREEN if hot else "#f4f4f4", ec=GREY, lw=0.8))
        a.text(j - 0.5, i - 0.62, names.get((i, j), ""), ha="center", va="center", fontsize=11, color="white" if hot else "k")
        a.text(j - 0.5, i - 0.2, f"χ {chi}", ha="center", va="center", fontsize=11.5, fontweight="bold", color="white" if hot else RED)
a.set_xlim(0, 4); a.set_ylim(4, 0); a.set_xticks(np.arange(4) + 0.5); a.set_xticklabels([f"k₂ = {j}" for j in range(1, 5)], fontsize=12)
a.set_yticks(np.arange(4) + 0.5); a.set_yticklabels([f"k₁ = {i}" for i in range(1, 5)], fontsize=12)
for sp in a.spines.values(): sp.set_visible(False)
a.tick_params(length=0)
a.text(2.0, 3.55, "K3 three ways: one k (4), two k's (2, 3),\nthree k's (2, 2, 2): χ = 24 each time", ha="center", fontsize=11.5, color=GREEN)
a.set_title("A. surfaces cut out by two equations (degrees k₁, k₂)", fontsize=13)

b = fig.add_subplot(gs[1])
w = np.linspace(0, 3, 301); b.plot(w, 2 - 2 * w, color=PURPLE, lw=3.5)
for g, lab in [(0, "sphere"), (1, "doughnut"), (2, "2-hole"), (3, "3-hole")]:
    b.plot(g, 2 - 2 * g, "o", color=BLUE if g == 0 else GREEN, ms=11, zorder=5)
    b.annotate(f"{lab}\nχ {2 - 2 * g}", (g, 2 - 2 * g), xytext=(10, 6), textcoords="offset points", fontsize=11)
for g in range(3):
    b.annotate("two cone points close\ninto a new handle", (g + 0.5, 1 - 2 * g), xytext=(-150, -38), textcoords="offset points", fontsize=10, color=PURPLE,
               arrowprops=dict(arrowstyle="->", color=PURPLE)) if g == 1 else None
b.axhline(0, color=GREY, lw=0.6); b.set_xlim(-0.2, 3.7); b.set_ylim(-5, 3)
b.set_xlabel("holes knob w = g + (1 − cone angle)", fontsize=12); b.set_ylabel("Euler number", fontsize=12)
b.set_title("B. χ = 2 − 2w, solid all the way (was dashed past 1)", fontsize=13)

c = fig.add_subplot(gs[2])
y = np.linspace(-1.4, 1.4, 200); c.plot(y, 2 - 20 * y + 2 * y * y, color=GREY, lw=2.5)
for yy, lab, col in [(-1, "y = −1: Euler number 24\n→ grid size 22", BLUE), (0, "y = 0: Todd 2", PURPLE), (1, "y = 1: signature −16", RED)]:
    v = 2 - 20 * yy + 2 * yy * yy; c.plot(yy, v, "o", color=col, ms=13, zorder=5)
    c.annotate(lab, (yy, v), xytext=((14, 4) if yy < 1 else (-190, -6)), textcoords="offset points", fontsize=11.5, color=col)
c.axhline(0, color=GREY, lw=0.6); c.set_xlabel("count dial y", fontsize=12); c.set_ylabel("K3's count", fontsize=12)
c.set_title("C. K3: 2 − 20y + 2y²", fontsize=13)
fig.savefig(os.path.join(FIG, "f10_leftovers.png"), dpi=110); plt.close(fig)

# ---------- f11 ----------
fig = plt.figure(figsize=(22, 7.2))
fig.suptitle("f11 (DRAFT). A: why only four number systems exist, from the law's own powers.  B: the count dial is a line in the repo's (k, d) plane.  C: the knobs now.",
             fontsize=14.5)
gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 0.95, 1.15], left=0.05, right=0.985, top=0.82, bottom=0.12, wspace=0.25)
a = fig.add_subplot(gs[0])
def v2(m):
    c = 0
    while m % 2 == 0: m //= 2; c += 1
    return c
nn = np.arange(1, 17); vv = [v2(3 ** int(n) - 1) for n in nn]
cols = [GREEN if v >= n else GREY for n, v in zip(nn, vv)]
a.bar(nn, vv, color=cols, width=0.6, label="how many 2's divide 3ⁿ − 1")
a.plot(nn, nn, color=RED, lw=2, label="needed: n of them")
for n, lab, dx in [(1, "complex", -6), (2, "quaternion", 0), (4, "octonion", 0)]:
    a.annotate(lab, (n, v2(3 ** n - 1)), xytext=(dx, 8), textcoords="offset points", ha="center", fontsize=11, color=GREEN)
a.set_xlim(-0.6, 16.7); a.set_ylim(0, 12); a.set_xlabel("n (the sphere S²ⁿ the twist glues onto)", fontsize=12); a.legend(fontsize=11, loc="upper left")
a.set_title("A. ψ² ψ³ = ψ³ ψ² (law powers) needs 2ⁿ | 3ⁿ − 1", fontsize=13)

b = fig.add_subplot(gs[1])
t = np.linspace(-3, 1.5, 10); b.plot(t, -1 - t, color=GREY, lw=2, ls="--", label="count dial: k = y − 1, d = −y")
for (k, d, lab, col) in [(-2, 1, "y = −1: Euler number", BLUE), (-1, 0, "y = 0: Todd\n(the law at k = −1)", PURPLE), (0, -1, "y = 1: signature\n(velocity adding)", RED)]:
    b.plot(k, d, "o", color=col, ms=13, zorder=5); b.annotate(lab, (k, d), xytext=(12, 6), textcoords="offset points", fontsize=11.5, color=col)
b.axhline(0, color="k", lw=0.5); b.axvline(0, color="k", lw=0.5)
b.set_xlabel("k", fontsize=13); b.set_ylabel("d (plane dial)", fontsize=13); b.set_xlim(-3, 1.6); b.set_ylim(-1.8, 2); b.legend(fontsize=10.5, loc="upper right")
b.set_title("B. (a + b + k ab) / (1 − d ab)", fontsize=13)

c = fig.add_subplot(gs[2]); c.set_axis_off(); c.set_xlim(0, 10); c.set_ylim(0, 10)
rows = [("product = the law", "spheres, doughnut, cubes, products", BLUE),
        ("degree = the law's k, several at once", "conics, CP^n, Q⁵, K3 three ways, Brieskorn", GREEN),
        ("quotient = the law with a fractional point", "holes (now between counts too), one-sided, lens, orbifolds", PURPLE),
        ("number system: only 4, forced by law powers", "CP², CP⁵, HP², octonion plane", ORANGE)]
for i, (k, v, col) in enumerate(rows):
    yy = 8.6 - 2.05 * i
    c.add_patch(FancyBboxPatch((0.1, yy - 0.75), 9.8, 1.5, boxstyle="round,pad=0.05", fc=col, alpha=0.85, ec="none"))
    c.text(0.4, yy + 0.25, k, fontsize=12.5, color="white", fontweight="bold", va="center")
    c.text(0.4, yy - 0.35, v, fontsize=11, color="white", va="center")
c.text(5, 0.35, "still out: every 4D shape at once (no finite system can; Markov 1958)", ha="center", fontsize=11.5, color=RED)
c.set_title("C. four knobs, all the law", fontsize=13)
fig.savefig(os.path.join(FIG, "f11_number_systems_and_plane.png"), dpi=110); plt.close(fig)
print("wrote f10, f11")
