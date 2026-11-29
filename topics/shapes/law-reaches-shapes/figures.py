"""DRAFT pictures: f8_degree_knob.png (the law's k as a degree), f9_grids_and_knobs.png. Reads results.json, forms_d1_to_d4.npy."""
import os, json, math
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
HERE = os.path.dirname(os.path.abspath(__file__)); FIG = os.path.join(HERE, "figures"); os.makedirs(FIG, exist_ok=True)
R = json.load(open(os.path.join(HERE, "results.json")))
FORMS = np.load(os.path.join(HERE, "forms_d1_to_d4.npy"), allow_pickle=True)
GREY, BLUE, ORANGE, RED, PURPLE, GREEN = "#777777", "#1f6fc5", "#e08a1e", "#c8372d", "#7b4fa8", "#2e9e4f"
def law(a, b, k): return a + b + k * a * b

# ---------- f8 ----------
fig = plt.figure(figsize=(22, 7.4))
fig.suptitle("f8 (DRAFT). The law's k as a degree.  A: K3's Euler number from the law alone.  B: one equation of degree d, in n dimensions.  C: Q⁵'s twist list from d = 2.",
             fontsize=14.5)
gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.25, 0.9], left=0.04, right=0.985, top=0.83, bottom=0.11, wspace=0.22)
a = fig.add_subplot(gs[0])
xk, x0, vk, v0 = 0, 0, [], []
for m in range(1, 5): xk = law(xk, -1, 4); x0 = law(x0, -1, 0); vk.append(xk); v0.append(x0)
ms = np.arange(1, 5)
a.bar(ms - 0.18, vk, 0.34, color=RED, label="compose −1 with itself at k = 4")
a.bar(ms + 0.18, v0, 0.34, color=GREY, label="the same at k = 0 (plain adding)")
for m, y in zip(ms, vk): a.text(m - 0.18, y + (0.8 if y >= 0 else -2.2), f"{y}", ha="center", fontsize=12, color=RED)
for m, y in zip(ms, v0): a.text(m + 0.18, y - 2.2, f"{y}", ha="center", fontsize=12, color=GREY)
a.annotate("", xy=(4.55, 20), xytext=(4.55, -4), arrowprops=dict(arrowstyle="<->", color=GREEN, lw=2.5))
a.text(4.62, 8, "gap 24\n= K3's\nEuler\nnumber", color=GREEN, fontsize=12.5, va="center")
a.axhline(0, color="k", lw=0.6); a.set_xticks(ms); a.set_xlim(0.5, 5.4); a.set_ylim(-10, 24)
a.set_xlabel("how many times −1 is composed (n + 2 = 4 for a surface)", fontsize=11.5); a.legend(fontsize=10.5, loc="upper left")
a.set_title("A. K3 = one equation of degree 4: k = 4", fontsize=13)

b = fig.add_subplot(gs[1])
names = {(1, 1): "line\n(sphere)", (1, 2): "conic\n(sphere)", (1, 3): "doughnut", (1, 4): "3-hole", (1, 5): "6-hole",
         (2, 1): "CP²", (2, 2): "S²×S²", (2, 3): "cubic\nsurface", (2, 4): "K3", (2, 5): "quintic\nsurface",
         (3, 1): "CP³", (3, 2): "Q³", (3, 3): "cubic\n3-fold", (3, 4): "quartic\n3-fold", (3, 5): "quintic\n3-fold",
         (5, 1): "CP⁵", (5, 2): "Q⁵", (5, 3): "", (5, 4): "", (5, 5): ""}
ns, ds = [1, 2, 3, 5], [1, 2, 3, 4, 5]
for i, n in enumerate(ns):
    for j, d in enumerate(ds):
        chi = R["chi_grid"][f"{n},{d}"]
        hot = (n, d) in [(2, 4), (5, 2), (1, 2), (1, 3)]
        col = GREEN if hot else ("#eef3fb" if d == 1 else "#f4f4f4")
        b.add_patch(FancyBboxPatch((j + 0.06, i + 0.06), 0.88, 0.88, boxstyle="round,pad=0.01", fc=col, ec=GREY, lw=0.8))
        b.text(j + 0.5, i + 0.36, names[(n, d)], ha="center", va="center", fontsize=11, color="white" if hot else "k")
        b.text(j + 0.5, i + 0.78, f"χ {chi}", ha="center", va="center", fontsize=11, color="white" if hot else RED, fontweight="bold")
b.set_xlim(0, 5); b.set_ylim(4, 0); b.set_xticks(np.arange(5) + 0.5); b.set_xticklabels([f"d = {d}" for d in ds], fontsize=12)
b.set_yticks(np.arange(4) + 0.5); b.set_yticklabels([f"n = {n}" for n in ns], fontsize=12)
for sp in b.spines.values(): sp.set_visible(False)
b.tick_params(length=0)
b.set_title("B. dimension n, degree d = the law's k.  Green: the conics, the doughnut, Q⁵ and K3", fontsize=13)

c = fig.add_subplot(gs[2]); c.set_axis_off(); c.set_xlim(0, 10); c.set_ylim(-0.8, 11.5)
c.set_title("C. how each cell sits on the one below", fontsize=13)
for x0, lab, lst, col in [(1.6, "CP⁵ (d = 1)", [1, 1, 1, 1, 1], BLUE), (6.4, "Q⁵ (d = 2)", R["twist_lists"]["5,2"], GREEN)]:
    c.text(x0, 11.1, lab, ha="center", fontsize=13, color=col, fontweight="bold")
    for j in range(6):
        c.add_patch(FancyBboxPatch((x0 - 0.9, 2 * j - 0.35), 1.8, 0.7, boxstyle="round,pad=0.02", fc=col, alpha=0.8, ec="none"))
        c.text(x0, 2 * j, f"dim {2 * j}", ha="center", va="center", color="white", fontsize=11)
        if j < 5:
            m = lst[j]
            c.annotate("", xy=(x0, 2 * j + 1.6), xytext=(x0, 2 * j + 0.4), arrowprops=dict(arrowstyle="-|>", color=RED if m > 1 else GREY, lw=2))
            c.text(x0 + 0.35, 2 * j + 1.0, f"× {m}", fontsize=12, color=RED if m > 1 else GREY, va="center", fontweight="bold" if m > 1 else None)
c.text(5, -0.75, "the one 2 sits where the middle is crossed, and it is d", ha="center", fontsize=11.5, color=RED)
fig.savefig(os.path.join(FIG, "f8_degree_knob.png"), dpi=110); plt.close(fig)

# ---------- f9 ----------
fig = plt.figure(figsize=(22, 8.2))
fig.suptitle("f9 (DRAFT). A: each degree d builds its own gluing grid, K3's included.  B: what the knobs fold into.  C: the 28 smooth 7-spheres from one more degree.",
             fontsize=14.5)
gs = fig.add_gridspec(1, 3, width_ratios=[1.1, 1.35, 0.85], left=0.03, right=0.985, top=0.84, bottom=0.05, wspace=0.12)
sub = gs[0].subgridspec(2, 2, hspace=0.35, wspace=0.25)
labs = ["d = 1: CP², [1]", "d = 2: S²×S², 2 × 2", "d = 3: cubic surface, 7 × 7", "d = 4: K3, 22 × 22\nsignature −16"]
for i in range(4):
    ax = fig.add_subplot(sub[i // 2, i % 2]); M = np.array(FORMS[i], dtype=float)
    ax.imshow(M, cmap="RdBu_r", vmin=-2, vmax=2); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_color(RED if i == 3 else GREY); sp.set_linewidth(2.5 if i == 3 else 1)
    ax.set_title(labs[i], fontsize=11.5, color=RED if i == 3 else "k")
fig.text(0.18, 0.885, "A. rank = χ − 2,  signature = (4 − d²)d/3,  even when d is even", ha="center", fontsize=12.5)

b = fig.add_subplot(gs[1]); b.set_axis_off(); b.set_xlim(0, 10); b.set_ylim(0, 10)
b.set_title("B. five knobs fold into four; three of them are the law", fontsize=13)
old = [("rungs", BLUE), ("holes / pinch", GREEN), ("twists (one-sided)", ORANGE), ("gluing twist", RED), ("cone angles", PURPLE)]
new = [("product = the law", BLUE, 8.3), ("degree d = the law's k", GREEN, 6.2), ("quotient = the law with a\nfractional point 1/|G|", PURPLE, 4.1),
       ("number system: real, complex,\nquaternion, octonion (not the law)", GREY, 1.7)]
ys = [8.6, 6.9, 5.2, 3.5, 1.8]
for (lab, col), y in zip(old, ys):
    b.add_patch(FancyBboxPatch((0.2, y - 0.45), 3.0, 0.9, boxstyle="round,pad=0.05", fc=col, alpha=0.85, ec="none"))
    b.text(1.7, y, lab, ha="center", va="center", color="white", fontsize=12)
for lab, col, y in new:
    b.add_patch(FancyBboxPatch((5.8, y - 0.7), 4.0, 1.4, boxstyle="round,pad=0.05", fc=col, alpha=0.85, ec="none"))
    b.text(7.8, y, lab, ha="center", va="center", color="white", fontsize=12)
links = [(8.6, 8.3, "products", 4.5, 8.75), (6.9, 4.1, "branched covers", 3.75, 6.15), (5.2, 4.1, "free folds", 3.75, 4.95),
         (3.5, 4.1, "3D: lens, Poincaré", 4.05, 3.95), (3.5, 1.7, "CP², CP⁵, HP²", 3.6, 2.45), (1.8, 4.1, "fixed points", 4.45, 2.75)]
for y0, y1, lab, tx, ty in links:
    b.add_patch(FancyArrowPatch((3.25, y0), (5.75, y1), arrowstyle="-|>", mutation_scale=14, color=GREY, lw=1.3))
    b.text(tx, ty, lab, ha="left", fontsize=10, color="k", bbox=dict(fc="white", ec="none", pad=0.5))
b.text(5.3, 9.75, "new: Q⁵, K3, conics, CP^n", ha="center", fontsize=11, color=GREEN)
b.add_patch(FancyArrowPatch((5.45, 9.5), (5.85, 6.6), arrowstyle="-|>", mutation_scale=14, color=GREEN, lw=1.6))

c = fig.add_subplot(gs[2]); c.set_aspect("equal"); c.set_axis_off()
cls = R["brieskorn_classes"]
for k, cl in enumerate(cls, start=1):
    th = math.pi / 2 - 2 * math.pi * cl / 28
    c.plot(math.cos(th), math.sin(th), "o", ms=16, color=BLUE if cl == 0 else PURPLE)
    c.text(1.2 * math.cos(th), 1.2 * math.sin(th), f"{k}", ha="center", va="center", fontsize=9.5)
c.text(0, 0.12, "z₁^(6k−1) + z₂³ + z₃² + z₄² + z₅²", ha="center", fontsize=11)
c.text(0, -0.15, "k = 1 … 28 hits all 28\nsmooth classes once", ha="center", fontsize=11, color=PURPLE)
c.text(0, -0.55, "blue: k = 28, the ordinary\n7-sphere", ha="center", fontsize=10, color=BLUE)
c.set_xlim(-1.4, 1.4); c.set_ylim(-1.4, 1.4)
c.set_title("C. the exotic 7-spheres (Brieskorn)", fontsize=13)
fig.savefig(os.path.join(FIG, "f9_grids_and_knobs.png"), dpi=110); plt.close(fig)
print("wrote f8, f9")
