"""Figures for 4.4.29.3. Reads nothing from checks.py; draws the model and the law's picture of it."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrowPatch

INK, MUTED, GRID = "#222222", "#6b6b6b", "#d9d9d9"
POS, NEG, ZERO = "#c2553a", "#2f6db5", "#9a9a9a"      # twisted +, twisted -, untwisted
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "text.color": INK})


def smooth(u):
    return u * u * (3 - 2 * u)


def ribbon_triplet(ax, twists, word, x0, title, w=0.16):
    """Three ribbons from y=1 (top) to y=0, crossing by `word` (+1 over / -1 under), each twisted `twists[j]` full turns."""
    n_seg = max(len(word), 1)
    ys = np.linspace(1, 0, 400)
    pos = np.zeros((3, ys.size)); depth = np.zeros((3, ys.size))
    order = [0, 1, 2]                       # which ribbon sits at place 0,1,2
    place = {r: r for r in range(3)}
    for i, y in enumerate(ys):
        s = min(int((1 - y) * n_seg), n_seg - 1) if word else 0
        u = ((1 - y) * n_seg - s) if word else 0
    # build piecewise
    cur = {r: float(r) for r in range(3)}
    for seg in range(n_seg):
        sel = (ys <= 1 - seg / n_seg) & (ys >= 1 - (seg + 1) / n_seg)
        u = ((1 - ys[sel]) * n_seg - seg).clip(0, 1)
        if word:
            g = word[seg]; i = abs(g) - 1
            a = [r for r in range(3) if place[r] == i][0]; b = [r for r in range(3) if place[r] == i + 1][0]
            for r in range(3):
                pos[r, sel] = place[r]
            pos[a, sel] = i + smooth(u); pos[b, sel] = i + 1 - smooth(u)
            bump = np.sin(np.pi * u)
            over, under = (a, b) if g > 0 else (b, a)
            depth[over, sel] = bump; depth[under, sel] = -bump
            place[a], place[b] = i + 1, i
        else:
            for r in range(3):
                pos[r, sel] = r
    for r in range(3):
        th = 2 * np.pi * twists[r] * (1 - ys)
        col = POS if twists[r] > 0 else NEG if twists[r] < 0 else ZERO
        for j in range(ys.size - 1):
            hw = w * abs(np.cos(th[j])) + 0.012
            face = np.cos(th[j]) >= 0
            xc, xn = x0 + 0.55 * pos[r, j], x0 + 0.55 * pos[r, j + 1]
            hwn = w * abs(np.cos(th[j + 1])) + 0.012
            poly = Polygon([[xc - hw, ys[j]], [xc + hw, ys[j]], [xn + hwn, ys[j + 1]], [xn - hwn, ys[j + 1]]],
                           closed=True, fc=col, ec=col, lw=0.4, zorder=3 + depth[r, j])
            ax.add_patch(poly)
    for y in (1.0, 0.0):
        ax.plot([x0 - 0.25, x0 + 1.35], [y, y], color=INK, lw=3, solid_capstyle="round", zorder=6)
    ax.text(x0 + 0.55, 1.12, title, ha="center", va="bottom", fontsize=9.5)


# bt1: the model's objects
fig, ax = plt.subplots(figsize=(11, 4.4))
cases = [((-1, -1, -1), [1, -2], "electron\n3 × (−2π) = −e"),
         ((0, 0, 0), [1, -2], "neutrino\nno twist = 0"),
         ((1, 1, 0), [1, -2], "up quark, colour 1\n+2/3 e"),
         ((1, 0, 1), [1, -2], "up quark, colour 2\nodd strand moved"),
         ((0, 1, 1), [1, -2], "up quark, colour 3"),
         ((1, 1, 1), [], "W⁺ (no crossing)\n+e, a boson")]
for c, (tw, wd, ttl) in enumerate(cases):
    ribbon_triplet(ax, tw, wd, 2.0 * c, ttl)
ax.set_xlim(-0.6, 11.6); ax.set_ylim(-0.25, 1.45); ax.axis("off")
ax.set_title("Bilson-Thompson's ribbons: each full twist is a third of the electron's charge; crossings make fermions, "
             "no crossings make bosons", fontsize=10.5, loc="left")
ax.text(-0.5, -0.2, "red = twisted +2π, blue = −2π, grey = untwisted; a ribbon narrows each time it turns edge-on. "
        "Bars: the ends joined top and bottom.", fontsize=8.5, color=MUTED)
fig.savefig("figures/bt1_the_ribbons.png", dpi=150, bbox_inches="tight"); plt.close(fig)

# bt2: the lift forgets charge; the helix keeps it
fig = plt.figure(figsize=(10.5, 4.2))
ax1 = fig.add_subplot(1, 2, 1)
tt = np.linspace(0, 2 * np.pi, 200)
ax1.plot(np.cos(tt), np.sin(tt), color=GRID, lw=2)
for th, lab, col in [(0, "no twist, UE, UU, EE\nall lift to 1", INK), (np.pi, "one tweedle (half twist)\nlifts to −1", NEG)]:
    ax1.plot(np.cos(th), np.sin(th), "o", color=col, ms=9)
    ax1.annotate(lab, (np.cos(th), np.sin(th)), xytext=(0.15 if th == 0 else -1.0, 0.2 if th == 0 else -0.55),
                 textcoords="data", fontsize=9, color=col)
ax1.set_aspect("equal"); ax1.axis("off"); ax1.set_xlim(-1.4, 2.1); ax1.set_ylim(-1.3, 1.3)
ax1.set_title("(a) The coil read mod one turn (the law's lift at k = i):\na full 2π twist lands back on 1, so charge is invisible",
              fontsize=9.5, loc="left")
ax2 = fig.add_subplot(1, 2, 2, projection="3d")
z = np.linspace(0, 3, 600)
ax2.plot(np.cos(2 * np.pi * z), np.sin(2 * np.pi * z), z, color=POS, lw=1.6)
for n in range(4):
    ax2.scatter([1], [0], [n], color=INK, s=18)
    ax2.text(1.15, 0, n, {0: "0", 1: "1 turn = e/3", 2: "2 turns = 2e/3", 3: "3 turns = e"}[n], fontsize=8.5)
ax2.set_axis_off(); ax2.view_init(18, -60)
ax2.set_title("(b) The coil unrolled (the helix's height): the turns are\ncounted, so the charge is kept and adds as steps compose",
              fontsize=9.5, loc="left")
fig.savefig("figures/bt2_lift_vs_helix.png", dpi=150, bbox_inches="tight"); plt.close(fig)

# bt3: the law's braid picture
w6 = np.exp(1j * np.pi / 3)
fig, axs = plt.subplots(1, 2, figsize=(11, 4.6), gridspec_kw={"width_ratios": [1.15, 1]})
ax = axs[0]
lat = [a + b * w6 for a in range(-4, 5) for b in range(-4, 5)]
ax.scatter([z.real for z in lat], [z.imag for z in lat], s=10, color=GRID, zorder=1)
fam = {"fermion braid B": (w6, POS), "its antiparticle C": (-w6, NEG), "its mirror P": (w6 ** 2, "#7a5bb5"), "CP": (-w6 ** 2, "#3d8a6b")}
for lab, (zv, col) in fam.items():
    ax.add_patch(FancyArrowPatch((0, 0), (zv.real, zv.imag), arrowstyle="-|>", mutation_scale=12, color=col, lw=2, zorder=3))
    ax.text(zv.real * 1.18, zv.imag * 1.18 + (0.08 if zv.imag > 0 else -0.18), lab, color=col, fontsize=9, ha="center")
for n in (2, 3):
    zz = n * w6
    ax.plot(zz.real, zz.imag, "o", ms=7, mfc="white", mec=POS, zorder=3)
    ax.text(zz.real + 0.15, zz.imag, f"plait ×{n}", fontsize=8.5, color=POS, va="center")
ax.plot(0, 0, "o", ms=8, color=INK, zorder=4)
ax.text(0.12, -0.3, "bosons (no crossing),\nthe full twist, and\nany commutator", fontsize=8.5, color=INK)
ax.set_aspect("equal"); ax.set_xlim(-2.2, 2.6); ax.set_ylim(-1.6, 2.9); ax.axis("off")
ax.set_title(r"(a) One dial (slope $e^{i\pi/3}$, the only one that braids)"
             ":\neach braid becomes a turn plus a step on a triangular lattice",
             fontsize=9.5, loc="left")
ax = axs[1]
rows = [("full twist (s₁s₂)³", "1", "−1"), ("commutator [B, P]", "identity (lost)", "seen"),
        ("slopes that braid", r"only $e^{\pm i\pi/3}$", "every slope"), ("each crossing", "a fixed law step",
        "a law step on the dial\nk = −1/x set by the\nstrand it passes")]
ax.axis("off")
ax.text(0.0, 0.95, "", transform=ax.transAxes)
ax.text(0.47, 0.93, "one dial\n(C67)", transform=ax.transAxes, ha="center", fontsize=9.5, weight="bold")
ax.text(0.85, 0.93, "strands read\neach other (Burau)", transform=ax.transAxes, ha="center", fontsize=9.5, weight="bold")
for i, (a, b, c) in enumerate(rows):
    y = 0.72 - 0.2 * i
    ax.text(-0.05, y, a, transform=ax.transAxes, fontsize=9, va="center")
    ax.text(0.47, y, b, transform=ax.transAxes, fontsize=9, va="center", ha="center", color=MUTED)
    ax.text(0.85, y, c, transform=ax.transAxes, fontsize=9, va="center", ha="center", color=POS)
    ax.plot([-0.05, 1.05], [y - 0.1, y - 0.1], transform=ax.transAxes, color=GRID, lw=0.8)
ax.set_title("(b) What changes when each crossing reads the other strand", fontsize=9.5, loc="left")
fig.savefig("figures/bt3_the_law_and_the_braid.png", dpi=150, bbox_inches="tight"); plt.close(fig)
print("figures written")
