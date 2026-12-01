"""Figures for 4.5.5.1, why only one complex dial? Writes figures/1..5 as PNG."""
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import onedial as od

plt.rcParams.update({"font.size": 10, "figure.dpi": 130})
BLUE, ORANGE, GREEN, GREY, RED, PURPLE = "#2b6cb0", "#dd6b20", "#2f855a", "#718096", "#c53030", "#6b46c1"


def box(ax, x, y, w, h, text, col, fs=9, alpha=0.18):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02", fc=col, ec="none", alpha=alpha))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs)


# ---------------------------------------------------------------- 1. the motions that keep one axis
fig, axs = plt.subplots(1, 5, figsize=(17, 3.9))
t = np.linspace(-3, 3, 400)
# R: boosts only, points slide along the line away from 0 toward ∞
ax = axs[0]; ax.set_title("Real: one real dial\n(2 + 1: boosts only)", fontsize=10)
for x0 in (-1.5, -0.6, 0.4, 1.2):
    ax.annotate("", (x0 * 1.6, 0), (x0, 0), arrowprops=dict(arrowstyle="->", color=ORANGE, lw=2))
ax.plot([-3, 3], [0, 0], color=GREY, lw=1); ax.plot(0, 0, "ko"); ax.text(0, 0.15, "0", ha="center")
ax.set_xlim(-3, 3); ax.set_ylim(-1, 1); ax.axis("off")
# C: spirals z -> e^((η + iθ)s) z, one complex lift
ax = axs[1]; ax.set_title("Complex: one complex dial\n(3 + 1: boost and turn, z ↦ m·z)", fontsize=10)
s = np.linspace(-4, 2.2, 600)
for ph in np.linspace(0, 2 * math.pi, 7, endpoint=False):
    z = np.exp((0.35 + 1j) * s + 1j * ph)
    ax.plot(z.real, z.imag, color=PURPLE, lw=1.2)
ax.plot(0, 0, "ko"); ax.set_aspect("equal"); ax.set_xlim(-2.2, 2.2); ax.set_ylim(-2.2, 2.2); ax.axis("off")
ax.text(0, -2.15, "|m| boosts, arg m turns", ha="center", fontsize=8, color=GREY)
# split: two independent scalings along the light-cone lines u and v
ax = axs[2]; ax.set_title("Split-complex: two real dials\n(2 + 2: u and v scale apart)", fontsize=10)
for c in (0.3, 0.8, 1.5):
    for su, sv in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
        tt = np.linspace(-2, 1, 100); u = su * c * np.exp(tt); v = sv * c * np.exp(0.4 * tt)
        x, y = (u + v) / 2, (u - v) / 2
        ax.plot(x, y, color=GREEN, lw=1)
ax.plot([-2, 2], [-2, 2], color=RED, lw=1.5); ax.plot([-2, 2], [2, -2], color=RED, lw=1.5)
ax.text(1.0, 1.6, "wall", color=RED, fontsize=8)
ax.set_aspect("equal"); ax.set_xlim(-2, 2); ax.set_ylim(-2, 2); ax.axis("off")
# dual: a scaling plus a shear, degenerate
ax = axs[3]; ax.set_title("Dual: a dial plus a slide\n(degenerate: a null direction)", fontsize=10)
for y0 in np.linspace(-1.5, 1.5, 7):
    tt = np.linspace(0, 1.4, 50); x = 0.5 * np.exp(0.5 * tt); y = y0 + tt * 0.8
    ax.plot(np.r_[-x[::-1], x], np.r_[y[::-1], y], color=GREY, lw=1)
ax.plot([0, 0], [-2, 2], color=RED, lw=1.5); ax.text(0.08, 1.6, "wall", color=RED, fontsize=8)
ax.set_aspect("equal"); ax.set_xlim(-2, 2); ax.set_ylim(-2, 2); ax.axis("off")
# H: seven generators, the turns don't commute
ax = axs[4]; B = od.axis_algebra("H")
C = np.array([[np.abs(a @ b - b @ a).max() for b in B] for a in B])
ax.imshow(C, cmap="Reds"); ax.set_title("Quaternions: 7 motions, 6 are turns\n(5 + 1: they don't commute)", fontsize=10)
ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("size of AB − BA for each pair (white: 0)", fontsize=8)
fig.suptitle("1. The motions that keep one axis fixed (two points of the sky), on each number system", fontsize=12)
fig.tight_layout(); fig.savefig("figures/1-axis-motions.png"); plt.close(fig)

# ---------------------------------------------------------------- 2. turns about an axis commute only in 3D
fig = plt.figure(figsize=(13, 4.4))
ax = fig.add_subplot(1, 3, 1); ax.set_title("Space 3D: turns about one axis are a circle\n30° then 50° = 50° then 30°", fontsize=10)
th = np.linspace(0, 2 * math.pi, 200); ax.plot(np.cos(th), np.sin(th), color=GREY, lw=0.8)
for (a0, a1, col) in ((0, 30, BLUE), (30, 80, BLUE)):
    tt = np.radians(np.linspace(a0, a1, 30)); ax.plot(0.8 * np.cos(tt), 0.8 * np.sin(tt), color=col, lw=3)
for (a0, a1, col) in ((0, 50, ORANGE), (50, 80, ORANGE)):
    tt = np.radians(np.linspace(a0, a1, 30)); ax.plot(1.05 * np.cos(tt), 1.05 * np.sin(tt), color=col, lw=3)
ax.plot([0, math.cos(math.radians(80)) * 1.3], [0, math.sin(math.radians(80)) * 1.3], "k--", lw=1)
ax.text(0.05, 1.3, "same end", fontsize=8); ax.plot(0, 0, "k+", ms=12)
ax.text(0, -1.35, "the axis points out of the page;\nangles just add: one dial", ha="center", fontsize=8, color=GREY)
ax.set_aspect("equal"); ax.axis("off"); ax.set_xlim(-1.5, 1.5); ax.set_ylim(-1.6, 1.5)


def draw_frame(ax, R, title):
    ax.set_title(title, fontsize=10)
    for v, col, lab in ((np.array([1, 0, 0]), RED, "x"), (np.array([0, 1, 0]), GREEN, "y"), (np.array([0, 0, 1]), BLUE, "z")):
        w = R @ v; ax.quiver(0, 0, 0, *w, color=col, lw=2, arrow_length_ratio=0.15)
        ax.text(*(1.15 * w), lab, color=col)
    ax.set_xlim(-1, 1); ax.set_ylim(-1, 1); ax.set_zlim(-1, 1); ax.set_box_aspect((1, 1, 1))
    ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])


R1 = od.rot(3, 1, 2, math.pi / 2); R2 = od.rot(3, 0, 2, math.pi / 2)
draw_frame(fig.add_subplot(1, 3, 2, projection="3d"), R2 @ R1, "Space 4D or more: turns about an axis\ninclude SO(3): quarter turn A, then B")
draw_frame(fig.add_subplot(1, 3, 3, projection="3d"), R1 @ R2, "B, then A: a different result\n(drawn on the 3 directions across the axis)")
fig.suptitle("2. One law per axis: the turns that keep an axis compose by one commuting law only in 3 space directions", fontsize=12)
fig.tight_layout(); fig.savefig("figures/2-turns-commute.png"); plt.close(fig)

# ---------------------------------------------------------------- 3. the split dial is two laws
fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
ax = axs[0]; ax.set_title("Where the lift 1 + k·a has no inverse (k = 1)", fontsize=10)
ax.plot(-1, 0, "o", color=PURPLE, ms=10, label="complex: one point")
xs = np.linspace(-3, 1, 10)
ax.plot(xs, xs + 1, color=GREEN, lw=2, label="split-complex: two lines (a light cone)")
ax.plot(xs, -(xs + 1), color=GREEN, lw=2)
ax.axvline(-1, color=GREY, lw=2, ls="--", label="dual: one line")
ax.plot(0, 0, "k*", ms=10); ax.text(0.08, 0.1, "identity 0")
ax.set_xlim(-3, 1); ax.set_ylim(-2, 2); ax.set_aspect("equal"); ax.legend(fontsize=8, loc="lower left")
ax.set_xlabel("real part of a"); ax.set_ylabel("second part of a")
ax = axs[1]; ax.set_title("Compose 12 split values in turn: u = x + y and v = x − y\neach run the plain law on their own", fontsize=10)
rng = np.random.default_rng(3); _, TS = od.algebra("split"); k = np.array([0.5, 0.0])
acc = np.zeros(2); us, vs, pu, pv = [], [], [0.0], [0.0]
for _ in range(12):
    a = rng.normal(scale=0.25, size=2); acc = od.law(TS, k, acc, a)
    us.append(acc[0] + acc[1]); vs.append(acc[0] - acc[1])
    pu.append(pu[-1] + (a[0] + a[1]) + 0.5 * pu[-1] * (a[0] + a[1])); pv.append(pv[-1] + (a[0] - a[1]) + 0.5 * pv[-1] * (a[0] - a[1]))
n = np.arange(1, 13)
ax.plot(n, us, "o", color=ORANGE, ms=8, label="u from the split law"); ax.plot(n, pu[1:], "-", color=ORANGE, label="plain law on u alone")
ax.plot(n, vs, "s", color=BLUE, ms=7, label="v from the split law"); ax.plot(n, pv[1:], "-", color=BLUE, label="plain law on v alone")
ax.set_xlabel("values composed"); ax.legend(fontsize=8)
fig.suptitle("3. One wall or many: a split dial is two dials in disguise (Lean: split_law_u, split_law_v)", fontsize=12)
fig.tight_layout(); fig.savefig("figures/3-split-is-two.png"); plt.close(fig)

# ---------------------------------------------------------------- 4. past and future apart only with one time
fig = plt.figure(figsize=(12, 5))
ax = fig.add_subplot(1, 2, 1, projection="3d"); ax.set_title("One time, two space: the cone has two halves\n(future and past never meet)", fontsize=10)
r = np.linspace(0, 1, 20); p = np.linspace(0, 2 * math.pi, 40); Rr, P = np.meshgrid(r, p)
ax.plot_surface(Rr * np.cos(P), Rr * np.sin(P), Rr, color=ORANGE, alpha=0.5)
ax.plot_surface(Rr * np.cos(P), Rr * np.sin(P), -Rr, color=BLUE, alpha=0.5)
ax.text(0, 0, 1.15, "future", color=ORANGE); ax.text(0, 0, -1.3, "past", color=BLUE)
ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_zlabel("t")
ax = fig.add_subplot(1, 2, 2, projection="3d"); ax.set_title("Two times, one space: timelike is everything outside the grey light cone,\none piece: a timelike circle turns future into past", fontsize=10)
z = np.linspace(-1, 1, 20); Z, P = np.meshgrid(z, p)
ax.plot_surface(np.abs(Z) * np.cos(P), np.abs(Z) * np.sin(P), Z, color=GREY, alpha=0.25)
cc = np.linspace(0, math.pi, 60)
ax.plot(1.2 * np.cos(cc), 1.2 * np.sin(cc), 0 * cc, color=RED, lw=3)
ax.text(1.3, 0, 0, "now 'future'", color=RED, fontsize=8); ax.text(-1.6, 0, 0.1, "now 'past'", color=RED, fontsize=8)
ax.set_xlabel("t₁"); ax.set_ylabel("t₂"); ax.set_zlabel("x")
fig.suptitle("4. One wall, one time: an arrow of time needs past and future kept apart", fontsize=12)
fig.tight_layout(); fig.savefig("figures/4-one-time.png"); plt.close(fig)

# ---------------------------------------------------------------- 5. the sieve
fig, ax = plt.subplots(figsize=(12, 5)); ax.axis("off"); ax.set_xlim(0, 12); ax.set_ylim(0, 7.6)
cols = ["number\nsystem", "1. one law\nper axis", "2. one wall\n(one time)", "3. a turn\nabout the axis", "spacetime"]
xs = [0.3, 2.6, 5.0, 7.4, 9.8]
for x, c in zip(xs, cols):
    ax.text(x + 0.9, 7.0, c, ha="center", va="center", fontsize=10, weight="bold")
rows = [("real", (True, True, False), "2 + 1"), ("complex", (True, True, True), "3 + 1"),
        ("split-complex", (True, False, False), "2 + 2"), ("dual", (True, False, False), "degenerate"),
        ("quaternion", (False, True, True), "5 + 1"), ("octonion", (False, True, True), "9 + 1 (no group)")]
for r_i, (name, req, st) in enumerate(rows):
    y = 5.8 - r_i * 0.95; good = all(req)
    box(ax, xs[0], y - 0.35, 1.8, 0.7, name, PURPLE if good else GREY, fs=10, alpha=0.25 if good else 0.12)
    for x, ok in zip(xs[1:4], req):
        box(ax, x, y - 0.35, 1.8, 0.7, "✓" if ok else "✗", GREEN if ok else RED, fs=14, alpha=0.25)
    box(ax, xs[4], y - 0.35, 1.8, 0.7, st, PURPLE if good else GREY, fs=10, alpha=0.25 if good else 0.12)
ax.text(6, 0.0, "1 from the law's own commuting (each axis is one law); 2 from time's arrow (one wall, past apart from future);"
        "\n3 from spin ½ and quantum's i (a turn about the axis). Each is a requirement we hold, not a theorem of the law.",
        ha="center", fontsize=9, color=GREY)
fig.suptitle("5. The sieve: only the complex dial passes all three, and it gives 3 + 1", fontsize=12)
fig.savefig("figures/5-sieve.png", bbox_inches="tight"); plt.close(fig)
print("wrote figures/1..5")
