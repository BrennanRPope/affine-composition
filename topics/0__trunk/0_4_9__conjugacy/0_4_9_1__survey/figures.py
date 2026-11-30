"""Figures for 0.4.9.1, the conjugacy survey."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

plt.rcParams.update({"font.size": 10, "figure.dpi": 130})
BLUE, ORANGE, GREEN, GREY, RED, PURPLE = "#2b6cb0", "#dd6b20", "#2f855a", "#718096", "#c53030", "#6b46c1"


def portrait(ax, X, cx, cy, r, col):
    """A small flow picture for the generator X, drawn at (cx, cy) with radius r."""
    th = np.linspace(0, 2 * np.pi, 9)[:-1]
    for t0 in th:
        p = 0.35 * np.array([np.cos(t0), np.sin(t0)])
        pts = [p.copy()]
        for _ in range(60):
            p = p + 0.03 * (X @ p)
            if np.linalg.norm(p) > 1:
                break
            pts.append(p.copy())
        pts = np.array(pts)
        ax.plot(cx + r * pts[:, 0], cy + r * pts[:, 1], color=col, lw=0.9)
    ax.add_patch(plt.Circle((cx, cy), r, fc="white", ec=GREY, lw=0.5, zorder=0))


# ---------------------------------------------------------------- 1. the (k, d) plane
fig, ax = plt.subplots(figsize=(8.6, 6.8))
kk = np.linspace(-4, 4, 400)
ax.fill_between(kk, kk ** 2 / 4, 6, color=ORANGE, alpha=0.12)
ax.fill_between(kk, -3, kk ** 2 / 4, color=BLUE, alpha=0.10)
ax.plot(kk, kk ** 2 / 4, color=GREEN, lw=2)
ax.axhline(0, color=BLUE, lw=2.5)
ax.axvline(0, color=GREY, lw=0.6)
ax.set_xlim(-4, 4); ax.set_ylim(-3, 6)
ax.set_xlabel("k = trace of the generator X  (the law's dial)")
ax.set_ylabel("d = determinant of X")
ax.text(0.15, -0.4, "d = 0: the law a ∘ₖ b itself (X of rank one)", color=BLUE, fontsize=9, weight="bold")
ax.text(0.2, 4.9, "k² < 4d: turning\n(tan addition; a turn and a scale)", color=ORANGE, fontsize=9)
ax.text(0.6, -2.5, "k² > 4d: two laws side by side\n(velocity addition; a stretch)", color=BLUE, fontsize=9)
ax.annotate("k² = 4d: plain addition\n(a shear)", (-2.0, 1.0), (-3.9, 2.6), color=GREEN, fontsize=9,
            arrowprops=dict(arrowstyle="->", color=GREEN))
# each small flow picture sits at its own generator's (k, d)
portrait(ax, np.array([[-0.4, -2.0], [2.0, -0.4]]), -0.8, 4.16, 0.5, ORANGE)
portrait(ax, np.array([[1.2, 0.0], [0.0, -1.4]]), -0.2, -1.68, 0.5, BLUE)
portrait(ax, np.array([[-1.0, 1.5], [0.0, -1.0]]), -2.0, 1.0, 0.42, GREEN)
portrait(ax, np.array([[-1.5, 0.0], [0.0, 0.0]]), -1.5, 0.0, 0.36, BLUE)
for (px, py) in [(-0.8, 4.16), (-0.2, -1.68), (-2.0, 1.0), (-1.5, 0.0)]:
    ax.plot(px, py, ".", color="k", ms=3)
ax.set_title("The (k, d) plane: every 2x2 dial I + aX, sorted by what no view change can alter\n"
             "(the same plane sorts the perspective maps of a line by tr²/det)", fontsize=10)
fig.savefig("figures/1-the-k-d-plane.png", bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- 2. the dimension direction
def partitions_list(n, mx=None):
    if mx is None:
        mx = n
    if n == 0:
        return [[]]
    out = []
    for p in range(min(n, mx), 0, -1):
        for rest in partitions_list(n - p, p):
            out.append([p] + rest)
    return out


fig, ax = plt.subplots(figsize=(12, 6.2))
ax.set_xlim(-0.5, 24); ax.set_ylim(0.3, 7.2); ax.axis("off")
for n in range(1, 7):
    y = 7 - n
    count = sum(len(partitions_list(n - 2 * c)) * len(partitions_list(c)) for c in range(n // 2 + 1))
    ax.text(-0.4, y + 0.12, f"n = {n}: {count}", fontsize=10, weight="bold")
    col = 1.6
    for c in range(n // 2 + 1):
        r = n - 2 * c
        for pr in partitions_list(r):
            for pc in partitions_list(c):
                x0 = col
                for part in pr:
                    ax.add_patch(Rectangle((x0, y), 0.18 * part, 0.45, fc=BLUE, ec="white",
                                           hatch="///" if part > 1 else None, alpha=0.8))
                    x0 += 0.18 * part
                for part in pc:
                    ax.add_patch(Rectangle((x0, y), 0.36 * part, 0.45, fc=ORANGE, ec="white",
                                           hatch="///" if part > 1 else None, alpha=0.8))
                    x0 += 0.36 * part
                col = x0 + 0.2
ax.add_patch(Rectangle((14.5, 6.3), 0.18, 0.4, fc=BLUE)); ax.text(14.8, 6.38, "a copy of the law (a real eigenvalue)", fontsize=9)
ax.add_patch(Rectangle((14.5, 5.7), 0.36, 0.4, fc=ORANGE)); ax.text(14.95, 5.78, "a copy of turning (a complex pair)", fontsize=9)
ax.add_patch(Rectangle((14.5, 5.1), 0.36, 0.4, fc=GREY, hatch="///", alpha=0.6)); ax.text(14.95, 5.18, "a repeated root: a shear block (plain addition inside)", fontsize=9)
ax.text(14.5, 4.3, "Each row: every kind of one-generator dial in n\ndimensions, up to a change of view. "
        "n = 2 is the\n(k, d) plane's three regions. The number is the count.", fontsize=9, color=GREY)
ax.set_title("The dimension direction: past n = 2 a dial no longer closes on a line, and its closed algebra is "
             "built from the three kinds", fontsize=11)
fig.savefig("figures/2-the-dimension-direction.png", bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- 3. a view that folds
fig, axs = plt.subplots(1, 2, figsize=(11, 4.8), gridspec_kw={"width_ratios": [1, 1.25]})
ax = axs[0]
th = np.linspace(0, 2 * np.pi, 300)
ax.plot(np.cos(th), np.sin(th), color=GREY, lw=1)
t1 = 0.7
for tt, col, lab in [(t1, BLUE, "z"), (-t1, BLUE, "1/z"), (2 * t1, ORANGE, "z²"), (-2 * t1, ORANGE, "1/z²")]:
    ax.plot(np.cos(tt), np.sin(tt), "o", color=col, ms=7)
    ax.annotate(lab, (np.cos(tt), np.sin(tt)), (1.18 * np.cos(tt) - 0.08, 1.18 * np.sin(tt) - 0.05), color=col)
    ax.plot([np.cos(tt), np.cos(tt)], [np.sin(tt), -1.55], color=col, lw=0.6, ls=":")
ax.plot([-1, 1], [-1.55, -1.55], color=PURPLE, lw=3)
ax.text(-0.95, -1.85, "fold onto [-2, 2]: x = z + 1/z = 2 cos θ", color=PURPLE, fontsize=9)
ax.set_aspect("equal"); ax.axis("off"); ax.set_ylim(-2.0, 1.4)
ax.set_title("on the circle, z ↦ z² doubles the angle;\nz and 1/z land on the same x", fontsize=9)
ax = axs[1]
xs = np.linspace(-2, 2, 400)
ax.plot(xs, xs ** 2 - 2, color=PURPLE, lw=2)
ax.plot(xs, xs, color=GREY, lw=0.7)
xv = 0.3
for _ in range(25):
    yv = xv * xv - 2
    ax.plot([xv, xv], [xv, yv], color=ORANGE, lw=0.6)
    ax.plot([xv, yv], [yv, yv], color=ORANGE, lw=0.6)
    xv = yv
ax.set_xlim(-2.1, 2.1); ax.set_ylim(-2.1, 2.1); ax.set_aspect("equal")
ax.set_title("what is left: x ↦ x² - 2 (the Mandelbrot tip c = -2),\nchaotic at rate log 2, the same as angle doubling",
             fontsize=9)
fig.suptitle("A semiconjugacy is a view that folds: it carries one map onto another but cannot be undone", y=1.02)
fig.savefig("figures/3-a-view-that-folds.png", bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- 4. the survey at a glance
rows = [
    ("inner (one dial)", "everything", "yes, and trivial:\nthe law is abelian", "turning about one axis\ncommutes", BLUE),
    ("affine view", "slope m; the kind", "yes: a law element\n(the wall moves, k rescales)", "model/view matrix;\nP M P⁻¹ frame change", BLUE),
    ("perspective view", "cross-ratio; tr²/det", "yes: law elements with\nthe wall anywhere", "projection matrix;\ndivide by w", GREEN),
    ("similarity of generators", "(k, d); in n dims\nthe Jordan blocks", "it sorts the dials:\nthe (k, d) plane", "is this transform a turn,\nshear or stretch?", GREEN),
    ("slope (log) view", "the law, as addition", "no: curved, but it is\nthe law's own log", "exposure in stops;\nlog-space blending", ORANGE),
    ("analytic (Koenigs,\nBöttcher, Fatou, Siegel)", "the multiplier m,\nnear one point", "no: curved, built as a\nlimit of law steps", "a local frame per object;\nit stops at a fold", ORANGE),
    ("smooth (Sternberg)", "m, if no resonance", "no", "a smooth warp", PURPLE),
    ("topological\n(Hartman–Grobman)", "only in / out counts", "no", "a rubber-sheet warp\n(keeps which way things flow)", PURPLE),
    ("quasiconformal (Beltrami)", "a field of ovals", "no: one view per field", "free-form deformation;\ntexture warp", PURPLE),
    ("time change", "the orbits, not the clock", "not a view of space", "retiming; easing curves", GREY),
    ("semiconjugacy", "what survives the fold", "not invertible", "texture wrap (UV mod 1)", GREY),
    ("statistical (measure)", "rates, like log 2", "not a pointwise view", "noise matched by statistics", GREY),
]
fig, ax = plt.subplots(figsize=(13, 9.2))
ax.set_xlim(0, 13); ax.set_ylim(0, len(rows) + 1.1); ax.axis("off")
heads = ["kind of view (strict → loose)", "what it keeps", "is the view a law element?", "graphics-engine view change"]
xs0 = [0.1, 3.2, 6.1, 9.4]; ws = [3.0, 2.8, 3.2, 3.4]
for x0, h in zip(xs0, heads):
    ax.text(x0 + 0.05, len(rows) + 0.55, h, weight="bold")
for r, (a1, a2, a3, a4, col) in enumerate(rows):
    y0 = len(rows) - 1 - r + 0.1
    for x0, wd, txt in zip(xs0, ws, (a1, a2, a3, a4)):
        ax.add_patch(FancyBboxPatch((x0, y0), wd, 0.8, boxstyle="round,pad=0.02", fc=col, ec="none", alpha=0.15))
        ax.text(x0 + 0.08, y0 + 0.4, txt, va="center", fontsize=8.5)
fig.suptitle("Every kind of conjugacy is a kind of view change. The looser the view, the more maps look alike", fontsize=12)
fig.savefig("figures/4-the-survey.png", bbox_inches="tight"); plt.close(fig)
print("wrote figures 1-4")
