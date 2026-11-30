"""Figures for tree 2.2.11: the shape space (n, k, p).  python3 figures.py -> figures/*.png"""
import math, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
BLUE, GREEN, RED, ORANGE, PURPLE, GREY = "#2b6cb0", "#2f855a", "#c53030", "#dd6b20", "#6b46c1", "#718096"

def boundary(k, p, m=400):
    """corner boundary of |x|^p o_k |y|^p = 1: y^p = (1 - x^p)/(1 + k x^p), mirrored to all four quadrants"""
    x = np.linspace(0, 1, m); y = ((1 - x ** p) / (1 + k * x ** p)) ** (1 / p)
    X = np.concatenate([x, x[::-1], -x, -x[::-1]]); Y = np.concatenate([y, -y[::-1], -y, y[::-1]])
    return X, Y

# Figure 1: the n = 2 slice, a grid of shapes over (k, p)
ks = [-0.97, -0.6, 0.0, 1.0, 6.0]; ps = [0.6, 1.0, 1.5, 2.0, 4.0, 20.0]
fig, ax = plt.subplots(len(ps), len(ks), figsize=(9, 10.5))
for i, p in enumerate(ps[::-1]):
    for j, k in enumerate(ks):
        a = ax[i, j]; X, Y = boundary(k, p)
        col = GREY; lab = ""
        if k == 0 and p == 2: col, lab = RED, "sphere"
        elif k == 0 and p == 1: col, lab = ORANGE, "cross-polytope\n(corner = simplex)"
        elif k == -0.97 or p == 20: col = BLUE
        a.fill(X, Y, color=col, alpha=.25); a.plot(X, Y, color=col, lw=1.6)
        a.set_xlim(-1.1, 1.1); a.set_ylim(-1.1, 1.1); a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([])
        if lab: a.set_title(lab, fontsize=8, color=col)
        if i == len(ps) - 1: a.set_xlabel(f"k = {k:g}", fontsize=9)
        if j == 0: a.set_ylabel(f"p = {p:g}", fontsize=9)
fig.suptitle("The n = 2 slice of the shape space. Left to right: the law's k (how axes combine). Bottom to top: roundness p.\n"
             "Blue edges (k → −1, p → ∞) are the cube; the sphere is the one red point (0, 2).", fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.95)); fig.savefig(os.path.join(OUT, "fig1-slice-n2-grid.png"), dpi=120); plt.close(fig)

# Figure 2: the space itself, with the landmark lines along n
fig = plt.figure(figsize=(8.5, 6.5)); ax = fig.add_subplot(projection="3d")
K = lambda k: math.atan(k + 0.5) if k > -1 else math.atan(-0.5)      # squeeze k in (-1, inf) for drawing
P = lambda p: math.log2(p)
ns = np.arange(2, 11)
for (k, p, c, lab) in [(0, 2, RED, "sphere (0, 2)"), (0, 1, ORANGE, "cross-polytope / corner simplex (0, 1)")]:
    ax.plot(ns, [K(k)] * len(ns), [P(p)] * len(ns), color=c, lw=3, label=lab)
kk, pp = np.meshgrid(np.linspace(-1, 6, 2), np.linspace(0.5, 16, 2))
for n in (2, 6, 10):
    ax.plot_surface(np.full((2, 2), n), np.vectorize(K)(kk), np.vectorize(P)(pp), color=GREY, alpha=.08)
nn, pq = np.meshgrid(ns, np.linspace(0.5, 16, 2)); ax.plot_surface(nn, np.full_like(nn, K(-1.0), dtype=float), np.vectorize(P)(pq), color=BLUE, alpha=.25)
nn, kq = np.meshgrid(ns, np.linspace(-1, 6, 2)); ax.plot_surface(nn, np.vectorize(K)(kq), np.full_like(nn, P(16), dtype=float), color=BLUE, alpha=.25)
ax.plot([], [], color=BLUE, lw=6, alpha=.4, label="cube (faces k = −1 and p → ∞)")
ax.set_xlabel("dimension n  (each step is one law step y = m s + b)"); ax.set_ylabel("law's k (squeezed)"); ax.set_zlabel("roundness log₂ p")
ax.set_yticks([K(-1), K(0), K(1), K(6)]); ax.set_yticklabels(["−1", "0", "1", "6"])
ax.set_zticks([P(0.5), 0, 1, 2, 4]); ax.set_zticklabels(["½", "1", "2", "4", "16"])
ax.legend(fontsize=8, loc="upper left"); ax.view_init(20, -60)
ax.set_title("The shape space: every point is a shape; the landmarks are lines running along n", fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig2-the-space.png"), dpi=120); plt.close(fig)

# Figure 3: sphere miss along n on fixed-p lines, and how moves compose
def kfit(n, p):
    target = (1 / math.sqrt(n)) ** p
    f = lambda k: ((1 + k) ** (1 / n) - 1) / k - target
    lo, hi = -0.999999999, -1e-12
    if f(lo) * f(hi) > 0: lo, hi = 1e-12, 1e6
    for _ in range(200):
        m = (lo + hi) / 2
        if f(lo) * f(m) <= 0: hi = m
        else: lo = m
    return m
def miss(n, p):
    k = kfit(n, p); return ((((1 + k) ** 0.5 - 1) / k) ** (1 / p)) * math.sqrt(2) - 1
fig, ax = plt.subplots(1, 2, figsize=(11, 4.3))
nn = np.array([2, 3, 4, 6, 10, 20, 50, 100])
for p, c in ((1.0, ORANGE), (1.5, PURPLE), (2.0, RED), (3.0, BLUE)):
    m = [0.0] * len(nn) if p == 2 else [100 * miss(n, p) for n in nn]
    ax[0].semilogx(nn, m, "o-", color=c, lw=2.4 if p == 2 else 1.5, label=f"p = {p:g}" + (" (exact: the sphere line)" if p == 2 else ", k fitted"))
ax[0].axhline(0, color=GREY, lw=.8); ax[0].set_xlabel("dimension n"); ax[0].set_ylabel("2D slice off the circle (%)")
ax[0].set_title("Bound: away from p = 2 no k keeps the sphere as n grows", fontsize=10); ax[0].legend(fontsize=8); ax[0].grid(alpha=.2)
ax[1].axis("off")
rows = [("n (dimension)", "one law step per axis:\ns → (1 + k xᵖ) s + xᵖ", "the law", GREEN),
        ("p (roundness)", "x → x^r, the same rule\nat every point; r's multiply", "a clean group\n(powers)", BLUE),
        ("k (law's dial)", "the move depends on\nwhere it starts; two moves\ndon't commute (0.4% off)", "only by endpoints\n(no clean group)", ORANGE)]
ax[1].text(0.0, 0.95, "axis", fontsize=9, weight="bold"); ax[1].text(0.3, 0.95, "a move along it", fontsize=9, weight="bold"); ax[1].text(0.72, 0.95, "composes by", fontsize=9, weight="bold")
for i, (a, b, c, col) in enumerate(rows):
    y = 0.75 - 0.27 * i
    ax[1].text(0.0, y, a, fontsize=9, color=col, va="center"); ax[1].text(0.3, y, b, fontsize=8.5, va="center"); ax[1].text(0.72, y, c, fontsize=9, color=col, va="center")
ax[1].text(0.0, 0.0, "Any loop in the space brings a shape back to itself (no twist).", fontsize=8.5, color=GREY)
ax[1].set_title("How moves compose along each axis", fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig3-sphere-miss-and-moves.png"), dpi=130); plt.close(fig)
print("wrote 3 figures")
