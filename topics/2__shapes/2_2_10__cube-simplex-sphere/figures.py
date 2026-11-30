"""Figures for tree 2.2.10: cube, simplex and sphere on one dial.  python3 figures.py -> figures/*.png"""
import math, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "figures")
BLUE, GREEN, RED, ORANGE, PURPLE, GREY = "#2b6cb0", "#2f855a", "#c53030", "#dd6b20", "#6b46c1", "#718096"

def law_curve(k, n=400):
    """the curve x o_k y = 1 in the unit square: y = (1 - x)/(1 + k x)"""
    x = np.linspace(0, 1, n); return x, (1 - x) / (1 + k * x)

# Figure 1: the two dials side by side, in the corner of the square
fig, ax = plt.subplots(1, 2, figsize=(11, 5.3))
cm = plt.get_cmap("coolwarm")
for i, k in enumerate([-0.999, -0.97, -0.9, -0.75, -0.5, -0.25, 0, 1, 4, 20]):
    x, y = law_curve(k); c = cm(1 - i / 9)
    ax[0].plot(x, y, color=c, lw=2.2 if k in (0, -0.999) else 1.4, label=f"k = {k:g}")
kb = 2 - 2 * math.sqrt(2); x, y = law_curve(kb)
ax[0].plot(x, y, color=GREEN, lw=2.2, label=f"k = {kb:.3f} (meets the circle on the diagonal)")
t = np.linspace(0, math.pi / 2, 200); ax[0].plot(np.cos(t), np.sin(t), "--", color=RED, lw=1.6, label="circle (sphere), not on this dial")
ax[0].set_title("The law's own dial: region x ∘ₖ y ≤ 1\nk = −1 cube (independent)  →  k = 0 simplex (exclusive)  →  k → ∞ cross", fontsize=10)
for i, p in enumerate([60, 8, 4, 2, 1.5, 1, 0.6, 0.35]):
    yy = np.clip(1 - np.linspace(0, 1, 400) ** p, 0, 1) ** (1 / p)
    ax[1].plot(np.linspace(0, 1, 400), yy, color=cm(i / 7) if p != 2 else RED, lw=2.4 if p in (1, 2, 60) else 1.4, label=f"p = {p:g}")
ax[1].set_title("The roundness dial (already in the repo, 2.3.1): xᵖ + yᵖ ≤ 1\np → ∞ cube  →  p = 2 sphere  →  p = 1 simplex  →  p → 0 cross", fontsize=10)
for a in ax:
    a.set_aspect("equal"); a.set_xlim(0, 1.05); a.set_ylim(0, 1.05); a.legend(fontsize=7, loc="lower left"); a.grid(alpha=.2)
fig.text(0.5, 0.01, "Both dials share three landmarks (cube, simplex, cross). The circle sits only on the right-hand dial; the law's curves come within 1.7% of it in 2D but never meet it.",
         ha="center", fontsize=9, color=GREY)
fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(os.path.join(OUT, "fig1-two-dials-in-the-corner.png"), dpi=130); plt.close(fig)

# Figure 2: the path cube -> simplex -> sphere in 3D (corner region), with what each step gives up
def surface(ax, ruler, color, title, note):
    u, v = np.meshgrid(np.linspace(0, 1, 70), np.linspace(0, 1, 70))
    # parametrise the curved face by shares (s1, s2, s3) on the flat simplex, then undo the ruler per axis
    s1, s2 = u * (1 - v), u * v; s3 = 1 - u
    X, Y, Z = ruler(s1), ruler(s2), ruler(s3)
    ax.plot_surface(X, Y, Z, color=color, alpha=.75, linewidth=0, shade=True)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_zlim(0, 1); ax.set_box_aspect((1, 1, 1))
    ax.set_title(title, fontsize=10); ax.text2D(0.02, -0.02, note, transform=ax.transAxes, fontsize=8, color=GREY)
    ax.set_xticks([0, 1]); ax.set_yticks([0, 1]); ax.set_zticks([0, 1]); ax.view_init(22, 35)
def inv_law(k):
    return lambda s: ((1 + k) ** s - 1) / k
fig = plt.figure(figsize=(14, 4.4))
specs = [(inv_law(-0.999999), BLUE, "cube  (k = −1)", "8 corners, 6 faces\naxes independent"),
         (inv_law(-0.97), PURPLE, "k = −0.97", "far corner rounding off"),
         (inv_law(-0.6), PURPLE, "k = −0.6", "one curved face; 4 corners"),
         (lambda s: s, ORANGE, "simplex  (k = 0)", "4 corners, 4 faces\none flat tie: x+y+z = 1"),
         (np.sqrt, RED, "sphere corner  (√ of the simplex)", "same 4 corners;\nthe last face bends")]
for i, (r, c, ti, no) in enumerate(specs):
    surface(fig.add_subplot(1, 5, i + 1, projection="3d"), r, c, ti, no)
fig.suptitle("Cube → simplex is the law's own dial (gives up independent axes and 4 corners); simplex → sphere is the square root (gives up the flat face)", fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig2-cube-simplex-sphere-path.png"), dpi=120); plt.close(fig)

# Figure 3: the ledger, and the bound in higher dimensions
fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
ns = np.arange(2, 9)
ax[0].semilogy(ns, 2.0 ** ns, "o-", color=BLUE, label="cube corners 2ⁿ")
ax[0].semilogy(ns, ns + 1, "o-", color=ORANGE, label="simplex corners n+1")
ax[0].semilogy(ns, [2 ** n * math.factorial(n) for n in ns], "s--", color=BLUE, alpha=.6, label="cube symmetries 2ⁿ n!")
ax[0].semilogy(ns, [math.factorial(n + 1) for n in ns], "s--", color=ORANGE, alpha=.6, label="simplex symmetries (n+1)!")
ax[0].axhline(1e5, color=RED, lw=0); ax[0].text(2.1, 3e4, "sphere: no corners, every rotation (continuous)", color=RED, fontsize=8)
ax[0].set_xlabel("dimension n"); ax[0].set_title("What each step gives up (full shapes)", fontsize=10); ax[0].legend(fontsize=8); ax[0].grid(alpha=.2)
def k_diag(n):
    lo, hi = -0.999999999, -1e-12
    f = lambda k: ((1 + k) ** (1 / n) - 1) / k - 1 / math.sqrt(n)
    for _ in range(100):
        m = (lo + hi) / 2
        if f(lo) * f(m) <= 0: hi = m
        else: lo = m
    return m
nn = np.array([2, 3, 4, 6, 10, 20, 50, 100]); kk = np.array([k_diag(n) for n in nn])
miss = ((np.sqrt(1 + kk) - 1) / kk) * math.sqrt(2) - 1
ax[1].semilogx(nn, 100 * miss, "o-", color=RED)
for n, k, m in zip(nn, kk, miss):
    if n in (2, 4, 10, 100): ax[1].annotate(f"k = {k:.3f}", (n, 100 * m), textcoords="offset points", xytext=(4, -12), fontsize=8)
ax[1].set_xlabel("dimension n"); ax[1].set_ylabel("2D slice off the circle (%)")
ax[1].set_title("Bound: the k that fits the sphere's diagonal runs to the cube,\nand the fit gets worse with dimension (p = 2 is exact in every n)", fontsize=10); ax[1].grid(alpha=.2)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig3-ledger-and-bound.png"), dpi=130); plt.close(fig)
print("wrote 3 figures")
