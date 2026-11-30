"""Figures for 0.4.9, conjugacy as a change of view. Run checks.py first (it writes beltrami_view.npz)."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, FancyBboxPatch

plt.rcParams.update({"font.size": 10, "figure.dpi": 130})
BLUE, ORANGE, GREEN, GREY, RED, PURPLE = "#2b6cb0", "#dd6b20", "#2f855a", "#718096", "#c53030", "#6b46c1"

# ---------------------------------------------------------------- 1. curved shape from an affine view vs a curved map
fig, axs = plt.subplots(1, 2, figsize=(11, 5))
ax = axs[0]
mstep = 0.86 * np.exp(0.42j)
tt = np.linspace(-1, 1, 50)
for n, al in [(0, 0.25), (3, 0.55), (7, 1.0)]:
    for c0 in np.linspace(-1, 1, 6):
        for line in (c0 + 1j * tt, tt + 1j * c0):
            img = mstep ** n * line
            ax.plot(img.real, img.imag, color=BLUE, lw=0.8, alpha=al)
orbit = (1 + 0.6j) * mstep ** np.arange(40)
ax.plot(orbit.real, orbit.imag, "o-", color=ORANGE, ms=3, lw=1)
ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
ax.set_title("one law element, repeated: turn and shrink\nthe grid stays straight; one point traces a spiral",
             fontsize=9)
ax = axs[1]
cq = -0.2
for c0 in np.linspace(-1, 1, 9):
    for line in (c0 + 1j * tt, tt + 1j * c0):
        ax.plot(line.real, line.imag, color=GREY, lw=0.4, alpha=0.5)
        img = line ** 2 + cq
        ax.plot(img.real, img.imag, color=PURPLE, lw=0.9)
ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
ax.set_title("a curved map, once: z -> z² - 0.2\nthe grid itself bends (grey: before)", fontsize=9)
fig.suptitle("Curved shapes can come from affine views; a curved map bends the grid itself", fontsize=11, y=1.04)
fig.savefig("figures/1-spiral-vs-bend.png", bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- 2. Koenigs: the straight view and its edge
cval = -0.2
pfix = (1 - np.sqrt(1 - 4 * cval)) / 2
lam = 2 * pfix
n = 500
xs = np.linspace(-1.8, 1.8, n)
Xg, Yg = np.meshgrid(xs, xs)
Zg = Xg + 1j * Yg
wv = Zg - pfix
alive = np.ones(Zg.shape, bool)
for j in range(90):
    wv = np.where(alive, lam * wv + wv * wv, wv)
    alive &= np.abs(wv) < 10
phi = np.where(alive, wv / lam ** 90, np.nan)


def koen(w0):
    w = complex(w0)
    for j in range(90):
        w = lam * w + w * w
    return w / lam ** 90


rc = abs(koen(-lam / 2))
fig, axs = plt.subplots(1, 2, figsize=(11, 5))
ax = axs[0]
ax.contourf(Xg, Yg, np.log(np.abs(phi)), levels=30, cmap="Blues_r")
ax.contour(Xg, Yg, np.abs(phi), levels=[rc], colors=[RED], linewidths=1.5)
ax.plot(0, 0, "x", color=RED, ms=9, mew=2)
ax.plot(pfix, 0, "o", color=ORANGE, ms=6)
ax.annotate("critical point", (0, 0), (0.1, 0.45), color=RED, fontsize=8, arrowprops=dict(arrowstyle="->", color=RED))
ax.annotate("fixed point", (pfix, 0), (-0.9, -0.5), color=ORANGE, fontsize=8, arrowprops=dict(arrowstyle="->", color=ORANGE))
ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
ax.set_xlim(-1.3, 1.3); ax.set_ylim(-1.3, 1.3)
ax.set_title("z² - 0.2: the Koenigs view |phi| (shading) on the basin\nred: the critical level, a figure 8; its left lobe is the largest "
             "straight disc", fontsize=9)
ax = axs[1]
th = np.linspace(0, 2 * np.pi, 400)
N, r0 = 300, 0.09
co = np.zeros(N + 1); co[1] = r0
for j in range(2, N + 1):
    co[j] = sum(co[i] * co[j - i] for i in range(1, j)) / (lam ** j - lam)
for frac, col in [(0.3, BLUE), (0.6, BLUE), (0.9, BLUE), (0.995, RED)]:
    wcirc = frac * rc / r0 * np.exp(1j * th)
    zc = pfix + np.polyval(co[::-1], wcirc)
    ax.plot(zc.real, zc.imag, color=col, lw=1.2)
ax.plot(0, 0, "x", color=RED, ms=9, mew=2); ax.plot(pfix, 0, "o", color=ORANGE, ms=6)
ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
ax.set_title("the inverse view psi carries straight circles onto the basin;\nat the last circle it pinches at the "
             "critical point (the fold)", fontsize=9)
fig.savefig("figures/2-koenigs-view.png", bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- 3. Böttcher: the outside of the Mandelbrot set
n = 700
xs = np.linspace(-2.4, 1.0, n); ys = np.linspace(-1.5, 1.5, int(n * 3 / 3.4))
Xg, Yg = np.meshgrid(xs, ys)
C = Xg + 1j * Yg
z = np.zeros_like(C); G = np.full(C.shape, np.nan); bit = np.zeros(C.shape)
done = np.zeros(C.shape, bool)
for j in range(200):
    z = np.where(done, z, z * z + C)
    esc = (~done) & (np.abs(z) > 1e3)
    G[esc] = np.log(np.abs(z[esc])) / 2 ** (j + 1)
    bit[esc] = (z[esc].imag > 0)
    done |= esc
fig, ax = plt.subplots(figsize=(7.5, 6.5))
ax.imshow(np.where(done, bit, np.nan), extent=[xs[0], xs[-1], ys[0], ys[-1]], origin="lower", cmap="Greys",
          vmin=-1.5, vmax=2.5, alpha=0.7)
ax.contour(Xg, Yg, np.log(np.where(done, G, np.nan)), levels=np.linspace(-6, 0.5, 14), colors=[BLUE],
           linewidths=0.7)
ax.imshow(np.where(done, np.nan, 1.0), extent=[xs[0], xs[-1], ys[0], ys[-1]], origin="lower", cmap="Purples",
          vmin=0, vmax=1.3)
ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
ax.set_title("Böttcher's view: outside the Mandelbrot set, z² + c is the law's own squaring.\nBlue: circles of the "
             "straight view (equipotentials); grey bands: its rays. The view stops at the set's edge.", fontsize=9)
fig.savefig("figures/3-bottcher-view.png", bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- 4. the ovals' straightening view
D = np.load("beltrami_view.npz")
mu, fmap, g1 = D["mu"], D["fmap"], D["g"]
fig, axs = plt.subplots(1, 2, figsize=(11, 5))
ax = axs[0]
for i in range(4, len(g1), 8):
    for j in range(4, len(g1), 8):
        mm = mu[j, i].real
        if abs(g1[i]) > 3.2 or abs(g1[j]) > 3.2:
            continue
        rr = 0.22
        ax.add_patch(Ellipse((g1[i], g1[j]), 2 * rr * (1 + mm), 2 * rr * (1 - mm), fc=ORANGE if mm > 0.01 else GREY,
                             alpha=0.6, ec="none"))
ax.set_xlim(-3.3, 3.3); ax.set_ylim(-3.3, 3.3); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
ax.set_title("a vortex's ovals ring by ring: round core, oval skirt\n(each ellipse: the oval at that spot)", fontsize=9)
ax = axs[1]
sel = (np.abs(g1) <= 3.2)
idx = np.where(sel)[0]
for i in idx[::4]:
    ax.plot(fmap[idx, i].real, fmap[idx, i].imag, color=BLUE, lw=0.8)
    ax.plot(fmap[i, idx].real, fmap[i, idx].imag, color=BLUE, lw=0.8)
ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
ax.set_title("the view that makes every oval round (Ahlfors-Bers):\none-to-one, but curved, not one affine map",
             fontsize=9)
fig.savefig("figures/4-oval-straightening.png", bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- 5. the map of conjugacies
rows = [
    ("law (affine)", "a law element at another wall;\nkeeps the slope m", "never (it is the law)",
     "model/view matrix; scene graph\nP M P⁻¹ (re-express in a frame)", BLUE),
    ("perspective", "law with walls anywhere;\nkeeps the cross-ratio", "the wall itself: a projection",
     "projection matrix, divide by w;\nnormals move by the inverse transpose", GREEN),
    ("straightening a flow", "plain addition (k = 0)\nview = the law's log", "at a stop of the flow (the wall)",
     "a parameter that moves at\nconstant speed (arc length)", BLUE),
    ("linearising (Koenigs,\nFatou, Böttcher)", "the law's scaling / addition /\nsquaring near a fixed point",
     "a critical point; the Julia set", "local frame per object;\nthe frame stops at a fold", ORANGE),
    ("smooth / topological\n(Sternberg, Hartman–Grobman)", "linear part, if no resonance;\nonly continuous if "
     "resonant", "resonances; small divisors (Siegel)", "a warp that is smooth vs one\nwith creases", PURPLE),
    ("quasiconformal\n(Beltrami)", "every oval made round", "nothing finite: one view per field",
     "free-form deformation;\ntexture warp", ORANGE),
]
fig, ax = plt.subplots(figsize=(12.5, 6.6))
ax.set_xlim(0, 12.5); ax.set_ylim(0, len(rows) + 1.1); ax.axis("off")
heads = ["kind of view", "turns the map into", "where it stops", "graphics-engine analogue"]
xs0 = [0.1, 2.9, 6.1, 9.0]; ws = [2.6, 3.0, 2.7, 3.4]
for x0, h in zip(xs0, heads):
    ax.text(x0 + 0.05, len(rows) + 0.6, h, weight="bold")
for r, (a1, a2, a3, a4, col) in enumerate(rows):
    y0 = len(rows) - 1 - r + 0.1
    for x0, wd, txt in zip(xs0, ws, (a1, a2, a3, a4)):
        ax.add_patch(FancyBboxPatch((x0, y0), wd, 0.8, boxstyle="round,pad=0.02", fc=col, ec="none", alpha=0.15))
        ax.text(x0 + 0.08, y0 + 0.4, txt, va="center", fontsize=8.5)
fig.suptitle("Conjugacy is changing the view. Each kind, what it buys, where it stops", fontsize=12)
fig.savefig("figures/5-map-of-conjugacies.png", bbox_inches="tight"); plt.close(fig)
print("wrote figures 1-5")
