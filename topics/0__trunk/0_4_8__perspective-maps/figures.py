"""Figures for 0.4.8, perspective maps and the law. Writes figures/1..5 as PNG."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Ellipse

plt.rcParams.update({"font.size": 10, "figure.dpi": 130})
BLUE, ORANGE, GREEN, GREY, RED, PURPLE = "#2b6cb0", "#dd6b20", "#2f855a", "#718096", "#c53030", "#6b46c1"


def box(ax, x, y, w, h, text, col, fs=9):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02", fc=col, ec="none", alpha=0.18))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs)


# ---------------------------------------------------------------- 1. the ladder
fig, ax = plt.subplots(figsize=(10, 5.6))
ax.set_xlim(0, 10); ax.set_ylim(0, 6.2); ax.axis("off")
ax.text(0.2, 5.9, "The ladder of view changes that close up", fontsize=13, weight="bold")
ax.text(0.3, 5.35, "on the line", fontsize=11, color=GREY)
box(ax, 0.3, 4.2, 2.0, 0.9, "translations\nx + b   (1)\nk = 0", BLUE)
box(ax, 2.6, 4.2, 2.2, 0.9, "the law: affine\nmx + b   (2)\none wall at -1/k", BLUE)
box(ax, 5.1, 4.2, 2.4, 0.9, "perspective (Möbius)\n(ax + b)/(cx + d)   (3)\nwalls anywhere: dial d", GREEN)
box(ax, 7.8, 4.2, 2.0, 0.9, "nothing finite\nabove (Lie)\n[x², x³] = x⁴ ...", RED)
for x0 in (2.3, 4.8, 7.5):
    ax.annotate("", (x0 + 0.3, 4.65), (x0, 4.65), arrowprops=dict(arrowstyle="->", color=GREY))
ax.text(0.3, 3.65, "in the plane", fontsize=11, color=GREY)
box(ax, 0.3, 2.5, 2.0, 0.9, "the law on C\nmz + b   (4 real)\nturn + scale", BLUE)
box(ax, 2.6, 2.5, 2.2, 0.9, "ovals: real affine\nmz + n z̄ + b   (6)\nvortex charts", ORANGE)
box(ax, 5.1, 2.5, 2.4, 0.9, "perspective PGL(3)   (8)\ncamera views,\nhomographies", GREEN)
box(ax, 7.8, 2.5, 2.0, 0.9, "all smooth maps,\narea-keeping maps\n(infinite, Arnold)", RED)
for x0 in (2.3, 4.8, 7.5):
    ax.annotate("", (x0 + 0.3, 2.95), (x0, 2.95), arrowprops=dict(arrowstyle="->", color=GREY))
ax.text(0.3, 1.95, "off the ladder: not view changes at all", fontsize=11, color=GREY)
box(ax, 0.3, 0.6, 4.5, 1.05, "squaring u -> u²  (the law's x ∘ x)\n2-to-1: forgets the side of the wall\n"
    "u -> u² + c: degrees 2, 4, 8 ... never closes", PURPLE)
box(ax, 5.1, 0.6, 4.7, 1.05, "vortex shapes past one oval\n(oval per ring, shift, filaments)\n"
    "perspective adds nothing: area-keeping homography = affine", PURPLE)
fig.savefig("figures/1-the-ladder.png", bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- 2. collineations sharing a centre and an axis
v = np.array([0.0, 2.2, 1.0])          # centre (homogeneous): the point (0, 2.2)
w = np.array([0.0, 1.0, 0.4])          # axis: y = -0.4
kv = w @ v


def apply(Hm, X, Y):
    P = np.stack([X, Y, np.ones_like(X)])
    Q = np.tensordot(Hm, P, axes=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        return Q[0] / Q[2], Q[1] / Q[2]


fig, axs = plt.subplots(1, 4, figsize=(13, 3.6))
lifts = [1.0, 0.6, -1.0, 0.0]
titles = ["lift 1: do nothing", "lift 0.6: pulled toward the axis\n(grey: before)", "lift -1: harmonic homology\n(undoes itself)",
          "lift 0: the wall\ncentral projection onto the axis"]
gx = np.linspace(-1.2, 1.2, 7); gy = np.linspace(-0.2, 0.7, 6); tt = np.linspace(0, 1, 60)
for ax, L, ttl in zip(axs, lifts, titles):
    aa = (L - 1) / kv
    Hm = np.eye(3) + aa * np.outer(v, w)
    for c0 in gx:
        X, Y = np.full_like(tt, c0), -0.2 + 0.9 * tt
        ax.plot(X, Y, color=GREY, lw=0.5, alpha=0.5)
        ax.plot(*apply(Hm, X, Y), color=BLUE, lw=1.0)
    for c0 in gy:
        X, Y = -1.2 + 2.4 * tt, np.full_like(tt, c0)
        ax.plot(X, Y, color=GREY, lw=0.5, alpha=0.5)
        ax.plot(*apply(Hm, X, Y), color=BLUE, lw=1.0)
    if L == 0.0:
        for c0 in gx[::2]:
            for c1 in gy[::2]:
                Xn, Yn = apply(Hm, np.array([c0]), np.array([c1]))
                ax.plot([0, Xn[0]], [2.2, Yn[0]], color=RED, lw=0.4, alpha=0.6)
                ax.plot(Xn, Yn, "o", color=BLUE, ms=3)
    ax.axhline(-0.4, color=ORANGE, lw=2)
    ax.plot(0, 2.2, "o", color=RED)
    ax.set_xlim(-2.4, 2.4); ax.set_ylim(-1.6, 2.6); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(ttl, fontsize=9)
axs[0].text(0.15, 2.3, "centre", color=RED, fontsize=8)
axs[0].text(-2.3, -0.32, "axis", color=ORANGE, fontsize=8)
fig.suptitle("Perspective maps with one centre and one axis compose by the law, k = w·v; the wall is a perspective "
             "drawing", fontsize=11)
fig.savefig("figures/2-centre-and-axis.png", bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- 3. camera stepping toward a slanted wall
nrm = np.array([0.0, -0.45, 1.0]); nrm /= np.linalg.norm(nrm); d0 = 6.0
tdir = np.array([0.0, 0.0, 1.0]); kc = nrm @ tdir
fig, axs = plt.subplots(1, 4, figsize=(13, 3.4))
lift_steps = [1.0, 0.75, 0.5, 0.25]
for ax, Lf in zip(axs, lift_steps):
    s = (1 - Lf) * d0 / kc
    c = s * tdir
    u, vv = np.meshgrid(np.linspace(-4, 4, 9), np.linspace(-3, 3, 7))
    e1 = np.array([1.0, 0, 0]); e2 = np.cross(nrm, e1)
    base = nrm * d0
    for i in range(9):
        P = base + np.outer(u[:, i], e1) + np.outer(vv[:, i], e2)
        Q = P - c; ax.plot(Q[:, 0] / Q[:, 2], Q[:, 1] / Q[:, 2], color=BLUE, lw=0.9)
    for j in range(7):
        P = base + np.outer(u[j], e1) + np.outer(vv[j], e2)
        Q = P - c; ax.plot(Q[:, 0] / Q[:, 2], Q[:, 1] / Q[:, 2], color=BLUE, lw=0.9)
    ax.set_xlim(-1.6, 1.6); ax.set_ylim(-1.2, 1.2); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(f"lift {Lf:.2f}: distance x {Lf:.2f}", fontsize=9)
fig.suptitle("A camera walking at a slanted tiled wall. Each step, as a fraction of the distance left, composes by "
             "the law; lift = distance ratio; the wall is touching the plane", fontsize=10)
fig.savefig("figures/3-camera-steps.png", bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- 4. the sky under the law's maps
def sky(ax, mob, ttl):
    def draw(zeta, col, lw=0.8):
        zz = mob(zeta)
        X = 2 * zz.real / (1 + abs(zz) ** 2); Yv = -2 * zz.imag / (1 + abs(zz) ** 2)
        Z3 = (abs(zz) ** 2 - 1) / (abs(zz) ** 2 + 1)
        vis = Yv <= 0.05
        Xp, Zp = np.where(vis, X, np.nan), np.where(vis, Z3, np.nan)
        ax.plot(Xp, Zp, color=col, lw=lw)
    for th in np.linspace(15, 165, 11):
        r = np.tan(np.radians(th) / 2)
        draw(r * np.exp(1j * np.linspace(0, 2 * np.pi, 300)), BLUE)
    for ph in np.linspace(0, np.pi, 12, endpoint=False):
        rr = np.tan(np.linspace(0.01, np.pi - 0.01, 300) / 2)
        draw(rr * np.exp(1j * ph), GREEN)
        draw(-rr * np.exp(1j * ph), GREEN)
    ax.add_patch(plt.Circle((0, 0), 1, fill=False, color=GREY))
    ax.plot(0, 1, "*", color=RED, ms=12)
    ax.set_xlim(-1.1, 1.1); ax.set_ylim(-1.1, 1.15); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(ttl, fontsize=9)


fig, axs = plt.subplots(1, 3, figsize=(12, 4.2))
sky(axs[0], lambda z: z, "the sky at rest\n(star: the light ray the law keeps)")
sky(axs[1], lambda z: np.exp(1.0) * z, "a boost toward the star: zeta -> e^η zeta\nlift = Doppler factor e^η")
sky(axs[2], lambda z: z + 0.8, "a null rotation: zeta -> zeta + b\n(k = 0, plain addition)")
fig.suptitle("The law's maps on the sky are exactly the Lorentz transformations that keep one light ray; "
             "perspective maps give all of Lorentz", fontsize=10)
fig.savefig("figures/4-the-sky.png", bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- 5. placing squaring and the ovals
fig, axs = plt.subplots(1, 3, figsize=(13, 4))
ax = axs[0]
kk = 1.0
xs = np.linspace(-3, 1, 400)
ax.plot(xs, xs + xs + kk * xs * xs, color=PURPLE)
ax.axvline(-1 / kk, color=ORANGE, lw=2)
for x0 in (-0.4, 0.3):
    xm = -2 / kk - x0
    yv = 2 * x0 + kk * x0 * x0
    ax.plot([x0, xm], [yv, yv], "o--", color=GREY)
ax.text(-0.95, 2.4, "wall", color=ORANGE)
ax.set_title("squaring x ∘ x is 2-to-1:\na point and its mirror through the wall land together", fontsize=9)
ax.set_ylim(-1.5, 3); ax.set_xlabel("x"); ax.set_ylabel("x ∘ x  (k = 1)")

ax = axs[1]
th = np.linspace(0, 2 * np.pi, 200)
circ = np.exp(1j * th)
for lab, X, col, off in [("turn:\ntan addition", np.array([[0, -1], [1, 0]]), BLUE, 0),
                         ("stretch:\nvelocity addition", np.diag([1, -1]), ORANGE, 4.0),
                         ("shear:\nplain addition", np.array([[0, 1], [0, 0]]), GREEN, 8.0)]:
    for aa in (0.0, 0.25, 0.5):
        M = np.eye(2) + aa * X
        P = M @ np.vstack([circ.real, circ.imag])
        ax.plot(P[0] + off, P[1], color=col, lw=1.0, alpha=0.4 + aa)
        e = M @ np.array([1.0, 0.0])
        ax.plot([off, off + e[0]], [0, e[1]], color=col, lw=1.0, alpha=0.4 + aa)
    ax.text(off, -2.1, lab, ha="center", fontsize=8, color=col)
ax.set_aspect("equal"); ax.axis("off"); ax.set_xlim(-1.8, 9.8); ax.set_ylim(-2.6, 1.9)
ax.set_title("oval maps I + aX: every dial composes by the plane law\n(k, d) = (tr X, det X): three kinds", fontsize=9)

ax = axs[2]
steps = np.arange(1, 7)
ax.semilogy(steps, 2.0 ** steps, "o-", color=PURPLE, label="u -> u² + c: degree after n steps")
ax.semilogy(steps, 1 + 0 * steps, "s-", color=BLUE, label="law and perspective: degree stays 1")
ax.set_xlabel("steps"); ax.legend(fontsize=8); ax.set_title("why squaring is off the ladder", fontsize=9)
fig.savefig("figures/5-squaring-and-ovals.png", bbox_inches="tight"); plt.close(fig)
print("wrote figures 1-5")
