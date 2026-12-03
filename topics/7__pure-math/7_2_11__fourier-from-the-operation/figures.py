"""Pictures for page 7.2.11: the Fourier transform from the operation. Run: python3 figures.py (numpy, matplotlib).

f0: the connections map, drawn round the operation's own shape: every element is a line y = m·x + b through the one
    point (−1/k, −1/k); the lift, the log ruler, waves, the convolution rule, the wall as a horizon, the mod-p cousin
    and the k = 0 limit sit round that fan of lines.
f1: the log ruler: equal log-ruler steps on the a line crowd toward the wall -1/k, which is a horizon.
f2: one wave, two views: against a it chirps faster and faster toward the wall; against the log ruler it is a plain wave.
f3: the convolution rule: f, g and their operation-convolution, and the transform of the convolution on top of the
    product of transforms.
f4: the miss kept: a function that doesn't fade at the wall has infinite weight there.
f5: the finite cousin mod 13: the 12 elements off the wall on one cycle, and the quantum transform's phases before
    and after relabelling by the discrete log.
"""
import math
import cmath
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, GREEN, RED, GREY = "#1f6fb4", "#e07b00", "#2e8b57", "#c0392b", "#888888"
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
k = 0.5
wall = -1 / k


def tau(a):
    return np.log1p(k * a) / k


# f1: the log ruler
fig, ax = plt.subplots(2, 1, figsize=(11, 3.6))
ns = np.arange(-8, 5)
pts = (np.exp(k * ns) - 1) / k                     # a whose log-ruler reading is n
ax[0].axvline(wall, color=RED, lw=2)
ax[0].text(wall + 0.05, 0.6, "wall −1/k\n(the horizon)", color=RED, va="center")
for n, a in zip(ns, pts):
    ax[0].plot([a, a], [-0.3, 0.3], color=BLUE)
    if n >= -2 and a < 12:
        ax[0].text(a, -0.75, f"{n}", ha="center", color=BLUE, fontsize=9)
ax[0].set_xlim(-2.4, 12)
ax[0].set_ylim(-1, 1)
ax[0].set_yticks([])
ax[0].set_title("the a line at k = 0.5: ticks one log-ruler step apart crowd toward the wall and spread out away from it")
ax[0].plot([0], [0], "o", color="black")
ax[0].text(0, 0.45, "0", ha="center")
for n in ns:
    ax[1].plot([n, n], [-0.3, 0.3], color=BLUE)
    ax[1].text(n, -0.75, f"{n}", ha="center", color=BLUE, fontsize=9)
ax[1].annotate("", xy=(-9.5, 0), xytext=(-8.4, 0), arrowprops=dict(arrowstyle="->", color=RED))
ax[1].text(-9.6, 0.5, "the wall is out here, infinitely far", color=RED, fontsize=9)
ax[1].set_xlim(-10, 5)
ax[1].set_ylim(-1, 1)
ax[1].set_yticks([])
ax[1].set_title("the same ticks on the log ruler τ = ln(1 + k·a)/k: evenly spaced, and a ∘ₖ b is plain adding")
fig.tight_layout()
fig.savefig("figures/f1-log-ruler.png", dpi=110)
plt.close(fig)

# f2: one wave, two views
fig, ax = plt.subplots(1, 2, figsize=(11, 3.4))
a = np.linspace(wall + 1e-4, 8, 6000)
w = 3.0
ax[0].plot(a, np.cos(w * tau(a)), color=BLUE, lw=1)
ax[0].axvline(wall, color=RED, lw=2)
ax[0].set_xlabel("a")
ax[0].set_title("a wave of the operation, cos(ω·ln(1 + k·a)/k), against a")
t = np.linspace(-8, tau(8.0), 2000)
ax[1].plot(t, np.cos(w * t), color=GREEN, lw=1)
ax[1].set_xlabel("log ruler τ")
ax[1].set_title("the same wave against the log ruler: a plain cosine")
fig.tight_layout()
fig.savefig("figures/f2-one-wave-two-views.png", dpi=110)
plt.close(fig)

# f3: the convolution rule (sampled on a grid on the log ruler, where the convolution is plain)
T = np.linspace(-14, 8, 4096)
dT = T[1] - T[0]
A = (np.exp(k * T) - 1) / k
fade = lambda x: np.maximum(1 + k * x, 0) ** 2
f = fade(A) * np.exp(-(A - 0.3) ** 2)
g = fade(A) * np.exp(-2 * (A + 0.2) ** 2)
# on the log ruler, da/(1+ka) = dtau and the operation is adding, so the operation-convolution is the plain one
c = np.convolve(f, g, mode="full") * dT
Tc = 2 * T[0] + np.arange(len(c)) * dT
keep = Tc < 9
c, Tc = c[keep], Tc[keep]
cA = (np.exp(k * Tc) - 1) / k
fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
ax[0].plot(A, f, color=BLUE, label="f")
ax[0].plot(A, g, color=ORANGE, label="g")
ax[0].plot(cA, c, color=GREEN, label="f ∗ g under the operation")
ax[0].axvline(wall, color=RED, lw=1.5)
ax[0].set_xlim(-2.2, 3.5)
ax[0].set_xlabel("a")
ax[0].legend(frameon=False, loc="upper left")
ax[0].set_title("convolution under the operation is lopsided in a")


def transform(vals, grid, ws):
    return np.array([np.sum(vals * np.exp(-1j * w * grid)) * dT for w in ws])


ws = np.linspace(0, 6, 200)
Fc = transform(c, Tc, ws)
Ff, Fg = transform(f, T, ws), transform(g, T, ws)
ax[1].plot(ws, np.abs(Ff * Fg), color=GREY, lw=6, alpha=0.5, label="|transform f| · |transform g|")
ax[1].plot(ws, np.abs(Fc), color=GREEN, lw=1.5, label="|transform of f ∗ g|")
ax[1].set_xlabel("ω")
ax[1].legend(frameon=False)
ax[1].set_title("its transform is the product of the transforms")
fig.tight_layout()
fig.savefig("figures/f3-convolution-rule.png", dpi=110)
plt.close(fig)

# f4: the miss kept: weight near the wall
eps = np.logspace(-1, -9, 60)
from scipy.integrate import quad
raw = lambda x: math.exp(-(x - 0.3) ** 2)
fd = lambda x: max(1 + k * x, 0) ** 2 * math.exp(-(x - 0.3) ** 2)
mu = lambda x: 1 / (1 + k * x)
import warnings
warnings.filterwarnings("ignore")
gr = [quad(lambda x: raw(x) * mu(x), wall + e, 20, limit=400, points=[wall + 2 * e])[0] for e in eps]
st = [quad(lambda x: fd(x) * mu(x), wall + e, 20, limit=400)[0] for e in eps]
fig, ax = plt.subplots(figsize=(8, 3.6))
ax.plot(np.log(1 / eps), gr, color=RED, label="f doesn't fade at the wall: keeps climbing (first try)")
ax.plot(np.log(1 / eps), st, color=GREEN, label="f fades at the wall: settles (second try)")
ax.set_xlabel("ln(1/ε): how close to the wall the integral reaches")
ax.set_ylabel("weight ∫ f da/(1 + k·a)")
ax.legend(frameon=False)
ax.set_title("the wall is infinitely far on the log ruler, so anything you transform must fade there")
fig.tight_layout()
fig.savefig("figures/f4-horizon-miss.png", dpi=110)
plt.close(fig)

# f5: the finite cousin mod 13
p, gen = 13, 1
N = p - 1
order = [(pow(1 + gen, n, p) - 1) % p for n in range(N)]
log = {a: n for n, a in enumerate(order)}
fig, ax = plt.subplots(1, 3, figsize=(12, 4))
th = [2 * math.pi * n / N for n in range(N)]
ax[0].plot([math.cos(x) for x in th] + [1], [math.sin(x) for x in th] + [0], color=GREY, lw=1)
for n, a in enumerate(order):
    ax[0].plot(math.cos(th[n]), math.sin(th[n]), "o", color=BLUE, ms=16)
    ax[0].text(math.cos(th[n]), math.sin(th[n]), str(a), ha="center", va="center", color="white", fontsize=9)
ax[0].plot(0, 0, "s", color=RED, ms=18)
ax[0].text(0, 0, "12", ha="center", va="center", color="white", fontsize=9)
ax[0].text(0, -0.3, "wall", ha="center", color=RED, fontsize=9)
ax[0].set_aspect("equal")
ax[0].axis("off")
ax[0].set_title("mod 13 at k = 1: each step ∘ 1\nmoves one place round; 12 absorbs all")
U = np.array([[cmath.exp(-2j * math.pi * j * log[a] / N) for a in range(N)] for j in range(N)])
Q = np.array([[cmath.exp(-2j * math.pi * j * n / N) for n in range(N)] for j in range(N)])
ax[1].imshow(np.angle(U), cmap="twilight")
ax[1].set_title("the operation's transform: phases,\ncolumns are a = 0 … 11")
ax[1].set_xlabel("a")
ax[1].set_ylabel("wave")
ax[2].imshow(np.angle(Q), cmap="twilight")
ax[2].set_title("standard quantum Fourier transform:\nthe same columns, reordered by the discrete log")
ax[2].set_xlabel("discrete log of a")
fig.tight_layout()
fig.savefig("figures/f5-finite-cousin-mod13.png", dpi=110)
plt.close(fig)


# f0: the connections map, drawn around the operation's own shape. Every element a is the line y = m·x + b with
# m = 1 + k·a and b = a (page 0.7), and every one of those lines passes through the one point (−1/k, −1/k): the
# operation is the scalings about that point. Its slopes multiply (the lift), the flat line is the wall, and the
# views of the page sit round the fan, each tied to the fan by what it reads off a line.
from matplotlib.patches import FancyArrowPatch

fig = plt.figure(figsize=(13, 9.2))
fig.text(0.5, 0.975, "One operation, seven views: how the Fourier transform hangs off the shape of a ∘ₖ b",
         ha="center", va="top", fontsize=15, weight="bold")
fig.text(0.5, 0.94, "each element a is the line y = m·x + b with slope m = 1 + k·a and intercept b = a; at k = 0.5 they "
         "all turn about one point, (−1/k, −1/k)", ha="center", va="top", fontsize=10.5, color="#444444")

# the centre: the fan of lines
axc = fig.add_axes([0.34, 0.30, 0.32, 0.50])
xs = np.linspace(-6, 4, 2)
cmap = matplotlib.colormaps["viridis"]
els = [-1.9, -1.75, -1.5, -1.0, -0.5, 0.0, 1.0, 2.5, 5.0, 9.0]
for a_ in els:
    m_ = 1 + k * a_
    t = 0.08 + 0.84 * (math.log(m_) / k + 6) / 11
    axc.plot(xs, m_ * xs + a_, color=cmap(min(max(t, 0), 1)), lw=1.6)
axc.plot(xs, 0 * xs + wall, color=RED, lw=3)                        # a = −1/k: slope 0, the wall
axc.plot([wall], [wall], "o", color="black", ms=8, zorder=5)
axc.plot(xs, xs, color="black", lw=2.4)                               # a = 0: y = x, does nothing
axc.text(2.5, 0.5, "a = 0\n(y = x)", fontsize=9, bbox=dict(fc="white", ec="none", pad=1))
axc.text(0.2, -3.0, "the wall a = −1/k:\nthe flat line, slope 0", color=RED, fontsize=9)
axc.text(wall - 0.2, wall + 0.45, "the pivot\n(−1/k, −1/k)", ha="right", fontsize=9)
axc.text(-5.8, 5.0, "steep: big a,\nlog ruler far right", fontsize=8.5, color=cmap(0.62))
axc.text(0.2, -5.4, "nearly flat: a near the wall,\nlog ruler far left", fontsize=8.5, color=cmap(0.1))
axc.set_xlim(-6, 4)
axc.set_ylim(-6, 6)
axc.set_xticks([])
axc.set_yticks([])
axc.set_title("the operation's shape: a fan of lines", fontsize=11)
for s in ["left", "bottom"]:
    axc.spines[s].set_color("#bbbbbb")


def box(x, y, w, h, title, body, colour):
    ax_ = fig.add_axes([x, y, w, h])
    ax_.set_xticks([])
    ax_.set_yticks([])
    for s in ax_.spines.values():
        s.set_visible(True)
        s.set_color(colour)
        s.set_linewidth(1.6)
    ax_.text(0.04, 0.95, title, transform=ax_.transAxes, va="top", fontsize=10.5, weight="bold", color=colour)
    ax_.text(0.04, 0.80, body, transform=ax_.transAxes, va="top", fontsize=8.8, linespacing=1.35)
    return ax_


def link(p, q, label, colour, rad=0.0):
    fig.patches.append(FancyArrowPatch(p, q, transform=fig.transFigure, arrowstyle="-|>", mutation_scale=16,
                                       lw=1.6, color=colour, connectionstyle=f"arc3,rad={rad}"))
    fig.text((p[0] + q[0]) / 2, (p[1] + q[1]) / 2 + 0.012, label, ha="center", fontsize=8.5, color=colour,
             style="italic", bbox=dict(fc="white", ec="none", pad=1))


# 1. the lift (top left)
b1 = box(0.02, 0.62, 0.28, 0.24, "1. the lift (C02, proved)",
         "following one line with another multiplies\nthe slopes: 1 + k·(a ∘ₖ b) = (1 + k·a)(1 + k·b)\n\n"
         "so the operation is multiplication,\nread on the slope m", BLUE)
# 2. the log ruler (top right): tau against a
b2 = box(0.70, 0.62, 0.28, 0.24, "2. the log ruler (log and exp)",
         "τ = ln m / k turns multiplying into adding:\nτ(a ∘ₖ b) = τ(a) + τ(b); exp turns it back", GREEN)
ins = b2.inset_axes([0.12, 0.08, 0.80, 0.42])
aa = np.linspace(wall + 1e-3, 8, 400)
ins.plot(aa, tau(aa), color=GREEN)
ins.axvline(wall, color=RED, lw=1.5)
ins.set_xticks([])
ins.set_yticks([])
ins.set_ylim(-8, 5)
ins.text(wall + 0.25, -7, "τ → −∞", color=RED, fontsize=8)
# 3. waves and the transform (right middle)
b3 = box(0.70, 0.33, 0.28, 0.24, "3. waves → Fourier / Mellin",
         "χ(a) = m^(iω/k) = e^(iω·τ): a plain wave on the\nlog ruler, a chirp on a (wave_op, proved)", ORANGE)
ins = b3.inset_axes([0.06, 0.06, 0.88, 0.42])
aa = np.linspace(wall + 2e-3, 6, 3000)
ins.plot(aa, np.cos(3 * tau(aa)), color=ORANGE, lw=0.8)
ins.axvline(wall, color=RED, lw=1.5)
ins.set_xticks([])
ins.set_yticks([])
# 4. the convolution rule (bottom right)
b4 = box(0.70, 0.04, 0.28, 0.24, "4. convolution → product (proved)",
         "combine two shapes point by point with ∘ₖ:\nthe transform of the result is the product\nof the "
         "two transforms (transform_conv)\n\nweighted by da/(1 + k·a), which every\nline keeps (weight_kept)", ORANGE)
# 5. the finite cousin (bottom left): the mod-13 cycle
b5 = box(0.02, 0.04, 0.28, 0.24, "5. mod a prime: the quantum version",
         "k = 1 mod 13: the twelve\nelements off the wall go\nround one cycle; the wall\n12 sits outside\n"
         "the transform is the quantum\nFourier transform, reordered\nby the discrete log", "#7d3c98")
ins = b5.inset_axes([0.60, 0.26, 0.38, 0.58])
cyc = [0, 1, 3, 7, 2, 5, 11, 10, 8, 4, 9, 6]
for i, e in enumerate(cyc):
    th = math.pi / 2 - 2 * math.pi * i / 12
    ins.plot(math.cos(th), math.sin(th), "o", color="#7d3c98", ms=4)
    ins.text(1.32 * math.cos(th), 1.32 * math.sin(th), str(e), ha="center", va="center", fontsize=6.5)
ins.plot(0, 0, "s", color=RED, ms=5)
ins.text(0, -0.35, "12", ha="center", fontsize=6.5, color=RED)
ins.set_xlim(-1.6, 1.6)
ins.set_ylim(-1.6, 1.6)
ins.set_aspect("equal")
ins.axis("off")
b5.text(0.97, 0.03, "amplitudes: partly\nborrowed (axioms 6, 7)", transform=b5.transAxes, fontsize=7.6,
        va="bottom", ha="right", color=GREY)
# 6. the wall as a horizon (left middle)
b6 = box(0.02, 0.33, 0.28, 0.24, "6. the wall is a horizon",
         "the flat line (slope 0) swallows everything;\non the log ruler it is infinitely far away\n\n"
         "a shape that doesn't fade there has\ninfinite weight: the first try missed\nby 10% here (kept as F6)", RED)
# 7. k → 0 (bottom centre)
b7 = box(0.36, 0.04, 0.28, 0.17, "7. turn the dial to k = 0",
         "the pivot runs off to infinity, every slope is 1,\nthe lines are shifts, τ = a, and the transform\n"
         "is the ordinary Fourier transform", GREY)

link((0.30, 0.74), (0.40, 0.70), "read the slope", BLUE)
link((0.62, 0.70), (0.70, 0.74), "take the log", GREEN)
link((0.84, 0.62), (0.84, 0.57), "waves on τ", ORANGE)
link((0.84, 0.33), (0.84, 0.28), "integrate", ORANGE)
link((0.37, 0.40), (0.30, 0.45), "slope 0", RED)
link((0.38, 0.33), (0.25, 0.28), "count mod p", "#7d3c98")
link((0.50, 0.30), (0.50, 0.21), "k → 0", GREY)
fig.savefig("figures/f0-connections-map.png", dpi=110)
plt.close(fig)
print("wrote 6 figures")
