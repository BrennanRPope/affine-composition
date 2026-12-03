"""Pictures for page 7.2.11: the Fourier transform from the operation. Run: python3 figures.py (numpy, matplotlib).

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
print("wrote 5 figures")
