"""Pictures for the m, b page. Run: python3 figures.py  (needs numpy, matplotlib). Writes figures/*.png."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.makedirs("figures", exist_ok=True)
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
BLUE, ORANGE, GREEN, RED, GREY, PURPLE = "#2a6fdb", "#e8833a", "#2e9e5b", "#c8423b", "#888888", "#7b52ab"

# ---------------- Figure 1: the straight-line picture ----------------
fig, ax = plt.subplots(2, 2, figsize=(11, 9.5))
x = np.linspace(-3, 3, 200)

A = ax[0, 0]
f, g = (2.0, 0.0), (1.0, 1.0)                         # double; add 1
fg = (f[0]*g[0], f[0]*g[1] + f[1]); gf = (g[0]*f[0], g[0]*f[1] + g[1])
A.plot(x, f[0]*x + f[1], color=BLUE, lw=1.5, label="f: y = 2x (double)")
A.plot(x, g[0]*x + g[1], color=ORANGE, lw=1.5, label="g: y = x + 1 (add 1)")
A.plot(x, fg[0]*x + fg[1], color=PURPLE, lw=2.5, label="g then f: y = 2x + 2")
A.plot(x, gf[0]*x + gf[1], color=GREEN, lw=2.5, ls="--", label="f then g: y = 2x + 1")
A.axhline(0, color=GREY, lw=.5); A.axvline(0, color=GREY, lw=.5)
A.set_xlim(-3, 3); A.set_ylim(-4, 6); A.legend(loc="upper left", fontsize=8.5)
A.set_title("A. y = mx + b as a thing you do.\nStack two: (m₁m₂, m₁b₂ + b₁). The order matters.", loc="left")

B = ax[0, 1]
k = 1.0
for av, col in zip([-0.6, -0.3, 0.0, 0.5, 1.0, 2.0], plt.cm.viridis(np.linspace(0.05, 0.9, 6))):
    B.plot(x, (1 + k*av)*x + av, color=col, lw=1.8, label=f"a = {av:+.1f}: y = {1+k*av:.1f}x {'+' if av >= 0 else '−'} {abs(av):.1f}")
B.plot(x, x, color=GREY, lw=.8, ls=":")
B.plot(x, -1/k + 0*x, color=RED, lw=1.4, ls="--", label="a = −1, the wall: y = 0x − 1")
B.plot([-1/k], [-1/k], "o", color=RED, ms=9, zorder=5)
B.annotate("every one passes through (−1/k, −1/k):\nthe wall is the point they all keep", (-1/k, -1/k), (-2.9, 3.2),
           arrowprops=dict(arrowstyle="->", color=RED), color=RED, fontsize=9)
B.axhline(0, color=GREY, lw=.5); B.axvline(0, color=GREY, lw=.5)
B.set_xlim(-3, 3); B.set_ylim(-4, 6); B.legend(loc="lower right", fontsize=7.5)
B.set_title("B. The law's elements at k = 1: slope m = 1 + k·a, intercept b = a.\nThe wall a = −1/k is the flat one, slope 0.", loc="left")

C = ax[1, 0]
bb = np.linspace(-3, 3, 200)
for kv, col in [(0, GREY), (0.5, GREEN), (1, BLUE), (2, PURPLE), (-1, ORANGE)]:
    C.plot(bb, kv*bb + 1, color=col, lw=2, label=f"k = {kv:g}: m = {kv:g}·b + 1")
    if kv != 0:
        C.plot([-1/kv], [0], "o", color=col, ms=7)
C.plot([0, 0], [-3, 4], color=RED, lw=2, label="k → ∞: b = 0 (pure scaling)")
C.plot([0], [1], "*", color="k", ms=15, zorder=6)
C.annotate("identity y = 1x + 0", (0, 1), (0.6, 2.7), arrowprops=dict(arrowstyle="->"), fontsize=9)
C.annotate("walls: where each line crosses m = 0", (-1, 0), (-2.9, -2.4), arrowprops=dict(arrowstyle="->"), fontsize=9)
C.fill_between(bb, -0.04, 0.04, color=RED, alpha=.3)
C.set_xlim(-3, 3); C.set_ylim(-3, 4); C.set_xlabel("intercept b"); C.set_ylabel("slope m")
C.legend(loc="upper left", fontsize=8)
C.set_title("C. Every y = mx + b is a point (b, m). One dial k is one line\nthrough the identity, itself m = k·b + 1.", loc="left")

D = ax[1, 1]
kc = 1.0
ma, mb = 1.2*np.exp(1j*0.5), 0.9*np.exp(1j*1.1)
mab = ma*mb
th = np.linspace(0, 2*np.pi, 300)
for r in (0.5, 1.0, 1.5):
    D.plot(r*np.cos(th), r*np.sin(th), color=GREY, lw=.4)
for mm, col, lab in [(ma, BLUE, "m_a"), (mb, ORANGE, "m_b"), (mab, PURPLE, "m_a·m_b")]:
    D.annotate("", (mm.real, mm.imag), (0, 0), arrowprops=dict(arrowstyle="-|>", color=col, lw=2))
    D.text(mm.real*1.06, mm.imag*1.06, f"{lab}\nr = {abs(mm):.2f}, θ = {np.angle(mm):.2f}", color=col, fontsize=8.5)
D.plot([0], [0], "o", color=RED, ms=10)
D.text(0.05, -0.22, "wall: r = 0,\nno angle", color=RED, fontsize=9)
D.plot([1], [0], "*", color="k", ms=13)
D.text(1.03, -0.15, "identity m = 1", fontsize=8.5)
D.set_aspect("equal"); D.set_xlim(-1.0, 1.9); D.set_ylim(-0.6, 1.9)
D.set_xlabel("Re m"); D.set_ylabel("Im m")
D.set_title("D. The polar view of the slope m = 1 + k·a (a complex):\nradii multiply, angles add.", loc="left")
fig.tight_layout()
fig.savefig("figures/1-mx-plus-b.png", dpi=130)

# ---------------- Figure 2: three angles from eps^2 = s ----------------
fig, ax = plt.subplots(1, 3, figsize=(13, 5.4))
steps = 5
for P, s, title, col in [(ax[0], -1, "s = −1: circular angle (polar).\nComplex numbers. The angle θ adds.", BLUE),
                         (ax[1], 0, "s = 0: a slope (rectilinear, a shear).\nDual numbers. The slope v adds plainly.", GREEN),
                         (ax[2], 1, "s = +1: hyperbolic angle (rapidity).\nSplit-complex numbers. φ adds; |v| < 1.", PURPLE)]:
    t = np.linspace(-2.2, 2.2, 400)
    if s < 0:
        U, V = np.cos(t*1.43), np.sin(t*1.43)
    elif s == 0:
        U, V = np.ones_like(t), t
    else:
        U, V = np.cosh(t), np.sinh(t)
    P.plot(U, V, color=col, lw=2, label="size U² − sV² = 1")
    if s == 0:
        P.plot(-U, V, color=col, lw=2)
    elif s > 0:
        P.plot(-U, V, color=col, lw=2)
        P.plot(t, t, color=RED, lw=1, ls="--"); P.plot(t, -t, color=RED, lw=1, ls="--")
    step = 0.3
    for j in range(steps + 1):
        q = j*step
        u, v = (np.cos(q), np.sin(q)) if s < 0 else ((1.0, q) if s == 0 else (np.cosh(q), np.sinh(q)))
        P.annotate("", (u, v), (0, 0), arrowprops=dict(arrowstyle="-|>", color=col, alpha=.35 + .1*j, lw=1.3))
    if s == 0:
        P.axvline(0, color=RED, lw=2, alpha=.6)
        P.text(0.05, -1.9, "wall: the line U = 0", color=RED, fontsize=9)
    elif s < 0:
        P.plot([0], [0], "o", color=RED, ms=8); P.text(0.07, -0.25, "wall: a point", color=RED, fontsize=9)
    else:
        P.text(-2.1, 1.75, "wall: a light cone", color=RED, fontsize=9)
    P.text(-2.2, -2.15, "each arrow: one more step of 0.3", fontsize=8.5, color=GREY)
    P.set_aspect("equal"); P.set_xlim(-2.3, 2.3); P.set_ylim(-2.3, 2.3)
    P.set_xlabel("U (the 1 + k·a part)"); P.set_ylabel("V (the ε part)")
    P.axhline(0, color=GREY, lw=.4)
    P.set_title(title, loc="left", fontsize=10)
fig.suptitle("Lifts U + Vε with ε² = s. Composing multiplies the sizes and adds the angle; the kind of angle depends on the sign of s.",
             fontsize=10.5, y=0.99)
fig.tight_layout(rect=(0, 0, 1, 0.93))
fig.savefig("figures/2-three-angles.png", dpi=130)
print("wrote figures/1-mx-plus-b.png, figures/2-three-angles.png")
