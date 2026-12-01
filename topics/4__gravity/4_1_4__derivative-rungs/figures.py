"""Figures for 4.1.4 (derivative rungs under a boost). Writes figures/*.png."""
import numpy as np, sympy as sp, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from rungs import D, B, a, lab_rungs, boost

plt.rcParams.update({"font.size": 10})

# ---------- Fig 1: one worldline, two frames ----------
tau = np.linspace(0, 6, 3001); dt = tau[1] - tau[0]
alpha = 0.6 + 0.4 * np.sin(1.3 * tau)                 # proper acceleration (not constant, so jerk is not 0)
theta = np.concatenate([[0], np.cumsum((alpha[1:] + alpha[:-1]) / 2) * dt]) - 1.2
def frame(phi):
    th = theta + phi
    t = np.concatenate([[0], np.cumsum(np.cosh(th[1:]) * dt)]); x = np.concatenate([[0], np.cumsum(np.sinh(th[1:]) * dt)])
    u = np.tanh(th); acc = np.gradient(u, t); jerk = np.gradient(acc, t)
    return t, x, acc, jerk
f0, f1 = frame(0.0), frame(0.8)
fig, ax = plt.subplots(1, 4, figsize=(15, 3.6))
ax[0].plot(f0[1], f0[0], label="lab frame"); ax[0].plot(f1[1], f1[0], label="boosted frame (v = 0.66c)")
ax[0].set_xlabel("x"); ax[0].set_ylabel("t"); ax[0].set_title("A. One worldline, seen from two frames"); ax[0].legend(fontsize=8)
ax[1].plot(tau, alpha, lw=3, alpha=.5, label="lab frame"); ax[1].plot(tau, alpha, "--", label="boosted frame")
ax[1].set_xlabel("proper time τ"); ax[1].set_title("B. Proper acceleration dθ/dτ:\nthe same curve in both frames"); ax[1].legend(fontsize=8)
s = slice(20, -20)
ax[2].plot(f0[0][s], f0[2][s], label="lab frame"); ax[2].plot(f1[0][s], f1[2][s], label="boosted frame")
ax[2].set_xlabel("own frame's time t"); ax[2].set_title("C. Lab acceleration d²x/dt²:\nmultiplied by w³, so it differs"); ax[2].legend(fontsize=8)
ax[3].plot(f0[0][s], f0[3][s], label="lab frame"); ax[3].plot(f1[0][s], f1[3][s], label="boosted frame")
ax[3].set_xlabel("own frame's time t"); ax[3].set_title("D. Lab jerk d³x/dt³:\nmultiplied by w⁴ and shifted"); ax[3].legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/1-one-worldline-two-frames.png", dpi=140); plt.close(fig)

# ---------- Fig 2: every rung's multiplier is a power of one stretch ----------
v = np.linspace(0, 0.98, 400); w = np.sqrt(1 - v**2)                  # body at rest in the lab: w = 1/gamma_v
fig, ax = plt.subplots(figsize=(6.4, 4.2))
names = ["velocity", "acceleration", "jerk", "snap", "crackle"]
for n in range(1, 6):
    ax.plot(v, w**(n + 1), label=f"rung {n} ({names[n-1]}): w^{n+1}")
ax.set_xlabel("boost speed v / c  (body at rest in the lab, so w = 1/γ)"); ax.set_ylabel("slope of the rung's map y ↦ m·y + b")
ax.set_title("Each rung's slope is the same stretch w = dt/dt′,\nraised one power higher per rung (exponents add, no tower)")
ax.legend(fontsize=8); fig.tight_layout(); fig.savefig("figures/2-slopes-are-powers-of-one-stretch.png", dpi=140); plt.close(fig)

# ---------- Fig 3: the hunch vs what a boost does ----------
fig, ax = plt.subplots(figsize=(11, 5.2)); ax.axis("off"); ax.set_xlim(0, 11); ax.set_ylim(0, 6)
cols = [(0.3, "The hunch", ["add", "multiply", "power", "tetration"]),
        (3.9, "Lab time t (what a boost does)", ["add  (rapidity; the law at k = 1)", "multiply by w³", "w⁴·y + shift  (y = mx + b)", "w⁵·y + shift  (y = mx + b)"]),
        (7.6, "Proper time τ", ["add  (rapidity)", "nothing (invariant)", "nothing (invariant)", "nothing (invariant)"])]
rows = ["rung 1: velocity", "rung 2: acceleration", "rung 3: jerk", "rung 4: snap"]
ax.add_patch(plt.Rectangle((0.2, 3.35), 10.6, 2.0, color="#dff0d8", zorder=0))
ax.text(5.5, 0.35, "green band: the ladder's associative rungs (1 and 2), where a group's composition can live", ha="center", fontsize=9, color="#3c763d")
ax.plot([0.2, 10.8], [3.3, 3.3], color="#a94442", lw=2.5)
ax.text(5.5, 3.08, "the wall a group can't cross: from rung 3 up the ladder isn't associative (lad_assoc_iff, no_high_rung)",
        ha="center", va="top", fontsize=8.5, color="#a94442")
for x0, title, items in cols:
    ax.text(x0 + 1.55, 5.75, title, ha="center", fontsize=11, weight="bold")
    for i, it in enumerate(items):
        y = 4.85 - i * 1.0 - (0.45 if i >= 2 else 0)
        bad = (x0 < 1 and i >= 2)
        ax.add_patch(FancyBboxPatch((x0, y - 0.32), 3.1, 0.64, boxstyle="round,pad=0.05",
                                    fc="#f2dede" if bad else "white", ec="#888"))
        ax.text(x0 + 1.55, y, it + ("  ✗" if bad else ""), ha="center", va="center", fontsize=9)
for i, r in enumerate(rows):
    y = 4.85 - i * 1.0 - (0.45 if i >= 2 else 0)
    ax.text(0.25, y + 0.42, r, fontsize=7.5, color="#555")
fig.tight_layout(); fig.savefig("figures/3-hunch-vs-boost.png", dpi=140); plt.close(fig)

# ---------- Fig 4: the whole jet transforms by one triangular map ----------
N = 5; U = lab_rungs(N); Ub = [boost(e, B) for e in U]
z = [D] + list(a[:N - 1])
Jl = sp.Matrix([[sp.diff(e, zz) for zz in z] for e in U]); Jb = sp.Matrix([[sp.diff(e, zz) for zz in z] for e in Ub])
pt = {D: sp.Rational(3, 2), B: 2, a[0]: sp.Rational(7, 10), a[1]: sp.Rational(-3, 10), a[2]: sp.Rational(1, 2), a[3]: sp.Rational(1, 5), a[4]: 0}
J = np.array((Jb.subs(pt) * Jl.subs(pt).inv()).evalf(), dtype=float)
fig, ax = plt.subplots(figsize=(5.6, 4.8))
M = np.where(np.abs(J) > 1e-12, np.log10(np.abs(J) + 1e-300), np.nan)
im = ax.imshow(M, cmap="viridis"); fig.colorbar(im, label="log₁₀ |∂y′ₙ/∂yₘ|  (blank = exactly 0)")
lab = ["velocity", "accel.", "jerk", "snap", "crackle"]
ax.set_xticks(range(N)); ax.set_xticklabels(lab, rotation=30); ax.set_yticks(range(N)); ax.set_yticklabels([l + "′" for l in lab])
for n in range(N):
    ax.text(n, n, f"w^{n+2}", ha="center", va="center", color="w", fontsize=9, weight="bold")
ax.set_title("The boost on the whole jet: one triangular map.\nDiagonal: powers of w. Below: lower rungs feed upward.", fontsize=10)
fig.tight_layout(); fig.savefig("figures/4-jet-is-triangular.png", dpi=140); plt.close(fig)
print("wrote 4 figures")
