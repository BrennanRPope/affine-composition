#!/usr/bin/env python3
"""Pictures for 0.4.4.1 (our own drawings, matplotlib only)."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# 1. The selection rule: the move u^2 = p u + q, coloured by Delta = p^2 + 4q.
p = np.linspace(-3, 3, 400); q = np.linspace(-3, 3, 400)
P, Q = np.meshgrid(p, q); D = P**2 + 4*Q
fig, ax = plt.subplots(figsize=(6.2, 5))
ax.contourf(P, Q, np.sign(D), levels=[-1.5, 0, 1.5], colors=["#cfe3f7", "#f7dcc4"])
ax.plot(p, -p**2/4, color="#333", lw=2)
ax.text(0, -2.2, "complex\n(Δ < 0: clocks, waves)", ha="center", fontsize=11)
ax.text(0, 1.6, "split\n(Δ > 0: speed, the light wall)", ha="center", fontsize=11)
ax.annotate("dual on the curve Δ = 0\n(rates, jets)", xy=(1.6, -0.64), xytext=(1.0, -1.35),
            fontsize=10, arrowprops=dict(arrowstyle="->"))
for (pp, qq, lab) in [(0, -1, "i² = −1"), (0, 0, "ε² = 0"), (0, 1, "j² = +1")]:
    ax.plot(pp, qq, "ko"); ax.text(pp+0.1, qq+0.12, lab, fontsize=10)
ax.set_xlabel("p"); ax.set_ylabel("q")
ax.set_title("A move u with u² = p·u + q picks its number system")
fig.tight_layout(); fig.savefig("figures/selection_rule.png", dpi=130); plt.close(fig)

# 2. One home, many slices: the four-part join and what sits in it.
fig, ax = plt.subplots(figsize=(7, 5.4)); ax.axis("off")
ax.add_patch(plt.Circle((0, 0), 1.0, color="#e9e2f5"))
ax.text(0, 0.12, "the four-part join", ha="center", fontsize=12, weight="bold")
ax.text(0, -0.18, "s1, s2, s3, mass turn\n(real 4×4 matrices, Cl(3,1))", ha="center", fontsize=9)
slices = [("reals", "readouts"), ("complex", "mass turn"), ("split", "a speed flip"),
          ("dual", "light ray s1 + mt"), ("quaternions", "s3s2, s1s3, s2s1"),
          ("Grassmann", "two anticommuting rays")]
for i, (n, how) in enumerate(slices):
    t = np.pi/2 - i*2*np.pi/len(slices)
    x, y = 2.1*np.cos(t), 1.75*np.sin(t)
    ax.annotate("", xy=(0.95*np.cos(t), 0.95*np.sin(t)), xytext=(x*0.8, y*0.8),
                arrowprops=dict(arrowstyle="-", color="#888"))
    ax.text(x, y, n + "\n" + how, ha="center", va="center", fontsize=9.5,
            bbox=dict(boxstyle="round", fc="white", ec="#888"))
ax.text(2.45, -1.85, "octonions: no grouped\nhome holds them (Lean)", ha="center", fontsize=9.5,
        color="#a33", bbox=dict(boxstyle="round", fc="#fbe9e9", ec="#a33"))
ax.set_xlim(-3.1, 3.4); ax.set_ylim(-2.4, 2.3); ax.set_aspect("equal")
ax.set_title("Switching number systems = looking along a different move in one home")
fig.tight_layout(); fig.savefig("figures/one_home.png", dpi=130); plt.close(fig)
print("wrote figures/selection_rule.png, figures/one_home.png")
