"""Figure for 4.4.29.32.1.3: one joint zero picks the product; the pair keeps two zeros; a tripling placement escapes."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, ax = plt.subplots(1, 3, figsize=(15, 5))

# 1. product: moving A's zero by size 2 doubles the whole record
a = np.linspace(-2, 2, 201)
A, B = np.meshgrid(a, a)
cs = ax[0].contourf(A, B, A * B, levels=21, cmap="RdBu_r")
ax[0].contour(A, B, A * B, levels=[-2, -1, -0.5, 0.5, 1, 2], colors="k", linewidths=0.6)
for b0 in (0.5, 1.0):
    ax[0].annotate("", xy=(1.6, b0), xytext=(0.8, b0), arrowprops=dict(arrowstyle="->", color="green", lw=2))
ax[0].text(-1.9, -1.9, "record a·b: moving A's zero\nby 2 doubles the whole record", fontsize=10,
           va="bottom", bbox=dict(fc="white", alpha=0.85))
ax[0].set_xlabel("cell A's value a"); ax[0].set_ylabel("cell B's value b")
ax[0].set_title("Product: one joint zero")

# 2. pair: moving A's zero by 2 stretches one entry only
pts = [(0.6, 0.9), (0.9, 0.4), (0.4, 0.5), (-0.5, 0.7), (-0.8, -0.4), (0.5, -0.8)]
for (x, y) in pts:
    ax[1].plot([2 * x, 2 * x], [y, 2 * y], color="0.6", lw=1, zorder=1)
    ax[1].scatter([2 * x], [2 * y], s=70, facecolors="none", edgecolors="tab:blue", zorder=2)
    ax[1].scatter([2 * x], [y], s=40, color="tab:orange", zorder=3)
    ax[1].scatter([x], [y], s=15, color="k", zorder=3)
ax[1].scatter([], [], s=70, facecolors="none", edgecolors="tab:blue", label="one joint zero moved by 2: 2·(a, b)")
ax[1].scatter([], [], s=40, color="tab:orange", label="pair after A's move: (2a, b)")
ax[1].scatter([], [], s=15, color="k", label="before: (a, b)")
ax[1].axhline(0, color="0.8", lw=0.8); ax[1].axvline(0, color="0.8", lw=0.8)
ax[1].set_xlim(-2, 2); ax[1].set_ylim(-2, 2); ax[1].set_aspect("equal")
ax[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.08), fontsize=8, ncol=1)
ax[1].set_title("Side-by-side pair: two zeros, gaps shown")

# 3. complex cells: a placement that triples each turn
t = np.linspace(0, 2 * np.pi, 400)
ax[2].plot(np.cos(t), np.sin(t), color="0.85")
cols = plt.cm.viridis(np.linspace(0, 1, 8, endpoint=False))
for j, c in enumerate(cols):
    th = 2 * np.pi * j / 8
    ax[2].scatter([np.cos(th)], [np.sin(th)], color=c, s=40)
    ax[2].scatter([1.35 * np.cos(3 * th)], [1.35 * np.sin(3 * th)], color=c, s=40, marker="s")
z = 1 + 1j; r3 = abs(z) * (z / abs(z)) ** 3
ax[2].annotate("", xy=(r3.real, r3.imag), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color="tab:red", lw=2))
ax[2].annotate("", xy=(1, -1), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color="tab:purple", lw=2))
ax[2].text(-1.95, 1.55, "ρ(1+i) = −1+i (red)\nρ(1)+ρ(i) = 1−i (purple)", fontsize=10, bbox=dict(fc="white", alpha=0.85))
ax[2].text(-1.95, -1.9, "dots: turns of a cell; squares: where\nρ(z) = |z|(z/|z|)³ puts them", fontsize=9)
ax[2].set_xlim(-2, 2); ax[2].set_ylim(-2, 2); ax[2].set_aspect("equal")
ax[2].set_title("Complex cells: a tripling placement escapes")

fig.suptitle("Does one zero for the pair force the product?", fontsize=14)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig("figures/one_joint_zero.png", dpi=110, bbox_inches="tight")
