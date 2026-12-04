"""Figure: move the zero, then turn, versus turn, then move the zero."""
import cmath
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
th = np.linspace(0, 2 * np.pi, 13)[:-1]
pts = np.concatenate([0.6 * np.exp(1j * th), 1.1 * np.exp(1j * (th + 0.26))])
c = 1.25 * cmath.exp(0.5j)          # where the zero moves to (a value: a turn and a size)
t = 1.1 * cmath.exp(0.9j)           # the fixed value a turn multiplies by
g = 0.9


def panel(ax, T, title, note, moves):
    for (cc, lab, col) in moves:
        a = np.array([T(cc * z) for z in pts])
        b = np.array([cc * T(z) for z in pts])
        ax.scatter(a.real, a.imag, s=60, facecolors="none", edgecolors=col, linewidths=1.6,
                   label=f"move zero by {lab}, then turn")
        ax.scatter(b.real, b.imag, s=14, color=col, label=f"turn, then move zero by {lab}")
        for p, q in zip(a, b):
            if abs(p - q) > 1e-3:
                ax.plot([p.real, q.real], [p.imag, q.imag], color=col, lw=0.8, alpha=0.7)
    ax.axhline(0, color="#bbb", lw=0.6)
    ax.axvline(0, color="#bbb", lw=0.6)
    ax.set_aspect("equal")
    ax.set_xlim(-3.2, 3.2)
    ax.set_ylim(-3.2, 3.2)
    ax.set_title(title, fontsize=11)
    ax.text(0.02, 0.02, note, transform=ax.transAxes, fontsize=9, va="bottom")
    ax.legend(fontsize=7, loc="upper right")
    ax.set_xticks([])
    ax.set_yticks([])


fig, axs = plt.subplots(1, 3, figsize=(15, 5.4))
panel(axs[0], lambda z: t * z, "Multiply by a fixed value t", "rings and dots coincide:\nthe zero doesn't matter",
      [(c, "c", "#2a62c9")])
panel(axs[1], lambda z: z ** 3, "Cube (built by the operation)", "lines show the gap:\nthe cube knows where zero is",
      [(c, "c", "#cf4329")])
panel(axs[2], lambda z: z * cmath.exp(1j * g * abs(z) ** 2), "Size-dependent turn z·e^{i g|z|²}",
      "a pure phase move (green) passes;\na move with a size (amber) fails",
      [(cmath.exp(0.5j), "a phase", "#2e8b62"), (1.6 + 0j, "a size", "#b9770e")])
fig.suptitle("A turn that can't tell where a cell's zero sits is a multiplication", fontsize=13)
fig.tight_layout(rect=[0, 0, 1, 0.94])
os.makedirs(os.path.join(here, "figures"), exist_ok=True)
fig.savefig(os.path.join(here, "figures", "no_shared_zero.png"), dpi=130)
print("wrote figures/no_shared_zero.png")
