"""DRAFT figure for one-equation/sign (Nov 28, 2026)."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
GREEN, BLUE, MAG, ORANGE, GREY = "#2e8b57", "#1f6fd1", "#c2185b", "#e67e22", "#888888"
fig = plt.figure(figsize=(16, 5.8))
fig.suptitle("DRAFT  sg1 · The sign of k and the sign of E are one fact: only the sign of k·E counts", fontsize=14)

# A: 2x2 grid of sign combos
ax = fig.add_subplot(1, 3, 1); ax.axis("off"); ax.set_xlim(0, 2); ax.set_ylim(0, 2.25)
cells = {(0, 1): ("k > 0,  E ≥ 0", "settles: falls into −1/k\n(ground state, overlap 0.9999999)", GREEN),
         (1, 1): ("k < 0,  E ≥ 0", "blows up (gain 10¹³⁷)", ORANGE),
         (0, 0): ("k > 0,  E ≤ 0", "blows up (gain 10¹³⁷)", ORANGE),
         (1, 0): ("k < 0,  E ≤ 0", "settles: the SAME chain as\ntop left, steps flipped (S1)", GREEN)}
for (cx, cy), (h, txt, col) in cells.items():
    ax.add_patch(plt.Rectangle((cx + 0.04, cy + 0.04), 0.92, 0.92, fc=col, alpha=0.2, ec=col, lw=2))
    ax.text(cx + 0.5, cy + 0.7, h, ha="center", fontsize=12, weight="bold")
    ax.text(cx + 0.5, cy + 0.35, txt, ha="center", fontsize=9.5)
ax.text(1, 2.12, "A · Imaginary-time chain on levels bounded below (S2)", ha="center", fontsize=11)

# B: gain vs tau for bounded and two-sided spectra
ax = fig.add_subplot(1, 3, 2)
tau = np.linspace(0, 3, 300)
for E, col, ls, lab in [(0.5, GREEN, "-", "lowest level, k·E > 0"), (5.5, GREEN, "--", "higher level, k·E > 0"),
                        (-0.5, ORANGE, "-", "a level with k·E < 0"), (-5.5, ORANGE, "--", "deeper level, k·E < 0")]:
    ax.semilogy(tau, np.exp(-E*tau), color=col, ls=ls, lw=2, label=lab)
ax.set_ylim(1e-7, 1e7); ax.set_xlabel("imaginary time τ"); ax.set_ylabel("size of each level's part")
ax.set_title("B · Why levels must stop on one side (S3)\nboth sides present → something always explodes", fontsize=11)
ax.legend(fontsize=8.5, loc="lower left")

# C: helix two ways
ax = fig.add_subplot(1, 3, 3, projection="3d")
t = np.linspace(0, 2, 500)
for sgn, col, lab in [(+1, MAG, "E > 0, forward in time"), (-1, BLUE, "E < 0  =  E > 0 run backward")]:
    L = np.exp(-1j*sgn*2*np.pi*t)
    ax.plot(t, L.real + (0 if sgn > 0 else 0), L.imag, color=col, lw=2, label=lab, alpha=0.9 if sgn > 0 else 0.6,
            ls="-" if sgn > 0 else "--")
ax.plot(t, 0*t, 0*t, color=GREEN, lw=3, ls=":", label="axis −1/k")
ax.set_xlabel("time"); ax.set_ylabel("Re lift"); ax.set_zlabel("Im lift")
ax.set_title("C · The helix winds one way or the other (S5)\nnegative energy = the same helix run backward", fontsize=11)
ax.legend(fontsize=8, loc="upper left")
fig.text(0.5, 0.01, "Green = settles (an arrow) · Orange = blows up · Magenta/blue = the law's helix · flipping k, E or t two at a time changes nothing",
         ha="center", fontsize=10)
fig.tight_layout(rect=[0, 0.03, 1, 0.93])
fig.savefig("figures/sg1_one_sign.png", dpi=130)
print("ok")
