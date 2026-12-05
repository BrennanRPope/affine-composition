"""Third figure for 4.4.29.32.1.3: every reading of a pair is a mix of the four products; one-turn products lose pairs."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, ax = plt.subplots(1, 2, figsize=(13, 4.8), gridspec_kw={"width_ratios": [1, 1.3]})
M = np.array([[1, 0, 0, -1], [0, 1, 1, 0], [1, 0, 0, 1], [0, -1, 1, 0]])
im = ax[0].imshow(M, cmap="RdBu_r", vmin=-1.5, vmax=1.5)
for i in range(4):
    for j in range(4):
        ax[0].text(j, i, f"{M[i, j]:+d}" if M[i, j] else "0", ha="center", va="center", fontsize=12)
ax[0].set_xticks(range(4), ["x₁y₁", "x₁y₂", "x₂y₁", "x₂y₂"])
ax[0].set_yticks(range(4), ["a·b, real", "a·b, turn", "a·b̄, real", "a·b̄, turn"])
ax[0].set_title("One-turn products are mixes of the four")

pairs = [("(i, −i)", 1j, -1j), ("(1, 1)", 1, 1), ("(i, i)", 1j, 1j)]
w = 0.25
labels = ["x₁y₁", "x₁y₂", "x₂y₁", "x₂y₂", "a·b real", "a·b̄ real"]
for k, (name, a, b) in enumerate(pairs):
    A = complex(a); B = complex(b)
    vals = [A.real * B.real, A.real * B.imag, A.imag * B.real, A.imag * B.imag, (A * B).real, (A * B.conjugate()).real]
    ax[1].bar(np.arange(6) + (k - 1) * w, vals, w, label=name)
ax[1].axvline(3.5, color="0.5", lw=1, ls="--")
ax[1].set_xticks(range(6), labels)
ax[1].axhline(0, color="0.7", lw=0.8)
ax[1].text(0.2, 1.15, "the four tell all three apart", fontsize=10)
ax[1].text(3.7, 1.15, "a·b: (i, −i) = (1, 1)\na·b̄: (i, i) = (1, 1)", fontsize=10)
ax[1].set_ylim(-1.3, 1.6)
ax[1].legend(loc="lower left", fontsize=9)
ax[1].set_title("Three pairs read by the four and by one-turn products")
fig.suptitle("Records with more parts: the four products keep what every reading can tell", fontsize=13)
fig.tight_layout(rect=[0, 0, 1, 0.93])
fig.savefig("figures/records.png", dpi=110, bbox_inches="tight")
