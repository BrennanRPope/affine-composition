"""Figure for 4.4.29.15, drawn from results.json and figure_data.json (run checks.py first)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = json.load(open("results.json")); S = json.load(open("figure_data.json"))
INK, MUTED = "#222222", "#6b6b6b"
C = ["#c2553a", "#2f6db5", "#3d8a6b", "#b98a2e"]
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "text.color": INK, "axes.labelcolor": INK})
fig, axs = plt.subplots(1, 4, figsize=(20, 4.7), gridspec_kw={"width_ratios": [1, 1.15, 0.9, 0.9]})
def tidy(ax): ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
h, N = 0.5, 61; ext = [-(N - 1) / 2 * h, (N - 1) / 2 * h] * 2

ax = axs[0]
r = S["links"]["compact (Wilson)"]; t = [x["t"] for x in r]
ax.plot(t, [x["r_half"] for x in r], "o-", color=C[0], label="radius holding half the flux")
ax.axhline(r[0]["r_half"], color=MUTED, ls=":", lw=0.9); ax.text(t[-1], r[0]["r_half"] + 0.4, "a tangle's size", ha="right", fontsize=8.5, color=MUTED)
ax.axhline(15, color=MUTED, ls="--", lw=0.9); ax.text(t[-1], 14.2, "edge of the box", ha="right", fontsize=8.5, color=MUTED)
ax.set_xlabel("relaxing steps"); ax.set_ylabel("radius"); ax.set_ylim(0, 16); tidy(ax)
ax.set_title("(a) Coils on the links only: one whole turn of\nflux just spreads out; nothing holds a tangle", fontsize=9.5, loc="left")

ax = axs[1]
size = S["size"]; names = list(size); x = np.arange(len(names))
for j, (Rs, col) in enumerate([("1.2", C[1]), ("3.0", C[3])]):
    v = [size[n][Rs]["spread"] for n in names]
    ax.bar(x + (j - 0.5) * 0.36, v, 0.34, color=col, label=f"started {'close' if Rs == '1.2' else 'far'} (R = {Rs})")
    for xi, vi, n in zip(x, v, names):
        if vi == 0: ax.text(xi + (j - 0.5) * 0.36, 0.15, "merged\ninto one", ha="center", fontsize=7.5)
ax.set_xticks(x); ax.set_xticklabels([n.replace("one width, ", "equal stiffness\n").replace("rope (8, 1/4)", "rope: stiff 8,\nstretchy 1/4") for n in names], fontsize=8.5)
ax.set_ylabel("largest distance between the three tangles"); ax.legend(frameon=False, fontsize=8.5, loc="upper right"); ax.set_ylim(0, 8); tidy(ax)
ax.set_title("(b) Only two different stiffnesses give the electron\na size of its own: same size from either start", fontsize=9.5, loc="left")

ax = axs[2]
rp = np.array(S["rope_psi"])
im = ax.imshow(rp[1].T, origin="lower", extent=ext, cmap="Blues_r", vmin=0, vmax=1)
ax.contour(np.linspace(ext[0], ext[1], N), np.linspace(ext[0], ext[1], N), rp[0].T, levels=[0.5], colors=[C[0]], linewidths=1.4)
ax.set_xlim(-6, 6); ax.set_ylim(-6, 6); ax.set_xticks([]); ax.set_yticks([])
ax.set_title("(c) Shared arms: the stretchy coil (dark) makes one\ndip for all three; the stiff cores (red) stay apart", fontsize=9.5, loc="left")

ax = axs[3]
an = np.array(S["aniso_psi"])
ax.imshow(an.T, origin="lower", extent=ext, cmap="Blues_r", vmin=0, vmax=1)
ax.set_xlim(-6, 6); ax.set_ylim(-6, 6); ax.set_xticks([]); ax.set_yticks([])
q = R["C4 stiff one way and stretchy the other splits the three colour slots 1 + 2 and stretches each tangle"]["anisotropic"]["quark_slots"]
ax.text(-5.7, -5.6, f"odd strand in each of the three slots:\nextra energy {q[0]:.2f}, {q[1]:.2f}, {q[2]:.2f}", fontsize=8.5, color=INK,
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.85))
ax.set_title("(d) Stiff one way, stretchy the other: the tangle\nstretches, and three colours split into 1 + 2", fontsize=9.5, loc="left")
fig.tight_layout(); fig.savefig("figures/rl1_rope_from_law.png", dpi=150, bbox_inches="tight"); plt.close(fig)
print("figure written")
