"""Pictures for page 4.4.25 (one cell of the log as a unit). Writes figures/cu1 to cu5."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle
import cellunit as cu

plt.rcParams.update({"font.size": 10, "figure.dpi": 130})
rng = np.random.default_rng(7)

# cu1: the 1+1 log carries a one-cell spike and a broad bump unchanged
N, T, k = 80, 60, 1.0
i = np.arange(N)
f = 1 + 0.8 * (i == 20) + 0.5 * np.exp(-((i - 50) / 6.0) ** 2)
g = np.ones(N) + 0.6 * np.exp(-((i - 30) / 3.0) ** 2)
lift = lambda t: f[(i - t) % N] * g[(i + t) % N]
rows = cu.write_log_1d(k, (lift(0) - 1) / k, (lift(1) - 1) / k, T)
fig, ax = plt.subplots(figsize=(7, 4.2))
ax.imshow(np.log(1 + k * rows), origin="lower", aspect="auto", cmap="magma", extent=[-0.5, N - 0.5, -0.5, T + 0.5])
ax.set_xlabel("cell i"); ax.set_ylabel("tick t")
ax.set_title("The self-writing log (law and undo, k = 1): a spike one cell wide and a broad bump\n"
             "both move at one cell per tick and never change shape; no wave can see the cell")
fig.tight_layout(); fig.savefig("figures/cu1-no-wave-sees-the-cell.png"); plt.close(fig)

# cu2: one cell is a patch of spacetime; a boost squashes it and keeps its area
fig, ax = plt.subplots(figsize=(7, 5))
colors = ["#1f77b4", "#2ca02c", "#d62728"]
for eta, col in zip([0, 0.7, 1.4], colors):
    a, b = 2 * np.exp(eta), 2 * np.exp(-eta)
    # corners in null coords (u, v) from the lower tip, then to (t, x) with t = (u+v)/2, x = (u-v)/2, centred
    uv = np.array([[0, 0], [a, 0], [a, b], [0, b]])
    tx = np.c_[(uv[:, 0] + uv[:, 1]) / 2, (uv[:, 0] - uv[:, 1]) / 2]
    tx -= tx.mean(axis=0)
    ax.add_patch(Polygon(tx[:, ::-1], closed=True, fill=False, lw=2, ec=col,
                         label=f"rapidity {eta}: area {a * b / 2:.0f}, width {min(a, b):.2f}, height {(a + b) / 2:.2f}"))
s = np.linspace(-4, 4, 2)
ax.plot(s, s, ":", c="grey"); ax.plot(s, -s, ":", c="grey")
ax.set_xlim(-3.2, 3.2); ax.set_ylim(-2.6, 2.6); ax.set_aspect("equal")
ax.set_xlabel("space (cells)"); ax.set_ylabel("time (ticks)")
ax.set_title("One cell is a small patch of spacetime (a causal diamond).\nSeen while moving, it is squashed along the light lines; its area stays 2")
ax.legend(loc="lower left", fontsize=8)
fig.tight_layout(); fig.savefig("figures/cu2-cell-is-a-patch.png"); plt.close(fig)

# cu3: counting cells measures area in every frame; a grid's scatter grows with the boost
tau, n = 40, 3000
etas = np.linspace(0, 5, 51)
mean_g, sd_g, sd_p = [], [], []
for e in etas:
    U, V = tau * np.exp(e), tau * np.exp(-e)
    ou, ov = rng.uniform(0, 2, n), rng.uniform(0, 2, n)
    c = (np.floor((ou + U) / 2) - np.floor(ou / 2)) * (np.floor((ov + V) / 2) - np.floor(ov / 2))
    mean_g.append(c.mean() / (tau * tau / 4)); sd_g.append(c.std() / (tau * tau / 4))
    p = rng.poisson(tau * tau / 4, n)
    sd_p.append(p.std() / p.mean())
fig, ax = plt.subplots(figsize=(7, 4.2))
ax.plot(etas, mean_g, c="k", label="grid: mean count / spacetime area")
ax.plot(etas, sd_g, c="#d62728", label="grid: scatter of the count")
ax.plot(etas, sd_p, c="#1f77b4", label="random events (causal sets): scatter")
ax.axvline(np.log(tau / 2), ls=":", c="grey"); ax.text(np.log(tau / 2) + 0.05, 1.6, "diamond thinner\nthan one cell", fontsize=8)
ax.set_yscale("log"); ax.set_ylim(0.01, 4)
ax.set_xlabel("rapidity η of the frame"); ax.set_ylabel("ratio")
ax.set_title("Counting cells inside a causal diamond (proper time 40 ticks) gives its area in every frame,\n"
             "but a grid's count gets ragged as the frame moves; random events stay the same")
ax.legend(fontsize=8, loc="center left")
fig.tight_layout(); fig.savefig("figures/cu3-counting-is-area.png"); plt.close(fig)

# cu4: more space directions; speed by direction and the diamond-shaped signal
fig, axs = plt.subplots(1, 2, figsize=(10, 4.6))
th = np.linspace(0, 2 * np.pi, 361)
for kap, col in [(0.5, "#2ca02c"), (1.5, "#ff7f0e"), (2.5, "#d62728")]:
    v = np.array([cu.phase_speed(kap, [np.cos(t), np.sin(t)]) for t in th]) * np.sqrt(2)
    axs[0].plot(v * np.cos(th), v * np.sin(th), c=col, label=f"κ = {kap} rad per cell")
axs[0].add_patch(Circle((0, 0), 1, fill=False, ls=":", ec="grey"))
axs[0].set_aspect("equal"); axs[0].set_xlim(-1.15, 1.15); axs[0].set_ylim(-1.15, 1.15)
axs[0].set_title("2 space directions: speed of each wavelength by direction\n(1 = long-wave light, 1/√2 cell per tick)", fontsize=9)
axs[0].legend(fontsize=8, loc="lower left")
fields, c = cu.point_source_2d(13)
F = np.array(fields[13], dtype=float)
sgn = np.sign(F) * np.log10(1 + np.abs(F))
r = 13
axs[1].imshow(sgn, cmap="RdBu_r", extent=[-c - 0.5, c + 0.5, -c - 0.5, c + 0.5], origin="lower",
              vmin=-np.abs(sgn).max(), vmax=np.abs(sgn).max())
axs[1].add_patch(Circle((0, 0), 12 / np.sqrt(2), fill=False, ec="k", ls="--", lw=1.2))
axs[1].set_xlim(-15, 15); axs[1].set_ylim(-15, 15)
axs[1].set_title("One disturbed cell after 12 ticks: the signal fills a diamond;\ndashed: where light reaches. The grid has a direction", fontsize=9)
fig.tight_layout(); fig.savefig("figures/cu4-more-directions.png"); plt.close(fig)

# cu5: information per cell vs black-hole entropy
R = np.logspace(-1.5, 3, 200)
fig, ax = plt.subplots(figsize=(7, 4.2))
ax.loglog(R, cu.free_values_ball(R, 3, 2), c="#d62728", label="one free value per Planck cell (log's two starting slices)")
ax.loglog(R, cu.free_values_ball(R, 3, 1), c="#ff7f0e", ls="--", label="one value per cell, one slice")
ax.loglog(R, cu.black_hole_entropy(R, 3), c="k", label="most a region can hold: black hole, area / 4")
ax.axvline(3 / 8, ls=":", c="grey"); ax.text(0.4, 1e6, "R = 3/8", fontsize=8)
ax.set_xlabel("radius R (Planck lengths)"); ax.set_ylabel("independent values")
ax.set_title("A value in every cell grows with volume; what gravity allows grows with area")
ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/cu5-information.png"); plt.close(fig)
print("wrote figures/cu1 to cu5")
