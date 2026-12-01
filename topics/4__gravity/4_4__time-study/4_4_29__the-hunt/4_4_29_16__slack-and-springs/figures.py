"""Figure for 4.4.29.16, drawn from figure_data.json (run checks.py first)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S = json.load(open("figure_data.json"))
INK, MUTED = "#222222", "#6b6b6b"
C = ["#c2553a", "#2f6db5", "#3d8a6b", "#b98a2e"]
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "text.color": INK, "axes.labelcolor": INK})
fig, axs = plt.subplots(1, 4, figsize=(20, 4.8))
def tidy(ax): ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

ax = axs[0]
k1 = S["K1"]; k2 = S["K2"]
d1 = np.array(k1["d"]); ax.plot(d1, np.array(k1["Eint"]), "o-", color=C[0], label="plain spring net (2D)")
d2 = np.array(k2["d"]); e2 = np.array(k2["Eint"]); ax.plot(d2, e2 / abs(e2[0]), "o-", color=C[2], label="loose coil, no own spring (3D)")
ax.axhline(0, color=MUTED, lw=0.6); ax.set_xlabel("distance between two knots"); ax.set_ylabel("size of the energy between them (scaled)")
ax.legend(frameon=False, fontsize=8.5); tidy(ax)
ax.set_title("(a) A plain spring net doesn't pull (Eshelby);\nthe loose coil's width does, as −1/d", fontsize=9.5, loc="left")

ax = axs[1]
ax.plot(d2, e2 / e2[0], "o-", color=C[2], label="no own spring (k0 = 0)")
sd = np.array(k2["scr_d"])
for (k0, v), col in zip(k2["scr"].items(), [C[3], C[0]]):
    v = np.array(v); ax.plot(sd, v / v[0], "o-", color=col, label=f"own spring k0 = {k0}")
ax.set_xlabel("distance between two knots"); ax.set_ylabel("pull, relative to d = 6"); ax.legend(frameon=False, fontsize=8.5); tidy(ax)
ax.set_title("(b) Give the coil its own spring and the pull\nis screened (Yukawa): long range needs none", fontsize=9.5, loc="left")

ax = axs[2]
Q = np.array(S["K3"]["Q"]); Rr = np.array(S["K3"]["R"])
ax.plot(Q, Rr, "o", color=C[1], label="fully drawn radius (lattice)")
p = np.polyfit(Q, Rr, 1); qq = np.linspace(0, Q.max() * 1.05, 20)
ax.plot(qq, np.polyval(p, qq), "-", color=MUTED, lw=1, label=f"R = {p[0]:.3f} Q + {p[1]:.2f}")
ax.plot(qq, qq / (4 * np.pi), ":", color=MUTED, lw=1, label="continuum Q/4π")
ax.set_xlabel("slack the knot holds, Q"); ax.set_ylabel("radius drawn to zero"); ax.legend(frameon=False, fontsize=8.5); tidy(ax)
ax.set_title("(c) A knot that keeps winding: the drawn region\ngrows in step with the slack, as a horizon with mass", fontsize=9.5, loc="left")

ax = axs[3]
sl = np.array(S["K5"]["slice"]); n = sl.shape[0]; h = (n - 1) / 2
vm = np.percentile(np.abs(sl), 97)
ax.imshow(sl.T, origin="lower", cmap="RdBu_r", vmin=-vm, vmax=vm, extent=[-h, h, -h, h])
ax.set_xlabel("across the spin axis"); ax.set_ylabel("along the spin axis"); ax.set_xticks([]); ax.set_yticks([])
ax.set_title("(d) A twisted knot drags the 3D net: same way on\nthe axis, the other way at the equator (Lense–Thirring)", fontsize=9.5, loc="left")
fig.suptitle("Slack and springs: no pull from plain springs; a 1/r² pull only from a loose coil with no spring of its own; frame dragging from twist", fontsize=11.5, x=0.01, ha="left")
fig.tight_layout(rect=[0, 0, 1, 0.94]); fig.savefig("figures/sp1_slack_springs.png", dpi=110)
