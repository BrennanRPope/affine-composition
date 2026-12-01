"""Figures for 4.4.29.6, drawn from results.json (run checks.py first)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = json.load(open("results.json")); S, R = D["store"], D["results"]
N, L = 48, 12.0; h = 2 * L / (N - 1)
INK, MUTED = "#222222", "#6b6b6b"
C1, C2, C3 = "#c2553a", "#2f6db5", "#3d8a6b"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "text.color": INK, "axes.labelcolor": INK})


def pts(grp):
    return np.array(grp) * h - L


def clean3d(ax, title):
    ax.set_xlim(-8, 8); ax.set_ylim(-8, 8); ax.set_zlim(-8, 8)
    ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([]); ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=22, azim=-60); ax.set_title(title, fontsize=9.5, loc="left")
    for a in (ax.xaxis, ax.yaxis, ax.zaxis):
        a.pane.set_alpha(0.0)


fig = plt.figure(figsize=(14, 4.2))
ax = fig.add_subplot(1, 3, 1, projection="3d")
for grp, col in zip(S["linked"]["before"], (C1, C2)):
    p = pts(grp); ax.scatter(p[:, 0], p[:, 1], p[:, 2], s=3, color=col, depthshade=False)
clean3d(ax, "(a) Two tangle rings of one coil,\nlinked once")
ax = fig.add_subplot(1, 3, 2, projection="3d")
for grp in S["linked"]["after"]:
    p = pts(grp); ax.scatter(p[:, 0], p[:, 1], p[:, 2], s=3, color=C3, depthshade=False)
clean3d(ax, "(b) Shrinking, they meet where the width is\nzero and swap strands: one loop, no link")
ax = fig.add_subplot(1, 3, 3)
tl = [t for t, gp in zip(S["linked"]["t"], S["linked"]["gap"]) if gp is not None]
gl = [gp for gp in S["linked"]["gap"] if gp is not None]
tu = [t for t, gp in zip(S["unlinked"]["t"], S["unlinked"]["gap"]) if gp is not None]
gu = [gp for gp in S["unlinked"]["gap"] if gp is not None]
ax.plot(tu, gu, "o-", color=C2, label="unlinked, stacked: the gap grows")
ax.plot(tl, gl, "o-", color=C1, label="linked: the gap closes")
tm = R["T2 linked tangle rings must pass through each other: two loops become one"]["merged_at_time"]
ax.axvline(tm, color=MUTED, lw=0.8, ls="--"); ax.text(tm + 0.2, 0.3, "strands swap", color=MUTED, fontsize=8.5)
ax.set_xlabel("relaxation time"); ax.set_ylabel("closest distance between the loops"); ax.set_ylim(0, 6.2)
ax.legend(frameon=False, fontsize=8.5, loc="upper right"); ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
ax.set_title("(c) The link forces the crossing", fontsize=9.5, loc="left")
fig.tight_layout(); fig.savefig("figures/td1_one_coil_unties.png", dpi=150, bbox_inches="tight"); plt.close(fig)

fig = plt.figure(figsize=(14, 4.2))
ax = fig.add_subplot(1, 3, 1)
t = np.array(S["ring"]["t"]); r = np.array(S["ring"]["R"])
keep = (t > 0) & (r > 0)
ax.plot(t[keep], r[keep] ** 2, "o", color=C1, label="measured R²")
tt = np.linspace(0, t[keep].max() + 3, 50)
r0 = r[keep][0] ** 2 + 2 * t[keep][0]
ax.plot(tt, r0 - 2 * tt, color=INK, lw=1, label="R² = R₀² − 2t (shrinks by curvature)")
ax.set_ylim(0, 50); ax.set_xlabel("relaxation time"); ax.set_ylabel("ring radius squared"); ax.legend(frameon=False, fontsize=8.5)
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
ax.set_title("(a) A lone tangle ring has tension\nand shrinks to nothing", fontsize=9.5, loc="left")

ax = fig.add_subplot(1, 3, 2, projection="3d")
s = np.linspace(0, 2 * np.pi, 200)
ax.plot(2.5 * np.cos(s), 2.5 * np.sin(s), 0 * s, color=C1, lw=2.5, label="where coil 1 has width zero")
ax.plot(0 * s, 0 * s, np.linspace(-7, 7, 200), color=C2, lw=2.5, label="where coil 2 has width zero")
clean3d(ax, "(b) Two coils: each one's zero line links\nthe other's once (Hopf)")
ax.legend(frameon=False, fontsize=8, loc="lower left")

ax = fig.add_subplot(1, 3, 3)
H = S["hopf"]; T5 = R["T5 miss: a knot of two coils has no size of its own (energy grows with size)"]
labels = ["knot count", "after a\nsmooth change"]
ax.bar([0, 1], [abs(H["H"]), abs(H["H_deformed"])], color=C3, width=0.55)
for i, v in enumerate([abs(H["H"]), abs(H["H_deformed"])]):
    ax.text(i, v + 0.03, f"{v:.3f}", ha="center", fontsize=9)
ax.axhline(1, color=MUTED, lw=0.8, ls="--"); ax.text(1.35, 1.02, "1", color=MUTED)
ax.set_xticks([0, 1]); ax.set_xticklabels(labels); ax.set_ylim(0, 1.25); ax.set_xlim(-0.6, 1.6)
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
ax.set_title(f"(c) The pair holds a whole-number knot\n(short of 1 by the grid). Miss: no size of its own", fontsize=9.5, loc="left")
fig.tight_layout(); fig.savefig("figures/td2_two_coils_hold_a_knot.png", dpi=150, bbox_inches="tight"); plt.close(fig)
print("figures written")
