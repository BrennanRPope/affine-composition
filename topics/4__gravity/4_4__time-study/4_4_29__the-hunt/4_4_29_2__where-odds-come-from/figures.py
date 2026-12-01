"""One picture for 4.4.29.2, drawn from results.json (run checks.py first)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import cm

R = json.load(open("results.json"))
BLUE, ORANGE, INK, GREY = "#257de0", "#f47230", "#222222", "#9c9c9c"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
fig = plt.figure(figsize=(13, 6.2))

# (a) two slits: each particle follows the current; the colour is where it started
ax = fig.add_axes([0.05, 0.12, 0.47, 0.74])
tr = np.array(R["P1_traj"]); t = np.arange(tr.shape[0]) * R["P1_dt_saved"]
cols = cm.viridis(np.linspace(0, 1, tr.shape[1]))
for j in range(tr.shape[1]):
    ax.plot(tr[:, j], t, color=cols[j], lw=0.7)
ax.set_xlim(-16, 16); ax.set_ylim(0, t[-1])
ax.set_xlabel("position across the screen"); ax.set_ylabel("time (from the two slits upward)")
ax.set_title("(a) Two slits. Each line is one particle, steered by the pull of probability.\n"
             "Colour = where it started. Paths never cross, so the bands it lands in\n"
             "are set by where it began: the odds are not knowing where it started.", fontsize=9.5, loc="left")
ax.text(-15.5, 0.25, "two slits here", color=INK, fontsize=9)

# (b) box: the same steering mixes a wrong start until it spreads like |psi|^2
s0 = np.array(R["P2_start"]); s1 = np.array(R["P2_end"]); q = np.array(R["P2_psi2_end"])
for i, (pts, ttl) in enumerate([(s0, "start: spread evenly\n(not like |ψ|²)"), (s1, "after 4π: spread like |ψ|²\n(shading)")]):
    b = fig.add_axes([0.58 + i * 0.205, 0.50, 0.18, 0.34])
    b.imshow(q.T, origin="lower", extent=[0, np.pi, 0, np.pi], cmap="Greys", alpha=0.55 if i else 0.0)
    b.scatter(pts[0], pts[1], s=1.2, color=BLUE if i == 0 else ORANGE)
    b.set_xticks([]); b.set_yticks([]); b.set_title(ttl, fontsize=9)
fig.text(0.58, 0.90, "(b) A box: the same steering, started wrong", fontsize=9.5)

# (c) what the crowd still knows beyond the Born odds falls
c = fig.add_axes([0.60, 0.12, 0.37, 0.27])
c.plot(R["P2_times"], R["P2_H"], color=ORANGE, lw=2)
c.axhline(R["P2 the same flow makes the odds and the information"]["finite_crowd_floor"], color=GREY, ls="--", lw=1)
c.text(R["P2_times"][-1], R["P2 the same flow makes the odds and the information"]["finite_crowd_floor"] + 0.01,
       "floor for 4,000 particles", ha="right", fontsize=8, color=INK)
c.set_xlabel("time"); c.set_ylabel("information gap H")
c.set_title("(c) The same mixing that makes the odds wipes out what the crowd\n\"knew\" about its start: odds and information share one root", fontsize=9.5, loc="left")
fig.savefig("figures/wo1_odds_from_the_start.png", dpi=140, bbox_inches="tight")
print("figure written")

# wo2: the law's two dials make the Bloch helix
fig = plt.figure(figsize=(13, 4.8))
B = np.array(R["P5_bloch"]); tt = np.arange(len(B)) * R["P5_dt"]
ax = fig.add_subplot(1, 3, 1, projection="3d")
ax.plot(B[:, 0], B[:, 1], tt, color=BLUE, lw=1.8)
ax.plot([0, 0], [0, 0], [0, tt[-1]], color=GREY, ls="--", lw=1)
ax.set_xticks([]); ax.set_yticks([]); ax.set_zlabel("time")
ax.set_title("(a) Bloch helix built by composing two law steps\nat k = i over and over. Height fixed = odds 0.64/0.36;\nwidth = 2|a||b| = the size of the pull", fontsize=9)
c = fig.add_subplot(1, 3, 2)
th = np.linspace(0, 2 * np.pi, 200); c.plot(np.cos(th), np.sin(th), color=GREY, lw=0.8)
for wdt, col, lab in [(1.0, BLUE, "width 1 per step: a pure turn"), (0.97, ORANGE, "width 0.97 per step: shrinks")]:
    u = (wdt * np.exp(-0.25j)) ** np.arange(60)
    c.plot(u.real, u.imag, "o-", ms=3, lw=0.8, color=col, label=lab)
c.set_aspect("equal"); c.legend(fontsize=8, frameon=False, loc="lower left"); c.set_xticks([]); c.set_yticks([])
c.set_title("(b) One reading's arrow, step after step:\nangles add (turn dial), widths multiply (scale dial)", fontsize=9)
d = fig.add_subplot(1, 3, 3)
d.plot(np.arange(len(R["P5_info"])), R["P5_info"], color=ORANGE, lw=2)
d.set_xlabel("steps"); d.set_ylabel("information log(1/p), in nats")
d.set_title("(c) Information = −2 × log(width): with width 0.98\na step, it climbs by the same amount each step", fontsize=9)
fig.savefig("figures/wo2_law_dials.png", dpi=140, bbox_inches="tight")
print("figure 2 written")
