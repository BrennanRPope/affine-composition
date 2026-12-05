"""Second figure for 4.4.29.32.1.3: grouping makes the placement idempotent; only placing a turn once survives."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, ax = plt.subplots(1, 3, figsize=(14, 4.8))
t = np.linspace(0, 2 * np.pi, 400)
th = 2 * np.pi * (np.arange(10) + 0.3) / 10
for k, (n, name) in enumerate([(1, "place once (n = 1): groups"), (3, "triple (n = 3): fails"),
                               (-1, "conjugate (n = −1): fails")]):
    a = ax[k]
    a.plot(np.cos(t), np.sin(t), color="0.85")
    one = n * th; two = n * n * th
    for x1, x2 in zip(one, two):
        a.plot([np.cos(x1), 1.25 * np.cos(x2)], [np.sin(x1), 1.25 * np.sin(x2)], color="0.6", lw=0.8)
    a.scatter(np.cos(one), np.sin(one), color="tab:orange", s=40, zorder=3, label="a met (b then c): placed once")
    a.scatter(1.25 * np.cos(two), 1.25 * np.sin(two), facecolors="none", edgecolors="tab:blue", s=70, zorder=3,
              label="(a met b) then c: placed twice")
    a.set_xlim(-1.6, 1.6); a.set_ylim(-1.6, 1.6); a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([])
    a.set_title(name)
h, l = ax[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=2, fontsize=10)
fig.suptitle("Meeting in either order must agree: the placement must equal itself placed twice", fontsize=13)
fig.subplots_adjust(left=0.02, right=0.98, top=0.86, bottom=0.1, wspace=0.08)
fig.savefig("figures/grouping.png", dpi=110, bbox_inches="tight")
