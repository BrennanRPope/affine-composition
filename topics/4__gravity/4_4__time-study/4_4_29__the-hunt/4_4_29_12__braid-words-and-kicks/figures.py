"""Figure for 4.4.29.12, drawn from results.json (run checks.py first)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S = json.load(open("results.json"))["store"]
INK, MUTED = "#222222", "#6b6b6b"
C = ["#c2553a", "#2f6db5", "#3d8a6b"]
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "text.color": INK, "axes.labelcolor": INK})
fig, axs = plt.subplots(1, 4, figsize=(19, 4.4), gridspec_kw={"width_ratios": [1, 1, 1, 1.25]})

def paths(ax, qs, title, lim):
    q = np.array(qs)
    for b in range(3): ax.plot(q[:, b, 0], q[:, b, 1], color=C[b], lw=1.4)
    ax.plot(*q[0].T, "o", color=INK, ms=4)
    ax.set_aspect("equal"); ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_title(title, fontsize=9.5, loc="left")
    ax.set_xticks([]); ax.set_yticks([])
paths(axs[0], S["eight_newton"], "(a) Newton's pull: the figure-eight, word aBAb\n(all three share one path; dots = start, in a line)", 5)
paths(axs[1], S["eight_blend"], "(b) 5% of the tangles' pull mixed in: still aBAb,\nbut two bodies nearly meet; by 10% it's gone", 5)
paths(axs[2], S["orbits"]["sideways"], "(c) What closes in the tangles' pull: a wobble\nthat never changes order (empty word), unstable", 5)

ax = axs[3]
k = S["kicks"]; Ks = sorted(float(x) for x in k)
br = [k[str(K) if str(K) in k else repr(K)]["broke"] for K in Ks]
ax.plot(Ks, br, "o-", color=C[0])
for K in Ks:
    m = k[str(K)]["median_time_to_break"]
    if m: ax.annotate(f"half of the broken gone by t = {m:g}", (K, k[str(K)]["broke"]), textcoords="offset points", xytext=(6, -14), fontsize=8, color=MUTED)
ax.axvline(0.288, color=INK, ls="--", lw=0.9); ax.text(0.297, 0.4, "edge: total energy reaches\none bound pair + one free body", fontsize=8.5)
ax.set_xlabel("kick (kinetic energy added to the resting held electron)"); ax.set_ylabel("fraction broken by t = 2000")
ax.set_ylim(-0.05, 1.1); ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
ax.set_title("(d) The happy valley: nothing below the edge breaks it,\nhowever it's aimed; just above, it leaks out slowly", fontsize=9.5, loc="left")
fig.tight_layout(); fig.savefig("figures/bk1_braid_words_and_kicks.png", dpi=150, bbox_inches="tight"); plt.close(fig)
print("figure written")
