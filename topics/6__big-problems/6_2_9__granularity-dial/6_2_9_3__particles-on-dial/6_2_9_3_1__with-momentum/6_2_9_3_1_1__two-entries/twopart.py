"""Round 5 of 6.2.9.3.1.1: a two-part turn reads two entries.

The number-systems rule (0.4.4.1, C115) asks of a move u that doing it twice is p·u + q. Every two-entry tick passes;
no three-entry tick that reads its oldest entry does. This draws why: for two entries, twice lands in the plane of
'start' and 'once'; for three, it leaves that plane. Writes twopart_output.txt and figures/twopart.png.
Lean: TwoEntries.TwoPart.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
lines = []


def tick(coeffs, v):
    return np.array([np.dot(coeffs, v)] + list(v[:-1]), dtype=float)


def best_pq(coeffs, v):
    u1 = tick(coeffs, v)
    u2 = tick(coeffs, u1)
    A = np.stack([u1, v], axis=1)
    pq, *_ = np.linalg.lstsq(A, u2, rcond=None)
    miss = np.linalg.norm(A @ pq - u2)
    return pq, miss, u1, u2


rng = np.random.default_rng(1)
for name, coeffs in [("two entries, steady (2, -1)", [2, -1]), ("two entries, pull w = 1 (1, -1)", [1, -1]),
                     ("two entries, any (0.3, 0.7)", [0.3, 0.7]), ("three entries, speed-up (3, -3, 1)", [3, -3, 1]),
                     ("three entries, flip ghost (0, 1, -1)", [0.0, 1.0, -1.0])]:
    worst = 0.0
    for _ in range(200):
        v = rng.normal(size=len(coeffs))
        _, miss, _, _ = best_pq(coeffs, v)
        worst = max(worst, miss)
    lines.append(f"{name:40s} largest miss of 'twice = p·once + q·start' over 200 starts: {worst:.2e}")

out = "\n".join(lines) + "\n"
print(out, end="")
open(os.path.join(HERE, "twopart_output.txt"), "w").write(out)

fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), gridspec_kw={"width_ratios": [2, 3]})
cols = {"start": "#4a7ab5", "once": "#2e8b57", "twice": "#d9822b"}


def bars(ax, coeffs, v, slots, title, note, mark=None):
    u1 = tick(coeffs, v)
    u2 = tick(coeffs, u1)
    x = np.arange(len(v))
    wdt = 0.26
    for j, (lab, vec) in enumerate([("start", v), ("once", u1), ("twice", u2)]):
        ax.bar(x + (j - 1) * wdt, vec, wdt, color=cols[lab], label=lab)
    if mark is not None:
        ax.axvspan(mark - 0.45, mark + 0.45, color="#f3d9b8", alpha=0.5, zorder=0)
    ax.axhline(0, color="0.5", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(slots)
    ax.set_ylabel("value in the entry")
    ax.set_title(title, fontsize=11)
    ax.text(0.02, 0.97, note, transform=ax.transAxes, fontsize=9.5, color="0.25", va="top")
    for sp in ["top", "right"]:
        ax.spines[sp].set_visible(False)


bars(axes[0], [1, -1], np.array([1.0, 0.0]), ["newest", "last"],
     "A. Two entries (pull w = 1): a two-part turn",
     "twice = once − start, for every start:\ndoing it twice stays in its plane")
axes[0].set_ylim(-0.4, 1.9)
bars(axes[1], [3, -3, 1], np.array([0.0, 0.0, 1.0]), ["newest", "last", "one before"],
     "B. Three entries (the speed-up): not a turn of any plane",
     "start and once are both 0 in the 'last' entry,\nbut twice is 1 there: no p·once + q·start can give it", mark=1)
axes[1].set_ylim(-0.4, 4.0)
axes[1].legend(frameon=False, loc="upper right")
fig.tight_layout()
fig.savefig(os.path.join(HERE, "figures", "twopart.png"), dpi=130)
