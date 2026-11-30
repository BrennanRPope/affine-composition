# Pictures for 4.4.21 (the written edge). numpy + matplotlib.
import random
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

BLUE, ORANGE, GREEN, GREY, MAG = "#1f77b4", "#ff7f0e", "#2ca02c", "#888888", "#c2185b"
rho = 1.465571231876768; phi = (1 + 5 ** 0.5) / 2

# ---------------------------------------------------------------- wr1: the written edge
fig, axs = plt.subplots(1, 2, figsize=(12, 5.4))
ax = axs[0]
T = 9
for t in range(14):
    written = t <= T
    ax.add_patch(Rectangle((0, t), 3, 0.86, facecolor=BLUE if written else "white", alpha=0.35 if written else 1,
                           edgecolor=BLUE if written else GREY, ls="-" if written else ":"))
    ax.text(-0.25, t + 0.43, f"{t}", ha="right", va="center", fontsize=8, color=GREY)
ax.add_patch(Rectangle((0, T + 1), 3, 0.86, facecolor=ORANGE, alpha=0.5, edgecolor=ORANGE))
ax.text(1.5, T + 1.43, "next write = L(t) o L(t-2)", ha="center", va="center", fontsize=9)
for src in (T, T - 2):
    ax.add_patch(FancyArrowPatch((3.05, src + 0.43), (3.05, T + 1.43), connectionstyle="arc3,rad=-0.5",
                                 arrowstyle="->", mutation_scale=14, color=ORANGE, lw=1.6))
ax.axhline(T + 0.93, color=MAG, lw=2); ax.text(3.9, T + 0.95, "the written edge", color=MAG, fontsize=10, va="bottom")
ax.text(1.5, 14.2, "not written yet (nothing there to read)", ha="center", fontsize=9, color=GREY)
ax.text(1.5, 3.0, "written:\nevery entry\ncan be read back\n(W1)", ha="center", fontsize=9)
ax.set_xlim(-1, 6); ax.set_ylim(-0.5, 15); ax.set_axis_off()
ax.set_title("A. A log with a written edge. Each new entry is a law\ncomposition of what is written; its undo reads the past back", fontsize=10)

ax = axs[1]
random.seed(4)
c = [random.randint(-20, 20) for _ in range(3)]
for _ in range(40): c.append(c[-1] + c[-3])
c = np.array(c, dtype=float); c = c * np.sign(c[-1])
t = np.arange(len(c))
ax.plot(t, np.sign(c) * np.log10(1 + np.abs(c)), "o-", color=BLUE, ms=3)
ax.set_xlabel("entry t (the order it was written)"); ax.set_ylabel("climb, signed log10(1 + |c|)")
ax.set_title("B. The climbs of one record (Narayana's rule c(t+1) = c(t) + c(t-2)):\nearly wobble, then one steady growth", fontsize=10)
fig.tight_layout(); fig.savefig("figures/wr1_the_written_edge.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- wr2: which way was it written?
fig, axs = plt.subplots(1, 2, figsize=(12, 4.9))
random.seed(11)
def ratios(seq): return [seq[i + 1] / seq[i] if seq[i] != 0 else np.nan for i in range(len(seq) - 1)]
ax = axs[0]
for j in range(5):
    c = [random.randint(-30, 30) for _ in range(3)]
    for _ in range(46): c.append(c[-1] + c[-3])
    ax.plot(ratios(c)[3:], color=BLUE, lw=1, alpha=0.8, label="read the way it was written: ends steady" if j == 0 else None)
    ax.plot(ratios(c[::-1])[:-3], color=ORANGE, lw=1, alpha=0.8, label="read backward: ends swinging" if j == 0 else None)
ax.axhline(rho, color="k", ls=":", lw=0.8); ax.text(1, rho + 0.12, "rho = 1.4656", fontsize=9)
ax.set_ylim(-3, 4); ax.set_xlabel("position in the reading"); ax.set_ylabel("next / this")
ax.legend(fontsize=8, loc="lower left")
ax.set_title("A. Narayana memory (t and t-2). The steady end is the written end:\nread backward the record never settles (W5). It is not a record of the rule (W6)", fontsize=9.5)
ax = axs[1]
for j in range(5):
    c = [random.randint(-30, 30) for _ in range(2)]
    for _ in range(46): c.append(c[-1] + c[-2])
    d = [x * (-1) ** i for i, x in enumerate(c[::-1])]
    d = d + [0] * 0
    for _ in range(40): d.append(d[-1] + d[-2])          # the backward reading is a valid record: keep writing it
    ax.plot(ratios(c)[3:], color=BLUE, lw=1, alpha=0.8, label="read the way it was written" if j == 0 else None)
    ax.plot(ratios(d)[3:], color=ORANGE, lw=1, ls="--", alpha=0.8, label="read backward, every other entry undone, then written on" if j == 0 else None)
ax.axhline(phi, color="k", ls=":", lw=0.8); ax.text(1, phi + 0.12, "golden ratio", fontsize=9)
ax.set_ylim(-3, 4); ax.set_xlabel("position in the reading"); ax.legend(fontsize=8, loc="lower left")
ax.set_title("B. Fibonacci memory (t and t-1). Read backward, the record is a valid\nrecord of the same rule with a finely tuned start; it settles too (W6)", fontsize=9.5)
fig.tight_layout(); fig.savefig("figures/wr2_which_way_was_it_written.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- wr3: forward and backward are different dynamics
fig, axs = plt.subplots(1, 2, figsize=(12, 5.4))
th = np.linspace(0, 2 * np.pi, 200)
for ax, poly, name in ((axs[0], [1, -1, 0, -1], "Narayana memory: x^3 - x^2 - 1"), (axs[1], [1, -1, -1], "Fibonacci memory: x^2 - x - 1")):
    fw = np.roots(poly); bw = 1 / fw
    ax.plot(np.cos(th), np.sin(th), color=GREY, lw=1)
    ax.scatter(fw.real, fw.imag, s=90, color=BLUE, label=f"written forward: {sum(abs(fw) > 1)} growing", zorder=3)
    ax.scatter(bw.real, bw.imag, s=90, facecolor="none", edgecolor=ORANGE, lw=2, label=f"run backward: {sum(abs(bw) > 1)} growing", zorder=3)
    if len(poly) == 3:
        ax.scatter(-bw.real, -bw.imag, s=30, color=ORANGE, marker="x", label="backward, every other entry undone", zorder=4)
    ax.set_aspect("equal"); ax.set_xlim(-1.9, 1.9); ax.set_ylim(-1.6, 1.6); ax.axhline(0, color=GREY, lw=0.4); ax.axvline(0, color=GREY, lw=0.4)
    ax.legend(fontsize=8, loc="lower left"); ax.set_title(name, fontsize=10)
axs[0].set_title("A. Narayana memory: forward has one growing mode,\nbackward two. No relabelling makes them the same (W3, W4)", fontsize=10)
axs[1].set_title("B. Fibonacci memory: backward with every other entry undone\nlands exactly on forward. A mirror exists (W3, W6)", fontsize=10)
fig.tight_layout(); fig.savefig("figures/wr3_forward_is_not_backward.png", dpi=130); plt.close(fig)
print("figures written")

# ---------------------------------------------------------------- wr4: memory written by links on a causal set
random.seed(5)
n = 34
pts = sorted((((u + v) / 2, (v - u) / 2) for u, v in ((random.random(), random.random()) for _ in range(n))))
bel = {j: {i for i in range(n) if pts[j][0] - pts[i][0] > abs(pts[j][1] - pts[i][1])} for j in range(n)}
par = {j: {i for i in bel[j] if not any(i in bel[m] for m in bel[j])} for j in bel}
def ups(S):
    r = set()
    for x in S: r |= par[x]
    return r
fig, axs = plt.subplots(1, 2, figsize=(12, 6.2))
ax = axs[0]
for j in par:
    for i in par[j]:
        ax.plot([pts[i][1], pts[j][1]], [pts[i][0], pts[j][0]], color=GREY, lw=0.6, zorder=1)
x0 = max(range(n), key=lambda j: len(ups(ups(par[j]))) * 10 + len(bel[j]))
Pp = par[x0]; G = ups(Pp); GG = ups(G)
xs = [p[1] for p in pts]; ts = [p[0] for p in pts]
ax.scatter(xs, ts, s=18, color="#cccccc", zorder=2)
ax.scatter([pts[i][1] for i in Pp], [pts[i][0] for i in Pp], s=60, color=BLUE, zorder=3, label="parents (just below)")
ax.scatter([pts[i][1] for i in G], [pts[i][0] for i in G], s=60, facecolor="none", edgecolor=GREY, lw=1.5, zorder=3, label="grandparents (skipped)")
ax.scatter([pts[i][1] for i in GG], [pts[i][0] for i in GG], s=60, color=GREEN, zorder=3, label="great-grandparents")
ax.scatter([pts[x0][1]], [pts[x0][0]], s=110, color=ORANGE, marker="*", zorder=4, label="new element = parents o great-grandparents")
ax.plot([0, 0.5, 0, -0.5, 0], [0, 0.5, 1, 0.5, 0], color="k", lw=0.6)
ax.set_aspect("equal"); ax.set_xlabel("space"); ax.set_ylabel("time"); ax.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2)
ax.set_title("A. Uneven memory with no positions: written by links only,\nso every birth order gives the same field (W11)", fontsize=10)
ax = axs[1]
labels = ["chain,\neven (Fibonacci)", "chain,\nuneven (Narayana)", "causal set,\neven", "causal set,\nuneven"]
vals = [1, 0, 0, 0]
ax.bar(range(4), vals, color=[GREY, BLUE, BLUE, BLUE])
for i, v in enumerate(vals): ax.text(i, v + 0.03, "a mirror exists" if v else "shows its direction", ha="center", fontsize=9)
ax.set_xticks(range(4)); ax.set_xticklabels(labels, fontsize=9); ax.set_ylim(0, 1.25); ax.set_yticks([])
ax.set_title("B. Read backward, is the record still a record of its rule?\nOnly for even memory on a chain. Branching alone marks the direction (W13)", fontsize=10)
fig.tight_layout(); fig.savefig("figures/wr4_memory_on_a_causal_set.png", dpi=130, bbox_inches="tight"); plt.close(fig)
print("wr4 written")
