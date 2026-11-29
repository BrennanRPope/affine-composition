"""DRAFT figure for one-equation/adding (Nov 28, 2026)."""
import numpy as np, math, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
GREEN, BLUE, MAG, ORANGE, GREY = "#2e8b57", "#1f6fd1", "#c2185b", "#e67e22", "#888888"
fig = plt.figure(figsize=(16, 6.2))
fig.suptitle("DRAFT  ad1 · The law already adds: each lift is 1 + k·a = 'nothing happens' + 'the step happens',\n"
             "so composing steps is a sum over every history, multiplied along each one", fontsize=13)

# A: history tree for 3 steps
ax = fig.add_subplot(1, 3, 1); ax.axis("off"); ax.set_xlim(-0.3, 3.6); ax.set_ylim(-4.6, 4.6)
nodes = {(): (0, 0)}
for lvl in range(1, 4):
    for hist in [h for h in nodes if len(h) == lvl-1]:
        x0, y0 = nodes[hist]
        for choice, dy in [(0, 1), (1, -1)]:
            y1 = y0 + dy*2**(3-lvl)*0.55
            nodes[hist + (choice,)] = (lvl, y1)
            ax.plot([x0, lvl], [y0, y1], color=(MAG if choice else GREY), lw=2)
            ax.text((x0+lvl)/2, (y0+y1)/2 + 0.12, ("k·a%d" % lvl) if choice else "1", fontsize=8, color=(MAG if choice else GREY), ha="center")
for hist, (x, y) in nodes.items():
    if len(hist) == 3:
        lab = "·".join(["a%d" % (i+1) for i, c in enumerate(hist) if c]) or "1"
        ax.text(x + 0.08, y, lab, fontsize=9, va="center")
ax.text(1.6, 4.4, "A · 3 steps → 8 histories, all added (P1)", ha="center", fontsize=11)
ax.text(1.6, -4.5, "grey = nothing happens · magenta = the step happens", ha="center", fontsize=9)

# B: one axis, groups by number of kicks: alternating phases cancel
ax = fig.add_subplot(1, 3, 2)
E, t, N = 1.0, 3.0, 14; kick = -1j*E*t/N
grp = np.array([math.comb(N, n)*kick**n for n in range(N+1)])
ax.bar(np.arange(N+1) - 0.2, grp.real, width=0.4, color=BLUE, label="real part of each group")
ax.bar(np.arange(N+1) + 0.2, grp.imag, width=0.4, color=MAG, label="imaginary part")
ax.set_xlabel("number of kicks in the history"); ax.set_ylabel("summed amplitude of that group")
ax.set_title(f"B · One axis (P2): sizes add to 15.2, the sum is 1.37\nthe groups cancel: that is interference", fontsize=11)
ax.axhline(0, color=GREY, lw=0.8); ax.legend(fontsize=9)

# C: two axes, same-count histories cancel by order
ax = fig.add_subplot(1, 3, 3)
sx = np.array([[0, 1], [1, 0]], complex); sz = np.array([[1, 0], [0, -1]], complex); I2 = np.eye(2)
N3 = 12; dt3 = 0.25; kicks = [-1j*dt3*(sx if j % 2 == 0 else sz) for j in range(N3)]
groups = {}
for mask in range(2**N3):
    M = I2.copy()
    for j in range(N3):
        if mask >> j & 1: M = kicks[j] @ M
    groups.setdefault(bin(mask).count("1"), []).append(M)
ns = list(range(1, N3+1))
keep = [np.linalg.norm(sum(groups[n]))/sum(np.linalg.norm(M) for M in groups[n]) for n in ns]
ax.plot(ns, keep, "o-", color=ORANGE, lw=2, label="two axes (x and z kicks): axes and order differ")
ax.plot(ns, np.ones(len(ns)), "s--", color=GREEN, lw=2, label="one axis: every ordering identical")
ax.set_ylim(-0.05, 1.1); ax.set_xlabel("number of kicks in the history")
ax.set_ylabel("size of group sum / sum of sizes")
ax.set_title("C · Two axes (P3): histories with the same number of kicks\nbut different axes and order cancel, up to completely", fontsize=11)
ax.legend(fontsize=9)
fig.text(0.5, 0.01, "Magenta = the law's lift · Blue = numeric check · Orange = interference from order · Green = known limit (one axis)",
         ha="center", fontsize=10)
fig.tight_layout(rect=[0, 0.03, 1, 0.9])
fig.savefig("figures/ad1_law_adds.png", dpi=130)
print("ok")
