# Pictures for 4.4.24 (the partial power set). numpy + matplotlib. Reads results.json from checks.py.
import json, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from causets import closure, downsets, maximal, past, linear_extensions, comp

BLUE, ORANGE, GREEN, GREY, MAG, RED = "#1f77b4", "#ff7f0e", "#2ca02c", "#888888", "#c2185b", "#d62728"
res = json.load(open("results.json"))

# ---------------------------------------------------------------- ps1: a causal set and its partial power set
n = 5
cover = {(0, 2), (1, 2), (1, 3), (2, 4), (3, 4)}          # contains an N: 0<2, 1<2, 1<3
rel = closure(n, cover)
pos = {0: (0, 0), 1: (1.2, 0), 2: (0.4, 1), 3: (1.6, 1), 4: (1.0, 2)}
J = downsets(n, rel)
ext = linear_extensions(n, rel)
fig, axs = plt.subplots(1, 2, figsize=(13, 6.2), gridspec_kw={"width_ratios": [1, 2.1]})
ax = axs[0]
for i, j in cover:
    ax.annotate("", xy=pos[j], xytext=pos[i], arrowprops=dict(arrowstyle="-|>", color=GREY, lw=1.5, shrinkA=14, shrinkB=14))
for x, (u, v) in pos.items():
    ax.add_patch(plt.Circle((u, v), 0.16, color=BLUE, zorder=3))
    ax.text(u, v, "abcde"[x], color="white", ha="center", va="center", fontsize=13, zorder=4, weight="bold")
cone = past(n, rel, 3) | {3}
ax.fill([1.6, 2.35, 0.85], [1.25, -0.35, -0.35], color=ORANGE, alpha=0.15)
ax.text(2.25, 1.15, "the past cone of d\n= {b, d}", color=ORANGE, fontsize=10)
ax.set_xlim(-0.6, 2.8); ax.set_ylim(-0.6, 2.5); ax.set_aspect("equal"); ax.axis("off")
ax.set_title("A. A causal set: arrows point to the future.\nIt contains the N shape: a<c, b<c, b<d", fontsize=11)

ax = axs[1]
by = {}
for S in J: by.setdefault(len(S), []).append(S)
P = {}
for s, L in by.items():
    L.sort(key=lambda S: sorted(S))
    for i, S in enumerate(L): P[S] = (i - (len(L) - 1) / 2, s)
chain = []; done = set()
for x in ext[1]:
    chain.append(frozenset(done)); done.add(x)
chain.append(frozenset(done))
for A in J:
    for B in J:
        if len(B) == len(A) + 1 and A < B:
            on = A in chain and B in chain and chain.index(B) == chain.index(A) + 1
            ax.plot(*zip(P[A], P[B]), color=MAG if on else GREY, lw=3 if on else 0.8, zorder=1)
for S, (u, v) in P.items():
    ji = len(maximal(rel, S)) == 1
    ax.add_patch(plt.Rectangle((u - 0.42, v - 0.2), 0.84, 0.4, color=ORANGE if ji else "#e8eef7", zorder=2))
    ax.text(u, v, "{" + "".join("abcde"[x] for x in sorted(S)) + "}" if S else "{ }", ha="center", va="center", fontsize=10, zorder=3)
ax.set_xlim(-2.4, 2.4); ax.set_ylim(-0.5, 5.6); ax.axis("off")
ax.set_title(f"B. Its partial power set: the {len(J)} down-sets of 32 subsets (sets that keep their whole past).\n"
             f"Orange: past cones (Birkhoff: they rebuild the order). Magenta: one birth order of {len(ext)}; every path up is one",
             fontsize=11)
fig.tight_layout(); fig.savefig("figures/ps1_the_partial_power_set.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- ps2: side by side is the law, one below is y = mx + b
fig, axs = plt.subplots(1, 3, figsize=(15, 5))
ax = axs[0]
def dot(u, v, lab, col):
    ax.add_patch(plt.Circle((u, v), 0.3, color=col)); ax.text(u, v, lab, color="white", ha="center", va="center", fontsize=14, weight="bold")
dot(0, 1.0, "A", BLUE); dot(1.2, 1.0, "B", GREEN)
ax.text(0.6, -0.1, "side by side:\na down-set is any pair,\ncounts multiply.\nPoints k·a and k·b:\n(1 + ka)(1 + kb)\n= 1 + k(a ∘ₖ b)", ha="center", va="top", fontsize=10)
dot(4.2, 0.5, "A", BLUE); dot(4.2, 1.6, "B", GREEN)
ax.annotate("", xy=(4.2, 1.3), xytext=(4.2, 0.8), arrowprops=dict(arrowstyle="-|>", color=GREY))
ax.text(4.2, -0.1, "one below the other:\na proper down-set of A,\nor all of A with\na down-set of B.\nMaps y = mx + b\ncompose", ha="center", va="top", fontsize=10)
ax.set_xlim(-1.4, 5.8); ax.set_ylim(-2.6, 2.2); ax.set_aspect("equal"); ax.axis("off")
ax.set_title("A. The two ways to put orders together", fontsize=11)
ax = axs[1]
x = np.linspace(-1, 3, 50)
fA, fB = (2.0, 1.0), (0.5, 1.5)
for f, col, lab in ((fA, BLUE, "A: y = 2x + 1"), (fB, GREEN, "B: y = 0.5x + 1.5"), (comp(fA, fB), MAG, "A below B: A after B"),
                    (comp(fB, fA), ORANGE, "B below A: B after A")):
    ax.plot(x, f[0] * x + f[1], color=col, lw=2, label=lab)
ax.axvline(1, color=GREY, ls=":", lw=1); ax.text(1.05, -0.8, "x = 1 gives the count", color=GREY, fontsize=9)
ax.legend(fontsize=9, loc="upper left"); ax.set_xlabel("x"); ax.set_ylabel("y")
ax.set_title("B. Each order is a map y = mx + b (m: all of it, b: the rest).\nStacking is composing: order matters (magenta ≠ orange)", fontsize=11)
ax = axs[2]
ns = sorted(int(k) for k in res["sp_fraction"]); fr = [res["sp_fraction"][str(k)] for k in ns]
ax.bar([str(k) for k in ns], fr, color=RED, alpha=0.8)
for i, v in enumerate(fr): ax.text(i, v + 0.02, f"{v:.2f}", ha="center", fontsize=10)
ax.set_ylim(0, 1); ax.set_xlabel("elements scattered in a 1+1 spacetime diamond"); ax.set_ylabel("share with no N shape")
ax.set_title("C. The bound kept: real causal sets almost always\ncontain an N, so series and parallel alone can't build them", fontsize=11)
fig.tight_layout(); fig.savefig("figures/ps2_series_parallel_and_the_bound.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- ps3: the deterministic writer under the dice
fig, axs = plt.subplots(1, 2, figsize=(14, 5.4), gridspec_kw={"width_ratios": [1.4, 1]})
ax = axs[0]; p = 1 / 3
def cyl(bits):
    f = (1.0, 0.0)
    for b in bits: f = comp(f, (p, 0.0) if b else (1 - p, p))
    return f
for depth in range(1, 5):
    for s in range(1 << depth):
        bits = [(s >> (depth - 1 - i)) & 1 for i in range(depth)]
        m, b = cyl(bits)
        ax.add_patch(plt.Rectangle((b, -depth), m, 0.8, facecolor=MAG if bits[-1] else "#e8eef7", edgecolor="white", lw=1))
        if depth <= 3 and m > 0.05:
            ax.text(b + m / 2, -depth + 0.4, "".join(map(str, bits)), ha="center", va="center", fontsize=8)
ax.set_xlim(0, 1); ax.set_ylim(-4.3, 0.2); ax.set_yticks([-1, -2, -3, -4]); ax.set_yticklabels(["bit 1", "bit 2", "bit 3", "bit 4"])
ax.set_xlabel("the seed, a point in [0, 1)")
ax.set_title("A. A writer made of maps y = mx + b. Each row splits every piece at f(p):\nmagenta = link (chance p = 1/3), pale = no link. "
             "Widths are p^links (1-p)^gaps:\na uniform seed writes transitive percolation exactly", fontsize=11)
ax = axs[1]
names = [("sqrt2", "digits of √2"), ("cat", "cat map"), ("true", "real coin flips"), ("weyl", "rotation (dial 0)"), ("rational", "seed 1/7")]
vals = [res["tv"].get(k, res["tv_true_coins"]) if k != "true" else res["tv_true_coins"] for k, _ in names]
cols = [GREEN, GREEN, GREY, RED, RED]
ax.barh([lab for _, lab in names][::-1], vals[::-1], color=cols[::-1])
for i, v in enumerate(vals[::-1]): ax.text(v + 0.01, i, f"{v:.3f}", va="center", fontsize=10)
ax.set_xlim(0, 1); ax.set_xlabel("distance from transitive percolation (0 = same; 2500 four-element sets)")
ax.set_title("B. Which deterministic sources pass for the dice:\nchaotic ones do, as well as real coins; regular ones fail", fontsize=11)
fig.tight_layout(); fig.savefig("figures/ps3_the_writer_under_the_dice.png", dpi=130); plt.close(fig)
print("figures written")
