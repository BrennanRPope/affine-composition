"""Figures for the growth dial (tree 1.2.5). Run: python3 figures.py (matplotlib, numpy)."""
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from growth import (law, wpow, Z, rung, taylor, compound, fit_hyperbolic, local_k,
                    POP_YEARS, POP_BILLIONS)

plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
KS = [1.0, 0.5, 1 / 3, 0.0, -1 / 3, -0.5, -1.0]
NAMES = {1.0: "k = 1: line", 0.5: "k = 1/2: parabola", 1 / 3: "k = 1/3: cubic", 0.0: "k = 0: e^t",
         -1 / 3: "k = −1/3", -0.5: "k = −1/2", -1.0: "k = −1: 1/(1 − t)"}
cmap = plt.get_cmap("coolwarm")
def col(k):
    return "#1a9850" if k == 0 else cmap(0.5 - 0.48 * k)
def Zv(ts, k):
    return np.array([Z(x, k) for x in ts])

# ---------------------------------------------------------------- 1. one dial, many curves
fig, ax = plt.subplots(figsize=(8.2, 5.2))
ts = np.linspace(-4, 3, 2000)
for k in KS:
    y = Zv(ts, k)
    if k < 0:
        y[ts >= -1 / k - 1e-3] = np.nan
    ax.plot(ts, y, color=col(k), lw=2.4 if k == 0 else 1.6, label=NAMES[k])
    if k > 0:
        ax.plot([-1 / k], [0], "o", color=col(k), ms=7, zorder=5)
    if k < 0:
        ax.axvline(-1 / k, color=col(k), ls=":", lw=1)
ax.plot([0], [1], "ko", ms=8, zorder=6)
ax.annotate("one: every curve passes 1 at t = 0\n(the law's identity, 0, lifted to 1)", (0, 1), (0.25, 3.8),
            arrowprops=dict(arrowstyle="->"), fontsize=9)
ax.annotate("zero at the wall t = −1/k (k > 0):\nthe size started from nothing", (-2, 0), (-3.9, 2.4),
            arrowprops=dict(arrowstyle="->"), fontsize=9)
ax.text(1.03, 5.6, "infinity at the wall t = −1/k (k < 0):\nthe size blows up", fontsize=9)
ax.text(-3.9, 5.9, "k = 0 (green): zero only at t = −∞,\ninfinity only at t = +∞: no wall", fontsize=9, color=col(0.0))
ax.set_ylim(-0.2, 6.5); ax.set_xlim(-4, 3)
ax.set_xlabel("time t"); ax.set_ylabel("size Z_k(t) = (1 + k·t)^(1/k)")
ax.set_title("1. One dial, many growth curves: zero, one, infinity and time", loc="left")
ax.legend(loc="upper left", fontsize=8, frameon=False, bbox_to_anchor=(0.0, 0.84))
fig.tight_layout(); fig.savefig("figures/1-one-dial-many-curves.png", dpi=150); plt.close(fig)

# ---------------------------------------------------------------- 2. the dial map: where zero and infinity sit in time
fig, ax = plt.subplots(figsize=(7.6, 5.4))
kp = np.linspace(0.12, 2.2, 400); kn = -kp
ax.fill_between(kp, -1 / kp, -9, color="0.85")
ax.fill_between(kn, -1 / kn, 9, color="#f4c7b8")
ax.plot(kp, -1 / kp, color="0.25", lw=2)
ax.plot(kn, -1 / kn, color="#b2182b", lw=2)
ax.axhline(0, color="k", lw=1.2)
ax.axvline(0, color=col(0.0), lw=2.2)
ax.text(1.0, -6.5, "before the wall:\nno size yet", ha="center", fontsize=9)
ax.text(-1.0, 6.0, "past the wall:\nsize infinite", ha="center", fontsize=9, color="#7a1020")
ax.text(1.25, -0.55, "the wall: size zero", fontsize=9, color="0.25")
ax.text(-2.15, 1.25, "the wall: size infinite", fontsize=9, color="#b2182b")
ax.text(1.4, 0.25, "one (t = 0)", fontsize=9)
ax.annotate("", (-0.06, 8.6), (-0.06, 4.5), arrowprops=dict(arrowstyle="->", color=col(0.0)))
ax.annotate("", (0.06, -8.6), (0.06, -4.5), arrowprops=dict(arrowstyle="->", color=col(0.0)))
ax.text(0.1, 7.2, "k = 0 (e^t): both walls\nrun off to ±∞", fontsize=9, color=col(0.0))
for m, lab in ((1, "line"), (2, "parabola"), (3, "cubic")):
    ax.plot([1 / m], [-m], "o", color="0.25"); ax.text(1 / m + 0.05, -m - 0.4, lab, fontsize=8)
ax.plot([-1], [1], "o", color="#b2182b"); ax.text(-0.95, 0.45, "1/(1 − t)", fontsize=8, color="#b2182b")
ax.set_xlim(-2.2, 2.2); ax.set_ylim(-9, 9)
ax.set_xlabel("dial k (crowding for k > 0, help for k < 0)"); ax.set_ylabel("time t")
ax.set_title("2. The dial map: turning k moves zero and infinity through time", loc="left")
fig.tight_layout(); fig.savefig("figures/2-dial-map-zero-one-infinity.png", dpi=150); plt.close(fig)

# ---------------------------------------------------------------- 3. geometric and dynamic, side by side
fig, axs = plt.subplots(2, 2, figsize=(10.5, 7.6))
# A geometric, one step: a stretch about the wall (k = 1) and a slide (k = 0). Drawn between two parallel lines
# (before, after), the arrows of a stretch all point back to one centre, the wall; a slide's arrows are parallel,
# so their centre is at infinity.
ax = axs[0, 0]
a = 0.5
xs = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
for k, y0 in ((1.0, 2.0), (0.0, 4.0)):
    ax.hlines([y0, y0 + 1], -1.6, 3.6, color="0.75", lw=1)
    ax.text(3.65, y0 - 0.05, "before", fontsize=7, color="0.4"); ax.text(3.65, y0 + 0.95, "after", fontsize=7, color="0.4")
    m = 1 + k * a
    for x in xs:
        x2 = law(a, x, k)
        ax.annotate("", (x2, y0 + 1), (x, y0), arrowprops=dict(arrowstyle="->", color=col(k), lw=1.4))
        if k:   # extend back: every arrow passes the centre (wall, y0 - 1/(m - 1))
            ax.plot([x, -1 / k], [y0, y0 - 1 / (m - 1)], color=col(k), lw=0.6, ls="--")
    if k:
        ax.plot([-1 / k], [y0 - 1 / (m - 1)], "s", color="0.2")
        ax.text(-1 / k + 0.1, y0 - 1 / (m - 1) - 0.05, "centre = the wall −1/k", fontsize=8)
        ax.text(-1.6, y0 + 1.2, "k = 1: a stretch by m = 1 + k·a about the wall", fontsize=8.5)
    else:
        ax.text(-1.6, y0 + 1.2, "k = 0: a slide by a; the centre is at infinity", fontsize=8.5)
ax.set_xlim(-1.7, 4.2); ax.set_ylim(-0.3, 5.5); ax.set_yticks([])
ax.set_title("A. Geometric, one step: x ↦ a ∘ₖ x (a = 1/2)", loc="left", fontsize=10)
# B geometric, at a point: the rungs prod(1 - j k)
ax = axs[0, 1]
n = np.arange(6)
for i, k in enumerate([1.0, 0.5, 0.0, -0.5, -1.0]):
    vals = [rung(j, k) for j in n]
    ax.bar(n + (i - 2) * 0.16, vals, width=0.16, color=col(k), label=f"k = {k:g}")
ax.set_yscale("symlog", linthresh=1); ax.set_xticks(n, ["height", "slope", "bend", "3rd", "4th", "5th"])
ax.set_ylabel("n-th rung at t = 0: ∏(1 − j·k)"); ax.legend(fontsize=8, frameon=False, ncol=2)
ax.set_title("B. Geometric, at a point: the curve's rungs (Taylor jet)", loc="left", fontsize=10)
# C dynamic, many steps: compounding a = 1/4, distance from the wall multiplies
ax = axs[1, 0]
steps = np.arange(0, 9)
for k in (1.0, 0.0, -1.0):
    a = 0.25
    vals = [wpow(a, s, k) for s in steps]
    ax.step(steps, vals, where="post", color=col(k), lw=1.8, label=f"k = {k:g}: " +
            ("×(1 + k·a) from the wall" if k else "+a each step"))
    ax.plot(steps, vals, "o", color=col(k), ms=3)
ax.axhline(-1, color="0.3", ls=":", lw=1); ax.text(0.1, -0.9, "wall at k = 1", fontsize=8)
ax.set_xlabel("steps n"); ax.set_ylabel("a ∘ₖ a ∘ₖ … (n times)")
ax.legend(fontsize=8, frameon=False); ax.set_ylim(-1.2, 4.2)
ax.set_title("C. Dynamic, step by step: compounding", loc="left", fontsize=10)
# D dynamic, the flow: speed against size, y' = y^(1-k)
ax = axs[1, 1]
ys = np.logspace(-1, 1.3, 50)
for k in KS:
    ax.loglog(ys, ys ** (1 - k), color=col(k), lw=1.6, label=f"k = {k:.2g}: speed = size^{1 - k:.2g}")
ax.set_xlabel("size y"); ax.set_ylabel("speed dy/dt")
ax.legend(fontsize=7, frameon=False)
ax.set_title("D. Dynamic, the flow: dy/dt = y^(1 − k)", loc="left", fontsize=10)
fig.suptitle("3. The same curve seen two ways: geometric (top) and dynamic (bottom)", x=0.01, ha="left", fontsize=12)
fig.tight_layout(); fig.savefig("figures/3-geometric-and-dynamic.png", dpi=150); plt.close(fig)

# ---------------------------------------------------------------- 4. where they meet
fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.4))
ax = axs[0]
k = -0.5; ts = np.linspace(-3, 3.2, 600)
yt = Zv(ts, k); yt[ts >= 2 - 1e-3] = np.nan
ax.plot(ts, yt, color="k", lw=2.4, label="the flow's curve")
for N, c in ((2, "#fdae61"), (4, "#f46d43"), (12, "#d73027"), (300, "#a50026")):
    ax.plot(ts, [taylor(x, k, N) for x in ts], color=c, lw=1, label=f"series, {N} rungs")
ax.axvspan(-2, 2, color="#e0f3f8", zorder=0)
ax.axvline(2, color="0.3", ls=":"); ax.text(2.05, 7.3, "wall t = 2", fontsize=8)
ax.text(-1.9, 7.3, "inside |t| < 2 the rungs\nat t = 0 rebuild the curve", fontsize=8)
ax.set_ylim(-2, 8); ax.set_xlabel("time t"); ax.set_ylabel("size"); ax.legend(fontsize=8, frameon=False, loc="center left")
ax.set_title("A. k = −1/2: the series reaches exactly to the wall", loc="left", fontsize=10)
ax = axs[1]
kk = np.linspace(-2, 2, 801); kk = kk[np.abs(kk) > 0.05]
ax.plot(kk, 1 / np.abs(kk), color="0.2", lw=1.8, label="radius of the series = |wall| = 1/|k|")
for m in (1, 2, 3, 4):
    ax.plot([1 / m], [1 / (1 / m)], "o", mfc="white", mec="k"); ax.annotate("", (1 / m, 9.6), (1 / m, m + 0.3),
                                                                          arrowprops=dict(arrowstyle="->", lw=0.7))
ax.text(1.08, 6.0, "k = 1/m (open dots):\na polynomial, the series\nstops, it reaches everywhere", fontsize=8)
ax.text(-1.95, 9.0, "k = 0: e^t, the series reaches\neverywhere: no wall", fontsize=8, color=col(0.0))
ax.set_ylim(0, 10); ax.set_xlabel("dial k"); ax.set_ylabel("how far the series reaches from t = 0")
ax.legend(fontsize=8, frameon=False, loc="lower center")
ax.set_title("B. Every k: the geometric jet knows the dynamic wall", loc="left", fontsize=10)
fig.suptitle("4. Where the two views meet", x=0.01, ha="left", fontsize=12)
fig.tight_layout(); fig.savefig("figures/4-where-they-meet.png", dpi=150); plt.close(fig)

# ---------------------------------------------------------------- 5. compounding more often (issue #20)
fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.2))
ax = axs[0]
for N, c in ((1, "#c6dbef"), (2, "#9ecae1"), (4, "#6baed6"), (12, "#3182bd"), (365, "#08519c")):
    xs = np.arange(N + 1) / N
    vals = [1 + wpow(1.0 / N, j, 1.0) for j in range(N + 1)]
    ax.step(xs, vals, where="post", color=c, lw=1.4, label=f"{N} slices: {vals[-1]:.4f}")
ax.plot(np.linspace(0, 1, 100), np.exp(np.linspace(0, 1, 100)), "k--", lw=1, label="e^t (k = 0 flow)")
ax.set_xlabel("time (one unit, cut into slices)"); ax.set_ylabel("1 + (1/N ∘₁ 1/N ∘₁ …)")
ax.legend(fontsize=8, frameon=False); ax.set_title("A. One unit at 100%, compounded N times", loc="left", fontsize=10)
ax = axs[1]
Ns = np.unique(np.logspace(0, 6, 40).astype(int))
r = 0.05
gaps = [(math.exp(r) - 1) - compound(r, N, 1.0) for N in Ns]
ax.loglog(Ns, gaps, "o", color="#08519c", ms=4, label="e^r − 1 − ((1 + r/N)^N − 1)")
ax.loglog(Ns, r * r * math.exp(r) / (2 * Ns), "k-", lw=0.8, label="r²e^r/(2N)")
for N, lab in ((12, "monthly"), (365, "daily")):
    ax.annotate(lab, (N, (math.exp(r) - 1) - compound(r, N, 1.0)), (N * 3, 3e-4 if N == 12 else 1.2e-5),
                arrowprops=dict(arrowstyle="->"), fontsize=8)
ax.set_xlabel("slices N"); ax.set_ylabel("gap to continuous growth")
ax.legend(fontsize=8, frameon=False); ax.set_title("B. r = 5%: the gap shrinks like 1/N", loc="left", fontsize=10)
fig.suptitle("5. Compounding more often closes on e^r − 1 (issue #20)", x=0.01, ha="left", fontsize=12)
fig.tight_layout(); fig.savefig("figures/5-compounding-to-e.png", dpi=150); plt.close(fig)

# ---------------------------------------------------------------- 6. what it explains: reaction orders and world population
fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.4))
ax = axs[0]
ts = np.linspace(0, 4, 400)
for order in (0.0, 0.5, 1.0, 2.0):
    k = 1 - order
    ax.plot(ts, [Z(-x, k) if (k <= 0 or x <= 1 / k) else 0 for x in ts], color=col(k), lw=1.8,
            label=f"order {order:g}  (k = {k:g})")
    if k > 0:
        ax.plot([1 / k], [0], "o", color=col(k))
ax.text(1.05, 0.06, "empties at t = 1/k:\nthe wall", fontsize=8)
ax.set_xlabel("time (rate constant 1)"); ax.set_ylabel("fraction left"); ax.legend(fontsize=8, frameon=False)
ax.set_title("A. Decay of order n is the dial at k = 1 − n", loc="left", fontsize=10)
ax = axs[1]
T, p, C, rms = fit_hyperbolic(POP_YEARS, POP_BILLIONS, t_max=1960)
yrs = np.linspace(1700, T - 3, 400)
ax.plot(yrs, C * (T - yrs) ** p, color="#b2182b", lw=1.6, label=f"fit to 1750–1960: k = {1 / p:.2f}, wall {T:.0f}")
ax.plot(POP_YEARS[:6], POP_BILLIONS[:6], "ko", ms=5, label="fitted (UN 2015 estimates)")
ax.plot(POP_YEARS[6:], POP_BILLIONS[6:], "o", mfc="white", mec="k", ms=5, label="after 1960: the curve misses")
ax.set_ylim(0, 14); ax.set_xlim(1700, 2045)
ax.set_xlabel("year"); ax.set_ylabel("world population (billions)"); ax.legend(fontsize=8, frameon=False, loc="upper left")
ins = ax.inset_axes([0.1, 0.3, 0.36, 0.3])
lk = local_k(POP_YEARS, POP_BILLIONS)
ins.plot([a for a, _ in lk], [b for _, b in lk], "o-", color="0.3", ms=3)
ins.axhline(0, color="k", lw=0.6); ins.set_title("dial k read off the data (below 0: speeding up)", fontsize=7)
ins.tick_params(labelsize=6)
ax.set_title("B. Population rode the blow-up side, then the dial turned", loc="left", fontsize=10)
fig.suptitle("6. What the dial explains that it wasn't built for", x=0.01, ha="left", fontsize=12)
fig.tight_layout(); fig.savefig("figures/6-reactions-and-population.png", dpi=150); plt.close(fig)
print("figures written")
