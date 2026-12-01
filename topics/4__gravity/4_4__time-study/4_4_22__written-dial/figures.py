# Pictures for 4.4.22 (the written dial). numpy + matplotlib.
import random
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.colors import SymLogNorm

BLUE, ORANGE, GREEN, GREY, MAG = "#1f77b4", "#ff7f0e", "#2ca02c", "#888888", "#c2185b"
def comp(f, g): return (f[0] * g[0], f[0] * g[1] + f[1])
def undo(f): return (1 / f[0], -f[1] / f[0])

# ---------------------------------------------------------------- gd1: the dial of a composite is a weighted mean
fig, axs = plt.subplots(1, 2, figsize=(12, 5.2))
ax = axs[0]
x = np.linspace(-6, 4, 200)
k1, a1, k2, a2 = 0.5, 1.0, 0.25, 2.0
f = (1 + k1 * a1, a1); g = (1 + k2 * a2, a2); c = comp(g, f); k3 = (c[0] - 1) / c[1]
for (m, b), col, lab, k in ((f, BLUE, "f: dial k1 = 0.5", k1), (g, ORANGE, "g: dial k2 = 0.25", k2), (c, MAG, f"g after f: dial {k3:.3f}", k3)):
    ax.plot(x, m * x + b, color=col, lw=2, label=lab)
    w = -1 / k; ax.plot([w], [w], "o", color=col, ms=8)
ax.plot(x, x, color=GREY, ls=":", lw=1, label="y = x (a wall is where a map meets it)")
ax.set_xlim(-6, 4); ax.set_ylim(-6, 6); ax.axhline(0, color=GREY, lw=0.5); ax.axvline(0, color=GREY, lw=0.5)
ax.set_xlabel("x"); ax.set_ylabel("y"); ax.legend(fontsize=8, loc="upper left")
ax.set_title("A. Two maps y = mx + b on different dials, and their composite.\nEach dot is a wall, at x = -1/k; the composite has its own", fontsize=10)

ax = axs[1]
random.seed(1); us, vs = [], []
for _ in range(1500):
    k1, k2, a1, a2 = [random.uniform(-2, 2) for _ in range(4)]
    m1, m2 = 1 + k1 * a1, 1 + k2 * a2
    w1, w2 = m2 * a1, a2
    if abs(w1 + w2) < 0.05 or abs(k1 - k2) < 0.05: continue
    k3 = (m1 * m2 - 1) / (w1 + w2)
    us.append(w1 / (w1 + w2)); vs.append((k3 - k2) / (k1 - k2))
us, vs = np.array(us), np.array(vs); keep = (abs(us) < 3) & (abs(vs) < 3)
ax.axvspan(0, 1, color=GREEN, alpha=0.08)
ax.plot(us[keep], vs[keep], ".", color=MAG, ms=3)
ax.plot([-3, 3], [-3, 3], color=GREY, lw=0.8)
ax.set_xlim(-2, 3); ax.set_ylim(-2, 3)
ax.set_xlabel("share of the composite's intercept that came from f:  w1/(w1 + w2),  w1 = m2 a1, w2 = a2")
ax.set_ylabel("where the composite's dial sits:  (k3 - k2)/(k1 - k2)")
ax.text(0.5, -1.5, "inside [0, 1]: between the two dials", ha="center", fontsize=9, color=GREEN)
ax.set_title("B. 1500 random pairs: every point on the diagonal. The composite's dial is\nthe two dials averaged by what each value put in (D1)", fontsize=10)
fig.tight_layout(); fig.savefig("figures/gd1_the_dial_is_a_mean.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- gd2: the dial field written by the log
n, T = 81, 50
def bump(x, c, h): return 1 + h * np.exp(-((x - c) / 2.0) ** 2)
def run(b0, b1):
    i = np.arange(n)
    m = lambda t: bump(i - t, 36, 1.5) * bump(i + t, 44, 2.0)     # climb: one left-mover and one right-mover
    rows = [list(zip(m(0), b0)), list(zip(m(1), b1))]
    for t in range(1, T):
        p, c = rows[-2], rows[-1]
        rows.append([comp(comp(c[j - 1], undo(p[j])), c[(j + 1) % n]) for j in range(n)])
    return rows
def dials(rows): return np.array([[(f[0] - 1) / f[1] for f in r] for r in rows])
rng = np.random.default_rng(3)
A = run(np.ones(n), np.ones(n)); B = run(rng.uniform(0.5, 2, n), rng.uniform(0.5, 2, n))
fig, axs = plt.subplots(1, 3, figsize=(15, 5.4))
for ax, rows, title in ((axs[0], A, "A. Flat start (every entry a shift, intercept 1)\nwith one bump of climb"),
                        (axs[1], B, "B. The same climb, random intercepts:\nthe same cells are curved, by other amounts")):
    D = dials(rows)
    im = ax.imshow(D, origin="lower", cmap="RdBu_r", norm=SymLogNorm(1e-3, vmin=-3, vmax=3), aspect="auto")
    ax.set_xlabel("cell i"); ax.set_ylabel("row t (writes)"); ax.set_title(title, fontsize=10)
    ax.plot([36, 36 - T], [0, T], color=GREY, ls=":", lw=1); ax.plot([44, 44 + T], [0, T], color=GREY, ls=":", lw=1)
    ax.set_xlim(0, n - 1)
fig.colorbar(im, ax=axs[:2], shrink=0.8, label="dial k = (m - 1)/b  (white: k = 0, flat)")
ax = axs[2]
mA = np.array([[f[0] for f in r] for r in A]); mB = np.array([[f[0] for f in r] for r in B])
ax.plot(np.arange(len(A)), np.abs(mA - mB).max(axis=1), color=BLUE, lw=2, label="largest slope difference, A vs B")
ax.plot(np.arange(len(A)), np.abs(dials(A) - dials(B)).max(axis=1), color=MAG, lw=2, label="largest dial difference, A vs B")
ax.set_yscale("symlog", linthresh=1e-12); ax.set_xlabel("row t"); ax.legend(fontsize=8)
ax.set_title("C. The climbs of A and B agree to rounding at every row;\nthe dials don't. The climb runs by itself (D5)", fontsize=10)
fig.savefig("figures/gd2_the_dial_written_by_the_log.png", dpi=130, bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- gd3: one-way, and reversal needs a mirror
fig, axs = plt.subplots(1, 2, figsize=(13, 5.0))
ax = axs[0]; ax.set_xlim(0, 10); ax.set_ylim(0, 7); ax.set_axis_off()
def box(x, y, w, h, text, col):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.15", facecolor=col, alpha=0.18, edgecolor=col))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=9)
box(0.4, 4.4, 3.6, 1.8, "climb (slopes m)\nlifts multiply, so they obey\nthe 4.4.20 wave log by themselves", BLUE)
box(0.4, 0.6, 3.6, 1.8, "values (intercepts b)\nride on the climb:\nlinear, driven by the slopes", ORANGE)
box(6.0, 2.5, 3.6, 1.8, "dial k = (m - 1)/b\nflat (k = 0) exactly where m = 1", MAG)
for (x0, y0), (x1, y1) in (((4.2, 5.3), (5.9, 3.7)), ((4.2, 1.5), (5.9, 3.1)), ((2.2, 4.3), (2.2, 2.5))):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="->", mutation_scale=16, color="k", lw=1.4))
ax.add_patch(FancyArrowPatch((6.0, 4.1), (4.2, 5.7), arrowstyle="->", mutation_scale=16, color=GREY, lw=1.2, ls="--"))
ax.text(4.75, 5.55, "X", fontsize=18, color=MAG, ha="center", va="center", weight="bold")
ax.text(5.0, 6.6, "the dial never feeds back into the climb", ha="center", fontsize=9, color=MAG)
ax.set_title("A. What drives what in the log written on whole maps (D5)", fontsize=10)
ax = axs[1]; ax.set_axis_off()
rows = [["sandwich rule\nL(t+1) = L_left o undo(L(t-1)) o L_right", "no", "yes", "yes"],
        ["one-sided rule\nL(t+1) = L_left o L_right o undo(L(t-1))", "no", "no", "yes"]]
tb = ax.table(cellText=rows, colLabels=["write rule", "rows reversed", "reversed +\nevery entry undone", "reversed, undone\n+ left-right mirror"],
              loc="center", cellLoc="center", colWidths=[0.46, 0.16, 0.19, 0.19])
tb.auto_set_font_size(False); tb.set_fontsize(9); tb.scale(1, 3.2)
for (r, c), cell in tb.get_celld().items():
    if r > 0 and c > 0: cell.set_facecolor("#e8f5e9" if cell.get_text().get_text() == "yes" else "#fdecea")
ax.set_title("B. Is the backward record a record of the same rule? (D9)\nEither way some reversal works, so neither rule has an arrow", fontsize=10)
fig.tight_layout(); fig.savefig("figures/gd3_one_way_and_the_mirror.png", dpi=130); plt.close(fig)
print("figures written")
