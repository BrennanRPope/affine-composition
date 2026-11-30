# Pictures for page 4.4.19 (append-only log). Run: python3 figures.py  (numpy, matplotlib)
import math, random
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle

random.seed(20261130)
GREEN, BLUE, ORANGE, MAG, GREY = "#2e8b57", "#1f6fb4", "#e07b00", "#b0308a", "#888888"

# same carriers as checks.py (floats are fine for pictures)
N = 200
starts = np.array([random.randint(0, 999) / 100000 for _ in range(N)])
vels = np.array([random.randint(1, 999982) / 999983 for _ in range(N)])
X0 = np.concatenate([starts, starts]); V = np.concatenate([vels, -vels])
def where(t): return (X0 + t * V) % 1
def coarse(ps, bins=20):
    c, _ = np.histogram(ps, bins=bins, range=(0, 1)); p = c[c > 0] / len(ps)
    return float(-(p * np.log(p)).sum())

# ---------- Figure 1: the idea in one picture ----------
fig, axs = plt.subplots(1, 3, figsize=(15, 4.8))
for ax in axs: ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")

ax = axs[0]; ax.set_title("1. Reality writes a log\n(every law step can be undone)", fontsize=12)
for i in range(6):
    col = BLUE if i < 5 else ORANGE
    ax.add_patch(FancyBboxPatch((0.4 + i * 1.5, 6.2), 1.2, 1.2, boxstyle="round,pad=0.05", fc=col, alpha=0.25 if i < 5 else 0.5, ec=col))
    ax.text(1.0 + i * 1.5, 6.8, f"a{i+1}" if i < 5 else "a6\nnew", ha="center", va="center", fontsize=10)
ax.annotate("", xy=(9.7, 7.75), xytext=(0.4, 7.75), arrowprops=dict(arrowstyle="->", color=GREY))
ax.text(5, 7.95, "write forward: append one step (cheap)", ha="center", fontsize=9.5, color=GREY)
ax.add_patch(FancyBboxPatch((3.4, 1.2), 3.2, 1.6, boxstyle="round,pad=0.05", fc=GREEN, alpha=0.25, ec=GREEN))
ax.text(5, 2.0, "snapshot a1∘a2∘…∘a6\none element: the state", ha="center", va="center", fontsize=9.5)
for i in range(6):
    ax.annotate("", xy=(5, 2.95), xytext=(1.0 + i * 1.5, 6.1), arrowprops=dict(arrowstyle="-", color=GREEN, alpha=0.4))
ax.text(5, 0.35, "the snapshot keeps the state, drops the path\n(an array that overwrites; the log keeps both)", ha="center", fontsize=9, color=GREEN)
ax.text(5, 9.0, "y = m x + b,  m = 1 + k·a,  b = a\nundo: a⁻¹ = −a/(1 + k·a)", ha="center", fontsize=10)

ax = axs[1]; ax.set_title("2. The entries scatter\n(entropy is the scattering itself)", fontsize=12)
rng = np.random.default_rng(3)
ang = rng.uniform(0, 2 * np.pi, 160); rad = np.sqrt(rng.uniform(0, 1, 160))
ax.scatter(1.6 + 0.35 * rad * np.cos(ang), 5 + 0.35 * rad * np.sin(ang), s=6, c=BLUE)
ax.text(1.6, 3.2, "start:\nclumped,\nlow entropy", ha="center", fontsize=9)
far = rng.uniform(0, 1, 160)
ax.scatter(3.6 + 6.0 * far, 1.5 + 7.0 * rng.uniform(0, 1, 160), s=6, c=BLUE, alpha=0.7)
ax.annotate("", xy=(3.4, 5.0), xytext=(2.2, 5.0), arrowprops=dict(arrowstyle="->", lw=2, color=GREY))
ax.text(6.6, 9.3, "later: spread through everything,\nhigh entropy", ha="center", fontsize=9)
ax.text(5, 0.3, "every dot is still there, still distinct, still undoable:\na perfect record nobody can read back", ha="center", fontsize=9, color=MAG)

ax = axs[2]; ax.set_title("3. A view is the index\n(it reads one slice back)", fontsize=12)
ax.scatter(0.5 + 9.0 * rng.uniform(0, 1, 140), 1.6 + 6.6 * rng.uniform(0, 1, 140), s=6, c=GREY, alpha=0.5)
ax.add_patch(Circle((5, 5), 1.6, fc="none", ec=ORANGE, lw=2.5))
ax.scatter(5 + 0.3 * rad[:40] * np.cos(ang[:40]), 5 + 0.3 * rad[:40] * np.sin(ang[:40]), s=10, c=ORANGE)
ax.text(5, 9.0, "view y = x − v·t\n(a law element, k = 0)", ha="center", fontsize=10, color=ORANGE, bbox=dict(fc="white", ec="none"))
ax.text(5, 0.3, "the view matches one group's steps, so that group\nreads as ordered again; the rest stays scattered", ha="center", fontsize=9, color=ORANGE)
fig.suptitle("Hypothesis: reality keeps an append-only log; time's arrow is how hard it is to read back", fontsize=13, color=MAG)
fig.tight_layout(); fig.savefig("figures/al1_log_scatter_view.png", dpi=130); plt.close(fig)

# ---------- Figure 2: scattering on a loop, entropy both ways, record kept ----------
fig = plt.figure(figsize=(14, 5.2))
gs = fig.add_gridspec(4, 2, width_ratios=[1.1, 1])
for row, t in enumerate([0, 0.01, 0.05, 0.5]):
    ax = fig.add_subplot(gs[row, 0])
    ax.hist(where(t), bins=100, range=(0, 1), color=BLUE)
    ax.set_xlim(0, 1); ax.set_yticks([]); ax.set_ylabel(f"t = {t}", rotation=0, ha="right", va="center")
    for b in np.linspace(0, 1, 21): ax.axvline(b, color=GREY, lw=0.3)
    ax.text(1.01, 0.5, f"S = {abs(coarse(where(t))):.2f}", transform=ax.transAxes, va="center", fontsize=9)
    if row < 3: ax.set_xticks([])
    else: ax.set_xlabel("position on the loop (grey lines: the 20 bins a coarse view can tell apart)")
    if row == 0: ax.set_title("400 carriers, each with its own law step (k = 0 shift), on a loop of length 1")
ax = fig.add_subplot(gs[:, 1])
ts = np.linspace(-0.3, 0.3, 241)
ax.plot(ts, [coarse(where(t)) for t in ts], color=BLUE, lw=2, label="coarse entropy (what a 20-bin view sees)")
ax.axhline(math.log(20), color=GREY, ls=":", label="maximum, ln 20")
ax.axhline(3.4, color=GREEN, lw=2, label="the exact record: 400 distinct positions and steps,\nall kept (constant; drawn as a level, not to scale)")
ax.set_ylim(-0.1, 4.9); ax.set_xlabel("time t (negative = before the clumped moment)")
ax.set_ylabel("entropy (nats)")
ax.set_title("Entropy rises away from the clump in both directions;\nthe record underneath never changes")
ax.legend(loc="upper center", fontsize=8.5)
fig.tight_layout(); fig.savefig("figures/al2_scatter_entropy.png", dpi=130); plt.close(fig)

# ---------- Figure 3: reading back ----------
def fidelity(t, d):
    p = (X0 + t * V) % 1; vr = np.round(V * 10**d) / 10**d; q = (p - t * vr) % 1
    err = np.minimum(np.abs(q - X0), 1 - np.abs(q - X0)); return float((err < 0.01).mean())
fig, axs = plt.subplots(1, 2, figsize=(13, 4.6))
ax = axs[0]; tt = np.unique(np.logspace(0, 3.5, 200).astype(int))
for d, c in [(2, ORANGE), (3, MAG), (4, BLUE)]:
    ax.plot(tt, [fidelity(t, d) for t in tt], color=c, lw=2, label=f"steps known to {d} digits")
ax.axhline(1, color=GREEN, lw=2, ls="--", label="steps known exactly (the full index)")
ax.set_xscale("log"); ax.set_xlabel("time t before undoing"); ax.set_ylabel("share of carriers back in their start bin")
ax.set_title("Undoing needs the whole record: each digit buys ~10× more time")
ax.legend(fontsize=9)
ax = axs[1]; t = 100.0; p = where(t)
sl = np.arange(0, 400, 4); back = (p[sl] - t * V[sl]) % 1; rest = np.delete(p, sl)
ax.hist(rest, bins=100, range=(0, 1), color=GREY, alpha=0.6, label=f"300 carriers, no index: S = {coarse(rest):.2f}")
ax.hist(back, bins=100, range=(0, 1), color=ORANGE, label=f"100 carriers read back with their steps: S = {abs(coarse(back)):.2f}")
ax.set_xlim(0, 1); ax.set_xlabel("position on the loop at t = 100"); ax.set_yticks([])
ax.set_title("An index for a slice reads that slice back")
ax.legend(fontsize=9, loc="upper right")
fig.tight_layout(); fig.savefig("figures/al3_reading_back.png", dpi=130); plt.close(fig)
print("wrote figures/al1_log_scatter_view.png, al2_scatter_entropy.png, al3_reading_back.png")

# ---------- Figure 4: many event streams, regular and chaotic ----------
import json
D = json.load(open("results.json"))["depth"]
rng = np.random.default_rng(7)
P0 = np.c_[0.3 + 0.08 * rng.random(600), 0.3 + 0.08 * rng.random(600)]
def run(M, P, t):
    for _ in range(t): P = (P @ np.array(M).T) % 1
    return P
fig = plt.figure(figsize=(15, 6))
gs = fig.add_gridspec(2, 4, width_ratios=[1, 1, 1, 1.6])
for r, (M, name, col) in enumerate([([[1, 1], [0, 1]], "regular stream (shear)\nA = [[0,1],[0,0]]", GREEN),
                                     ([[2, 1], [1, 1]], "chaotic stream (cat map)\nA = [[1,1],[1,0]]", ORANGE)]):
    for c, t in enumerate([0, 3, 8]):
        ax = fig.add_subplot(gs[r, c]); P = run(M, P0, t)
        ax.scatter(P[:, 0], P[:, 1], s=1.5, c=col); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
        ax.set_xticks([]); ax.set_yticks([]); ax.set_aspect("equal"); ax.set_title(f"t = {t}", fontsize=10)
        if c == 0: ax.set_ylabel(name, fontsize=9.5, color=col)
ax = fig.add_subplot(gs[:, 3])
d = np.array(D["d"])
ax.plot(D["cat_lose_t"], d, "o-", color=ORANGE, label="chaotic (cat map): about 1.39 digits per step,\nits Kolmogorov–Sinai entropy")
ax.plot(D["cat_back_lose_t"], d, "x--", color=ORANGE, alpha=0.6, label="the same stream replayed backward")
ax.plot(D["shear_lose_t"], d, "s-", color=GREEN, label="regular (shear): one more digit\neach time the replay doubles")
ax.set_xscale("log"); ax.set_xlabel("steps replayed before the replay leaves the true cell")
ax.set_ylabel("binary digits of the start the reader holds")
ax.set_title("Piecing a stream back together: the cost of rerunning it")
ax.legend(fontsize=9, loc="lower right")
fig.suptitle("Many event streams, each a chain of law steps y = (I + A)x on the torus", fontsize=12)
fig.tight_layout(); fig.savefig("figures/al4_regular_and_chaotic_streams.png", dpi=130); plt.close(fig)
print("wrote figures/al4_regular_and_chaotic_streams.png")
