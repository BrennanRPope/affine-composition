# Pictures for 3.3.3 (entanglement against the axioms). Reads results.json from checks.py; recomputes the sync field.
import json, math
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scipy.sparse as sp, scipy.sparse.linalg as spla

R = json.load(open("results.json"))
BLUE, ORANGE, GREY, RED, GREEN, PURPLE = "#2b6cb0", "#dd6b20", "#8a8a8a", "#c53030", "#2f855a", "#6b46c1"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
T2 = 2 * math.sqrt(2)

# ---- en1: the answer in one picture
fig, ax = plt.subplots(figsize=(10, 5.2))
rows = [
    ("Axioms as they stand:\nshared start, sharp reading", R["E1"]["S_sharp"], GREY, ""),
    ("Axioms as they stand:\nshared start, half-turn reading", R["E1"]["S_soft"], GREY, ""),
    ("Common descent\n(evolution's tree)", 2.0, GREY, ""),
    ("Selection, misses counted", R["E11"]["S_all"], GREY, "kept only survivors: 2.83"),
    ("Writing the future\n(needs 0.046 bits by hand)", T2, ORANGE, "superdeterminism"),
    ("One cell in two places,\nhalf-turn reading", R["E4"]["S"], BLUE, "sends nothing"),
    ("One cell, sharp reading", 4.0, RED, "sends messages on a\nlopsided pair"),
    ("Measured: Hensen 2015", 2.42, GREEN, "± 0.20"),
]
y = np.arange(len(rows))[::-1]
for yi, (lab, v, c, note) in zip(y, rows):
    ax.barh(yi, v, color=c, alpha=0.85)
    ax.text(v + (0.25 if "Hensen" in lab else 0.05), yi, f"{v:.2f}" + (f"  {note}" if note else ""), va="center", fontsize=9)
ax.errorbar([2.42], [y[-1]], xerr=[0.20], color="k", capsize=4)
ax.axvline(2, color="k", lw=1, ls="--"); ax.axvline(T2, color=BLUE, lw=1, ls=":")
ax.text(2, len(rows) - 0.35, "Bell's 2", ha="center", fontsize=9)
ax.text(T2, len(rows) - 0.35, "2√2", ha="center", fontsize=9, color=BLUE)
ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=9)
ax.set_xlim(0, 5); ax.set_xlabel("best |CHSH| (how strongly the pair agrees across settings)")
ax.set_title("Entanglement doesn't fall out of the axioms as they stand; one cell in two places does", fontsize=11)
fig.tight_layout(); fig.savefig("figures/en1_answer.png", dpi=150); plt.close(fig)

# ---- en2: matching traits vs the curve
g = np.linspace(0, math.pi, 200)
fig, ax = plt.subplots(figsize=(8, 4.6))
ax.plot(np.degrees(g), -1 + 2 * g / math.pi, color=GREY, lw=2, label="common descent / shared start (Bell's straight line)")
ax.plot(np.degrees(g), -np.cos(g) / 3, color=GREY, lw=1.5, ls="--", label="shared start, half-turn reading at each end")
ax.plot(np.degrees(g), -np.cos(g), color=BLUE, lw=2.5, label="one cell in two places (quantum)")
ax.plot(np.degrees(g), -np.sign(np.cos(g)), color=RED, lw=1, ls=":", label="one cell, sharp reading (too strong)")
ax.scatter([45, 135], [-math.cos(math.pi / 4), math.cos(math.pi / 4)], color=BLUE, zorder=5)
ax.scatter([45, 135], [-0.5, 0.5], color=GREY, zorder=5)
ax.annotate("same settings: all models agree\n(matching traits)", (0, -1), (20, -0.55), arrowprops=dict(arrowstyle="->"), fontsize=9)
ax.annotate("in between they part:\n−0.71 vs −0.50 at 45°", (45, -0.6), (60, -0.95), arrowprops=dict(arrowstyle="->"), fontsize=9)
ax.set_xlabel("angle between the two settings (degrees)"); ax.set_ylabel("correlation E")
ax.legend(fontsize=8, loc="lower right"); ax.set_title("Shared ancestry gets the matches right and the curve wrong", fontsize=11)
fig.tight_layout(); fig.savefig("figures/en2_curve.png", dpi=150); plt.close(fig)

# ---- en3: two kinds of neighbour
NG = 61; C0 = NG // 2
def gidx(i, j): return i * NG + j
edges = [(gidx(i, j), gidx(i + 1, j)) for i in range(NG - 1) for j in range(NG)] + \
        [(gidx(i, j), gidx(i, j + 1)) for i in range(NG) for j in range(NG - 1)]
def lap(E):
    r, c, v = [], [], []
    for a, b in E: r += [a, b, a, b]; c += [b, a, a, b]; v += [-1, -1, 1, 1]
    return sp.csr_matrix((v, (r, c)), shape=(NG * NG, NG * NG))
border = np.array([gidx(i, j) for i in range(NG) for j in range(NG) if i in (0, NG - 1) or j in (0, NG - 1)])
inner = np.setdiff1d(np.arange(NG * NG), border)
def field(E):
    Lm = lap(E)[inner][:, inner].tocsc(); rhs = np.zeros(len(inner)); rhs[np.searchsorted(inner, gidx(C0, C0))] = 1
    U = np.zeros(NG * NG); U[inner] = spla.spsolve(Lm, rhs); return U.reshape(NG, NG)
lrng = np.random.default_rng(11); far = []
while len(far) < 6:
    p1, p2 = lrng.integers(3, NG - 3, size=2), lrng.integers(3, NG - 3, size=2)
    if abs(p1 - p2).sum() > 30: far.append((tuple(p1), tuple(p2)))
U0 = field(edges); U1 = field(edges + [(gidx(*a), gidx(*b)) for a, b in far])
fig, axs = plt.subplots(1, 3, figsize=(13, 4.2))
cone = np.array(R["E1"]["cone"])
axs[0].imshow(cone, origin="lower", aspect="auto", cmap="Blues", extent=[-0.5, cone.shape[1] - 0.5, -0.5, cone.shape[0] - 0.5])
axs[0].set_xlabel("cell along the chain (Alice nudges cell 0)"); axs[0].set_ylabel("ticks")
axs[0].set_title("A: neighbour sync spreads one hop a tick\n(white: exactly untouched)", fontsize=10)
rel = (U1 - U0) / np.maximum(U0, 1e-12); rel[U0 <= 0] = 0
im = axs[1].imshow(rel * 100, origin="lower", cmap="RdBu_r", vmin=-60, vmax=60)
for a, b in far: axs[1].plot([a[1], b[1]], [a[0], b[0]], color="k", lw=1)
axs[1].plot(C0, C0, "k*", ms=10)
plt.colorbar(im, ax=axs[1], label="change in the sync field (%)")
axs[1].set_title("B: six long threads that sync like short ones\nreshape gravity around a mass (★)", fontsize=10)
axs[1].set_xticks([]); axs[1].set_yticks([])
r = np.arange(1, 28)
axs[2].plot(r, R["E3"]["radial"], color=BLUE, lw=2, label="space only, or with long account threads (identical)")
axs[2].plot(r, R["E3"]["radial_sync"], color=RED, lw=1.5, ls="--", label="with long threads that sync")
axs[2].set_xlabel("distance from the mass (cells)"); axs[2].set_ylabel("sync field")
axs[2].legend(fontsize=8); axs[2].set_title("C: threads that carry no sync leave\nlight bending and Mercury as they were", fontsize=10)
fig.tight_layout(); fig.savefig("figures/en3_two_threads.png", dpi=150); plt.close(fig)

# ---- en4: what caps the cell at 2 sqrt 2
cap = R["E5"]["cap"]; sig = R["E5"]["signal_lopsided"]
ps = sorted(float(k) for k in cap)
fig, axs = plt.subplots(1, 2, figsize=(10, 4))
axs[0].plot(ps, [cap[str(p) if str(p) in cap else f"{p}"] for p in ps], "o-", color=PURPLE)
axs[0].axhline(T2, color=BLUE, ls=":"); axs[0].axhline(2, color="k", ls="--")
axs[0].scatter([1.0], [cap["1.0"]], s=120, facecolor="none", edgecolor=BLUE, lw=2)
axs[0].set_xlabel("sharpness of the reading rule, p (1 = the axioms' half turn)"); axs[0].set_ylabel("best |CHSH|, even pair")
axs[0].set_title("A: on an even pair any rule hides itself;\nthe cap moves with the rule", fontsize=10)
axs[1].plot(ps, [sig[str(p) if str(p) in sig else f"{p}"] for p in ps], "o-", color=RED)
axs[1].scatter([1.0], [0], s=120, facecolor="none", edgecolor=BLUE, lw=2)
axs[1].set_xlabel("sharpness p"); axs[1].set_ylabel("how far Alice's choice moves Bob's own odds")
axs[1].set_title("B: on a lopsided pair (3/5, 4/5) every rule but\nthe half turn sends a message", fontsize=10)
fig.tight_layout(); fig.savefig("figures/en4_cap.png", dpi=150); plt.close(fig)

# ---- en5: threads are made, chained, loosened and broken
fig, axs = plt.subplots(1, 4, figsize=(15, 3.8))
axs[0].plot(R["E7"]["meet_t"], R["E7"]["meet_S"], color=BLUE, lw=2); axs[0].axhline(2, color="k", ls="--")
axs[0].set_xlabel("how long they trade at the meeting"); axs[0].set_ylabel("best |CHSH|")
axs[0].set_title("A: a meeting opens the thread", fontsize=10)
axs[1].plot(R["E7"]["fade_t"], R["E7"]["fade_AB"], color=BLUE, lw=2, label="A–B")
axs[1].plot(R["E7"]["fade_t"], R["E7"]["fade_EB"], color=ORANGE, lw=2, label="outsider–B")
axs[1].axhline(2, color="k", ls="--"); axs[1].legend(fontsize=8)
axs[1].set_xlabel("how long the outsider trades with A"); axs[1].set_title("B: an outside trade takes the thread over", fontsize=10)
axs[2].plot(R["E9"]["loose_al"], R["E9"]["loose_S"], color=PURPLE, lw=2); axs[2].axhline(2, color="k", ls="--")
axs[2].set_xlabel("tightness α (π/4 = even pair)"); axs[2].set_title("C: a looser thread is a weaker pair,\nstill above 2", fontsize=10)
d = np.array(R["E9"]["dense_lengths"], float); s_ = np.array(R["E9"]["sparse_lengths"], float)
axs[3].plot(np.arange(len(d))[:80], (d / d.sum())[:80], color=BLUE, label="crowded (meetings every ~5 cells)")
axs[3].plot(np.arange(len(s_))[:80], (s_ / s_.sum())[:80], color=GREY, label="sparse (every ~20 cells)")
axs[3].set_xlabel("thread length in space (cells)"); axs[3].set_ylabel("share of threads"); axs[3].legend(fontsize=8)
axs[3].set_title("D: every meeting breaks a thread,\nso most threads are short", fontsize=10)
fig.tight_layout(); fig.savefig("figures/en5_threads.png", dpi=150); plt.close(fig)

# ---- en6: evolution's tenets against Bell
fig, axs = plt.subplots(1, 2, figsize=(13, 4.6), gridspec_kw={"width_ratios": [1, 1.25]})
dd = np.logspace(0, 4, 300)
def H2(q): q = np.clip(q, 1e-300, 1 - 1e-16); return -(q * np.log2(q) + (1 - q) * np.log2(1 - q))
for mu, c in ((1e-3, BLUE), (1e-2, ORANGE), (1e-1, RED)):
    cc = np.exp(2 * dd * np.log1p(-2 * mu)); axs[0].plot(dd, 1 - H2((1 - cc) / 2), color=c, label=f"copying error {mu:g} per fork")
axs[0].axhline(R["E12"]["I_need"], color="k", ls="--"); axs[0].text(1.2, R["E12"]["I_need"] * 1.4, "0.046 bits: what the quantum curve needs", fontsize=8)
axs[0].set_xscale("log"); axs[0].set_yscale("log"); axs[0].set_ylim(1e-4, 1.2)
axs[0].set_xlabel("forks since the pair and the setting-chooser shared an ancestor"); axs[0].set_ylabel("bits they still share")
axs[0].legend(fontsize=8); axs[0].set_title("A: variation erases shared ancestry\n(cosmic test: ≥ 7.8 Gyr ≈ 4.6e60 Planck ticks)", fontsize=10)
axs[1].axis("off")
tab = [("Tenet", "In Bell's terms", "Outcome"),
       ("Common descent", "a shared start (hidden variable)", "≤ 2: ruled out by experiment"),
       ("Inheritance, no variation", "settings and pair share ancestry", "superdeterminism: 0.046 bits\nkept for billions of years"),
       ("Variation", "noise after the split", "lowers agreement further"),
       ("Selection", "keep only the pairs that click", "detection loophole: closed 2015"),
       ("Convergence", "sync after the split", "too slow: settings spacelike"),
       ("Horizontal transfer", "a long thread between partners", "the way that works: one cell\nin two places, no message")]
cols = [GREY, GREY, ORANGE, GREY, GREY, GREY, BLUE]
for k, (a, b, c) in enumerate(tab):
    yk = 0.95 - k * 0.135
    w = "bold" if k == 0 else "normal"
    axs[1].text(0.0, yk, a, fontsize=9, weight=w, va="top")
    axs[1].text(0.30, yk, b, fontsize=9, weight=w, va="top")
    axs[1].text(0.66, yk, c, fontsize=9, weight=w, va="top", color=cols[k] if k else "k")
axs[1].set_title("B: evolution's tenets map onto Bell's ways out", fontsize=10)
fig.tight_layout(); fig.savefig("figures/en6_evolution.png", dpi=150); plt.close(fig)
print("figures written")

# ---- en7: the thread-length ladder
fig, axs = plt.subplots(1, 3, figsize=(14, 4.2))
ee = np.logspace(-4, -0.5, 50)
axs[0].loglog(ee, (3 / ee) ** 2, color=RED, lw=2)
for k, (n, h) in R["E14"]["need"].items(): axs[0].scatter([float(k)], [n], color="k", zorder=5)
axs[0].set_xlabel("leftover message on a long thread, eps"); axs[0].set_ylabel("pairs until Bob reads it")
axs[0].set_title("A: any leftover message gets through;\nso no rung between 'message' and 'none'", fontsize=10)
rr = np.arange(1, 19)
for (mu, (mf, mth, prof)), c in zip(R["E15"]["yuk"].items(), (GREY, BLUE, PURPLE, RED)):
    axs[1].semilogy(rr, np.array(prof) * rr, "o-", ms=3, color=c, label=f"leak {float(mu):g}: range 1/m = " + ("whole net" if float(mu) == 0 else f"{1/mth:.1f} cells"))
axs[1].set_xlabel("distance (cells)"); axs[1].set_ylabel("sync field × distance")
axs[1].legend(fontsize=8); axs[1].set_title("B: short range = sync that leaks each hop (Yukawa);\nno leak = crowding over the net (gravity)", fontsize=10)
Ls = [0.0013, 0.4, 144, 1203]; Ss = [2.42, 2.73, 2.92, 2.37]
axs[2].errorbar([0.4, 1.3, 1203], [2.73, 2.42, 2.37], yerr=[0.02, 0.20, 0.09], fmt="o", color=GREEN, capsize=4)
for x, y_, t in ((0.25, 2.73, "Weihs 1998"), (1.3, 2.42, "Hensen 2015"), (1203, 2.37, "Micius 2017")):
    axs[2].annotate(t, (x, y_), (x * 1.6, y_ + 0.05), fontsize=8)
xx = np.logspace(-1, 4, 100); lam = R["E14"]["lam_min"]
axs[2].plot(xx, 2.77 * np.exp(-xx / lam), color=GREY, ls="--", label=f"fastest fade the data allow (≥ {lam:,.0f} km)")
axs[2].axhline(2, color="k", lw=1); axs[2].axhline(T2, color=BLUE, ls=":")
axs[2].set_xscale("log"); axs[2].set_ylim(1.8, 3.1); axs[2].set_xlabel("thread length (km)"); axs[2].set_ylabel("measured |CHSH|")
axs[2].legend(fontsize=8); axs[2].set_title("C: the last rung doesn't fade with length", fontsize=10)
fig.tight_layout(); fig.savefig("figures/en7_ladder.png", dpi=150); plt.close(fig)
print("en7 written")
