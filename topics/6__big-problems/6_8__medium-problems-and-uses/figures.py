"""Figures for 6.8, medium open problems and real-world uses the law fits.
Writes figures/1-fit-map.png ... figures/4-rounding-and-attribution.png. Needs numpy and matplotlib.
"""
import math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "figures")
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})

LEVELS = ["no grip", "analogy", "shape only\nor partial", "exact,\nnames it", "exact,\nwith a grip"]
# (name, fit level 0..4, state) ; state: tried here, in repo, open, closed
PROBLEMS = [
    ("Union-closed sets (Frankl)", 4, "tried here"),
    ("Hirota: 3-cube forces N-cube?", 4, "in repo"),
    ("Köthe conjecture (refuted 2026)", 3, "closed"),
    ("Dedekind number D(10)", 2, "open"),
    ("1/3–2/3 conjecture", 1, "open"),
    ("Černý conjecture", 1, "open"),
    ("Where each new element is born (C25)", 1, "in repo"),
    ("Sum–product (Erdős–Szemerédi)", 0, "open"),
    ("Open Erdős problems in number theory", 0, "open"),
]
USES = [
    ("Alpha compositing, order-free transparency", 4, "tried here"),
    ("Floating-point rounding error", 4, "tried here"),
    ("Performance attribution linking", 3, "tried here"),
    ("Reliability, correlated failure (Sugeno λ)", 3, "in repo"),
    ("Noisy-OR in diagnosis networks", 3, "open"),
    ("Pooling forecasts by odds", 3, "in repo"),
    ("Drug-combination synergy (Bliss)", 2, "open"),
    ("Multi-lens optics (dial per pair)", 2, "in repo"),
    ("Simulation time-step limits", 3, "in repo"),
    ("Friis noise cascade in radio chains", 2, "open"),
    ("Harvested populations x → rx − h", 2, "open"),
]
COL = {"tried here": "#1f77b4", "in repo": "#2ca02c", "open": "#999999", "closed": "#d62728"}
LABEL = {"tried here": "tried on this page", "in repo": "already worked in the repo", "open": "not tried yet", "closed": "settled by others (2026)"}


def fig_fit_map():
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.6))
    for ax, rows, title in ((axes[0], PROBLEMS, "Medium open problems"), (axes[1], USES, "Real-world uses")):
        rows = list(reversed(rows))  # listed best first; draw best at the top
        for i, (name, lvl, state) in enumerate(rows):
            ax.plot([0, lvl], [i, i], color="#dddddd", lw=1, zorder=1)
            ax.scatter(lvl, i, s=120, color=COL[state], zorder=3, edgecolor="k", lw=0.5)
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels([r[0] for r in rows])
        ax.set_xticks(range(5))
        ax.set_xticklabels(LEVELS, fontsize=8)
        ax.set_xlim(-0.3, 4.4)
        ax.set_title(title)
    for state, c in COL.items():
        axes[1].scatter([], [], s=80, color=c, edgecolor="k", lw=0.5, label=LABEL[state])
    axes[1].legend(loc="lower right", frameon=False)
    fig.suptitle("How well the law fits: the lens bites where the hard part is secretly a multiplication", y=0.99)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "1-fit-map.png"), dpi=130)
    plt.close(fig)


def fig_union_closed():
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.3))
    ax = axes[0]
    k = np.linspace(-3.5, 1.5, 200)
    ax.plot(k, 2 + k, color="k", lw=1.5, label="1 ∘ₖ 1 = 2 + k")
    ax.axhspan(-0.05, 1.05, color="#ffe9b0", zorder=0)
    ax.axhline(0, color="#bbb", lw=0.6)
    ax.axhline(1, color="#bbb", lw=0.6)
    for kk, lab, c in ((-2, "k = −2: XOR\n(symmetric difference)\nsolved: exactly 1/2", "#2ca02c"),
                       (-1, "k = −1: OR (union)\nFrankl: open", "#d62728")):
        ax.scatter(kk, 2 + kk, s=80, color=c, zorder=3)
        ax.annotate(lab, (kk, 2 + kk), xytext=(kk - 1.4 if kk == -2 else kk + 0.35, 2.6 + kk), fontsize=8, color=c,
                    arrowprops=dict(arrowstyle="-", color=c, lw=0.6))
    ax.text(0.6, 0.45, "bits", color="#a07000")
    ax.set_xlabel("dial k")
    ax.set_title("Where the law keeps bits as bits")
    ax.legend(loc="upper left", frameon=False, fontsize=8)

    ax = axes[1]
    p = np.linspace(0, 1, 400)
    pp = 1 - (1 - p) ** 2
    ps = (3 - math.sqrt(5)) / 2
    ax.plot(p, pp, color="#1f77b4", label="p ∘₋₁ p = 1 − (1 − p)²  (union with a copy)")
    ax.plot(p, 1 - p, color="#ff7f0e", label="1 − p  (the mirror)")
    ax.plot(p, p, color="#bbb", lw=0.8, ls="--")
    ax.scatter([ps], [1 - ps], color="k", zorder=3)
    ax.annotate(f"p* = (3 − √5)/2 = {ps:.5f}\nlift 1 − p* = 1/φ", (ps, 1 - ps), xytext=(0.45, 0.25), fontsize=8,
                arrowprops=dict(arrowstyle="->", lw=0.6))
    ax.set_xlim(0, 1); ax.set_ylim(0, 1.02)
    ax.set_xlabel("p, how often the most common point appears")
    ax.set_title("The barrier is the law's own equation")
    ax.legend(loc="lower right", frameon=False, fontsize=7)

    ax = axes[2]
    H = lambda x: -x * np.log2(x) - (1 - x) * np.log2(1 - x)
    q = np.linspace(0.005, 0.6, 400)
    ax.plot(q, H(1 - (1 - q) ** 2) - H(q), color="#1f77b4")
    ax.axhline(0, color="k", lw=0.6)
    for x, lab, c in ((ps, "p* 0.38197\n(one-copy method)", "k"), (0.3828852549667978, "best known\n0.38289 (2026)", "#2ca02c"),
                      (0.5, "Frankl's 1/2", "#d62728")):
        ax.axvline(x, color=c, lw=0.8, ls=":")
        ax.text(x + 0.008, {0.5: 0.17}.get(x, 0.05 if x != ps else -0.12), lab, fontsize=7, color=c)
    ax.set_xlabel("p")
    ax.set_ylabel("H(p ∘ p) − H(p)  (bits)")
    ax.set_title("Entropy gain of a union turns at p*")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "2-union-closed.png"), dpi=130)
    plt.close(fig)


def fig_compositing():
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    ax = axes[0]
    for s, c in ((0.25, "#1f77b4"), (0.5, "#9467bd"), (0.9, "#d62728")):
        b = np.linspace(0, s, 50)
        ax.plot(b, 1 - b / s, color=c, lw=1.2, label=f"colour {s}: m = 1 − b/{s}")
        for a in (0.3, 0.6):
            ax.scatter(a * s, 1 - a, color=c, s=40, zorder=3)
    ax.scatter(0, 1, color="k", s=40, zorder=3)
    ax.annotate("do nothing (0, 1)", (0, 1), xytext=(0.05, 1.03), fontsize=8)
    ax.set_xlabel("intercept b = alpha · colour")
    ax.set_ylabel("slope m = 1 − alpha")
    ax.set_title("Each layer is a move; one colour is one dial line")
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    ax = axes[1]
    s1, s2 = np.meshgrid(np.linspace(0, 1, 101), np.linspace(0, 1, 101))
    a1 = a2 = 0.5
    im = ax.imshow(a1 * a2 * (s1 - s2), origin="lower", extent=(0, 1, 0, 1), cmap="RdBu_r", vmin=-0.25, vmax=0.25)
    ax.plot([0, 1], [0, 1], color="k", lw=0.8)
    ax.text(0.55, 0.45, "same colour:\nno order error", fontsize=8, rotation=45)
    ax.set_xlabel("colour of top layer s₁")
    ax.set_ylabel("colour of lower layer s₂")
    ax.set_title("Order error a₁a₂(s₁ − s₂) = b₁b₂(k₁ − k₂), alphas 0.5")
    fig.colorbar(im, ax=ax, shrink=0.85)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "3-compositing.png"), dpi=130)
    plt.close(fig)


def fig_rounding_attribution():
    rng = np.random.default_rng(20261201)
    u = 2.0 ** -24
    ns = np.unique(np.logspace(1, 5, 13).astype(int))
    med = []
    for n in ns:
        xs = rng.uniform(0, 1, (8, n))
        s32 = np.cumsum(xs.astype(np.float32), axis=1)[:, -1].astype(np.float64)
        s64 = xs.astype(np.float32).astype(np.float64).sum(1)
        med.append(np.median(np.abs(s32 - s64) / s64))
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    ax = axes[0]
    nn = np.logspace(1, 5, 100)
    ax.loglog(nn, nn * u / (1 - nn * u), color="#d62728", label="worst case γₙ = nu/(1 − nu): u ∘₁ u ∘₁ … ∘₁ u")
    ax.loglog(nn, np.sqrt(nn) * u, color="#2ca02c", label="√n · u: the law's log makes it a sum of small terms")
    ax.loglog(ns, med, "o", color="#1f77b4", label="measured: float32 sums of n numbers")
    ax.set_xlabel("n, numbers added")
    ax.set_ylabel("relative error")
    ax.set_title("Rounding errors compose by the law at k = 1")
    ax.legend(frameon=False, fontsize=7.5)
    ax = axes[1]
    Rt = rng.normal(0.01, 0.04, 12)
    Bt = Rt - rng.normal(0.002, 0.01, 12)
    R = np.expm1(np.cumsum(np.log1p(Rt)))
    B = np.expm1(np.cumsum(np.log1p(Bt)))
    kt = (np.log1p(Rt) - np.log1p(Bt)) / (Rt - Bt)
    K = (np.log1p(R[-1]) - np.log1p(B[-1])) / (R[-1] - B[-1])
    m = np.arange(1, 13)
    ax.plot(m, R - B, "k-", lw=2, label="true compounded excess R − B")
    ax.plot(m, np.cumsum(Rt - Bt), "--", color="#ff7f0e", label="plain sum of monthly excess")
    ax.plot(m, np.cumsum(kt / K * (Rt - Bt)), ":", color="#1f77b4", lw=2, label="Cariño-linked sum (the law's log)")
    ax.set_xlabel("month")
    ax.set_ylabel("excess return")
    ax.set_title("Attribution linking: the ends meet only through the law's log")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "4-rounding-and-attribution.png"), dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    fig_fit_map()
    fig_union_closed()
    fig_compositing()
    fig_rounding_attribution()
    print("wrote", sorted(os.listdir(OUT)))
