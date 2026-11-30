"""DRAFT figure for one-equation/born (Nov 28, 2026)."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
GREEN, BLUE, MAG, ORANGE, GREY = "#2e8b57", "#1f6fd1", "#c2185b", "#e67e22", "#888888"
rng = np.random.default_rng(11)
qs = np.linspace(0.6, 4.0, 69)
sx = np.array([[0, 1], [1, 0]], complex); sz = np.array([[1, 0], [0, -1]], complex)
step = lambda th, ax: np.cos(th)*np.eye(2) - 1j*np.sin(th)*ax
vs = [rng.normal(size=2) + 1j*rng.normal(size=2) for _ in range(150)]
Us = [step(rng.uniform(0, np.pi), sx) @ step(rng.uniform(0, np.pi), sz) for _ in range(150)]
phs = [np.diag(np.exp(-1j*rng.uniform(0, 6, 2))) for _ in range(150)]
def drift(q, mats):
    w = 0
    for v, U in zip(vs, mats):
        v = v/np.sum(abs(v)**q)**(1/q); w = max(w, abs(np.sum(abs(U @ v)**q) - 1))
    return w
d2 = [drift(q, Us) for q in qs]; d1 = [drift(q, phs) for q in qs]
Es = np.array([0.5, 1, 2, 3.]); beta = 1.3
mis = [np.max(abs(-q*Es*beta/2 + Es*beta)) for q in qs]
v3 = [[rng.normal() + 1j*rng.normal() for _ in range(3)] for _ in range(150)]
def i3(q):
    w = 0
    for v in v3:
        P = lambda idx: abs(sum(v[i] for i in idx))**q
        w = max(w, abs(P([0,1,2]) - P([0,1]) - P([1,2]) - P([0,2]) + P([0]) + P([1]) + P([2])))
    return w
t3 = [i3(q) for q in qs]
fig, axs = plt.subplots(1, 3, figsize=(16, 5.4))
fig.suptitle("DRAFT  bn1 · Odds = |amplitude|^q: which power q does the law allow?  Three separate tests all pick q = 2", fontsize=13)
ax = axs[0]
ax.semilogy(qs, np.maximum(d2, 1e-17), color=ORANGE, lw=2.5, label="two axes (order matters)")
ax.semilogy(qs, np.maximum(d1, 1e-17), color=GREEN, lw=2, ls="--", label="one axis (phases only)")
ax.set_xlabel("power q"); ax.set_ylabel("worst change in total odds")
ax.set_title("A · Total odds kept under helix turns (B2, B3)\none axis: every q works · two axes: only q = 2", fontsize=11)
ax.legend(fontsize=9)
ax = axs[1]
ax.plot(qs, mis, color=MAG, lw=2.5)
ax.set_xlabel("power q"); ax.set_ylabel("misfit to Boltzmann (log)")
ax.set_title("B · Horizon (B4): half-loop amplitude^q\nmust equal the full-loop weight → q = 2", fontsize=11)
ax = axs[2]
ax.semilogy(qs, np.maximum(t3, 1e-16), color=BLUE, lw=2.5)
ax.set_xlabel("power q"); ax.set_ylabel("three-path term (largest)")
ax.set_title("C · Pairs-only interference (B5)\nzero only at q = 2", fontsize=11)
for ax in axs: ax.axvline(2, color=GREY, ls=":", lw=1.5)
fig.text(0.5, 0.01, "Dotted line: q = 2 (the Born rule) · Orange = two-axis helix · Green = one axis · Magenta = the law's half turn · Blue = numeric check",
         ha="center", fontsize=10)
fig.tight_layout(rect=[0, 0.03, 1, 0.92])
fig.savefig("figures/bn1_born_square.png", dpi=130)
print("ok")
