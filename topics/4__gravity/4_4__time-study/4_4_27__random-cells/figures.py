"""Pictures for page 4.4.27 (the log on random cells). Writes figures/rc1 to rc4 (about 20 s; N = 6400 is the slow part)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import randomcells as rc

plt.rcParams.update({"font.size": 10, "figure.dpi": 130})
rng = np.random.default_rng(11)
tx = lambda P: np.c_[(P[:, 0] - P[:, 1]) / 2, (P[:, 0] + P[:, 1]) / 2]   # light-line (u, v) -> (space, time)

def draw_diamonds(ax, P, D, rows, color, lw=1.0):
    for r in rows:
        x, a, b, z = D[r]
        q = tx(P[[x, a, z, b]])
        ax.add_patch(Polygon(q, closed=True, fill=True, fc=color, ec=color, alpha=0.25, lw=lw))

# rc1: the grid's diamonds and random cells' paired diamonds
fig, axs = plt.subplots(1, 2, figsize=(10, 5))
n = 9
Pg = rc.grid(n) / (n - 1)
Dg = rc.diamonds(rc.order(rc.grid(n), weak=True))
draw_diamonds(axs[0], Pg, Dg, range(len(Dg)), "#1f77b4")
axs[0].plot(*tx(Pg).T, "k.", ms=4)
axs[0].set_title("The log's grid: every cell tops exactly one small diamond,\nall lined up on the light lines", fontsize=9)
P = rc.sprinkle(160, rng); D = rc.diamonds(rc.order(P)); mt = rc.matching(P, D, len(P))
draw_diamonds(axs[1], P, D, mt.values(), "#d62728")
bott = {D[r, 0] for r in mt.values()}
births = [i for i in range(len(P)) if i not in mt]
axs[1].plot(*tx(P).T, "k.", ms=4)
axs[1].plot(*tx(P[births]).T, "o", mfc="none", mec="#2ca02c", ms=6, label="written by no diamond (a value comes in)")
axs[1].set_title("Random cells: small diamonds exist but sit at every slant;\nred: a one-to-one pairing, each cell written from one", fontsize=9)
axs[1].legend(fontsize=8, loc="lower center")
for ax in axs:
    ax.set_aspect("equal"); ax.set_xlabel("space"); ax.set_ylabel("time"); ax.set_xlim(-0.55, 0.55); ax.set_ylim(-0.05, 1.05)
fig.tight_layout(); fig.savefig("figures/rc1-diamonds.png"); plt.close(fig)

# rc2: the three rules
res = {"rule1": {}, "rule2": {}, "rule3": {}}
for N in (100, 200, 400, 800):
    Pn = rc.sprinkle(N, rng); res["rule1"][N] = rc.all_rule_freedom(rc.diamonds(rc.order(Pn)), N)
for N in (400, 800, 1600, 3200, 6400):
    Pn = rc.sprinkle(N, rng); Dn = rc.diamonds(rc.order(Pn)); inn = np.nonzero(rc.interior(Pn))[0]
    fw = rc.smallest_choice(Pn, Dn, 3); bw = rc.smallest_choice(Pn, Dn, 0)
    C = Dn[list(fw.values())]
    bot = np.bincount(C[:, 0], minlength=N); side = np.bincount(np.r_[C[:, 1], C[:, 2]], minlength=N)
    res["rule2"][N] = (len(set(fw.values()) & set(bw.values())) / len(fw), float(((bot == 0) & (side == 0))[inn].mean()))
    mn = rc.matching(Pn, Dn, N)
    res["rule3"][N] = float(np.mean([i in mn for i in inn]))
fig, axs = plt.subplots(1, 3, figsize=(12, 3.8))
Ns = list(res["rule1"])
axs[0].plot(Ns, list(res["rule1"].values()), "o-", c="#d62728", label="random cells")
axs[0].plot(Ns, [2 * np.sqrt(N) - 1 for N in Ns], "s--", c="#1f77b4", label="grid, 2√N - 1")
axs[0].set_title("Rule 1, every diamond obeys the law:\nfree values left", fontsize=9); axs[0].set_xlabel("cells N"); axs[0].legend(fontsize=8)
Ns2 = list(res["rule2"])
axs[1].semilogx(Ns2, [v[0] for v in res["rule2"].values()], "o-", c="#ff7f0e", label="forward and backward choices agree")
axs[1].semilogx(Ns2, [v[1] for v in res["rule2"].values()], "o-", c="#7f7f7f", label="middle cells feeding nothing (lost)")
axs[1].axhline(1, ls=":", c="#1f77b4"); axs[1].set_ylim(0, 1.05)
axs[1].set_title("Rule 2, each cell from its smallest diamond:\nnot its own reverse, loses values", fontsize=9); axs[1].set_xlabel("cells N"); axs[1].legend(fontsize=8)
axs[2].semilogx(Ns2, list(res["rule3"].values()), "o-", c="#2ca02c")
axs[2].axhline(1, ls=":", c="#1f77b4"); axs[2].set_ylim(0, 1.05)
axs[2].set_title("Rule 3, a one-to-one pairing (undoes exactly):\nmiddle cells written from inside", fontsize=9); axs[2].set_xlabel("cells N")
fig.tight_layout(); fig.savefig("figures/rc2-three-rules.png"); plt.close(fig)

# rc3: no frame: the same pairing seen from two frames
P = rc.sprinkle(120, rng); D = rc.diamonds(rc.order(P)); mt = rc.matching(P, D, len(P))
fig, axs = plt.subplots(1, 2, figsize=(10, 4.6))
for ax, eta in zip(axs, (0.0, 0.9)):
    Pb = rc.boost(P, eta)
    draw_diamonds(ax, Pb, D, mt.values(), "#d62728")
    ax.plot(*tx(Pb).T, "k.", ms=4)
    ax.set_aspect("equal"); ax.set_title(f"seen at rapidity {eta}: the same cells, diamonds and pairing", fontsize=9)
    ax.set_xlabel("space"); ax.set_ylabel("time")
fig.suptitle("The pairing uses only before/after and spacetime area, so a moving observer finds exactly the same log", fontsize=10)
fig.tight_layout(); fig.savefig("figures/rc3-no-frame.png"); plt.close(fig)

# rc4: waves: the grid carries them, random cells scramble them
def psi_forward(P, D, chosen, psi0):
    s = psi0.copy()
    for z in np.argsort(P.sum(axis=1)):
        if z in chosen:
            x, a, b, _ = D[chosen[z]]; s[z] = s[a] + s[b] - s[x]
    return s
fig, axs = plt.subplots(1, 2, figsize=(11, 4.4))
wave = lambda P: np.sin(2 * np.pi * P[:, 0] / 0.4) + 0.5 * np.cos(2 * np.pi * P[:, 1] / 0.4)
P = rc.sprinkle(1600, rng); D = rc.diamonds(rc.order(P)); mt = rc.matching(P, D, len(P))
s = psi_forward(P, D, mt, wave(P))
q = tx(P)
sc = axs[0].scatter(q[:, 0], q[:, 1], c=np.clip(s - wave(P), -3, 3), cmap="RdBu_r", s=8, vmin=-3, vmax=3)
plt.colorbar(sc, ax=axs[0], label="written value minus the wave")
axs[0].set_aspect("equal"); axs[0].set_title("1600 random cells written from wave data:\nthe miss grows up the page", fontsize=9)
res["waves"] = {}
for N, col in ((400, "#9467bd"), (1600, "#d62728"), (6400, "#8c564b")):
    Pn = rc.sprinkle(N, rng); Dn = rc.diamonds(rc.order(Pn)); mn = rc.matching(Pn, Dn, N)
    w = np.array([z in mn for z in range(N)]); t = Pn.sum(axis=1) / 2
    e = np.abs(psi_forward(Pn, Dn, mn, wave(Pn)) - wave(Pn))
    ts = np.arange(0.05, 0.9, 0.1)
    med = [float(np.median(e[w & (t > a) & (t < a + 0.1)])) for a in ts]
    res["waves"][N] = med
    axs[1].semilogy(ts + 0.05, med, "o-", c=col, label=f"{N} random cells")
axs[1].axhline(1e-15, ls=":", c="#1f77b4", label="grid (exact)")
axs[1].set_xlabel("time (fraction of the region)"); axs[1].set_ylabel("median miss (wave amplitude 1)")
axs[1].set_title("More cells make it worse, not better: no wave limit", fontsize=9); axs[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/rc4-waves.png"); plt.close(fig)

json.dump({k: {str(n): v for n, v in d.items()} for k, d in res.items()}, open("results.json", "w"), indent=1)
print("wrote figures/rc1 to rc4 and results.json")
