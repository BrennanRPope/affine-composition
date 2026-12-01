# Pictures for 4.4.23, the two-way dial. Floating point; the exact checks are in checks.py.
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})

def stepf(a, ap, k, kp, mode):
    al, ar = np.roll(a, 1), np.roll(a, -1); kl, kr = np.roll(k, 1), np.roll(k, -1)
    an = ((1 + k * al) * (1 + k * ar) / (1 + k * ap) - 1) / k
    kn = ((1 + a * kl) * (1 + a * kr) / (1 + a * kp) - 1) / a if mode == "two" else k.copy()
    return an, kn
def runf(a0, a1, k0, k1, T, mode):
    A, K = [a0, a1], [k0, k1]
    for _ in range(T):
        an, kn = stepf(A[-1], A[-2], K[-1], K[-2], mode); A.append(an); K.append(kn)
    return np.array(A), np.array(K)

# ---------------------------------------------------------------- ga1: the push-back, and the ways to carry a value
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
kk = np.linspace(0.2, 2.5, 200)
al = ar = 0.4; ap = 0.0                                    # neighbours' values; the old entry is 0 (slope 1)
two = (1 + kk * al) * (1 + kk * ar) / (1 + kk * ap)        # value carried onto the cell's dial
one = (1 + 1.0 * al) * (1 + 1.0 * ar) * np.ones_like(kk)   # 4.4.22: neighbours keep their own slopes (their dial 1)
ax[0].plot(kk, one, lw=2.5, color="#888", label="one-way (4.4.22): slopes carried as they are")
ax[0].plot(kk, two, lw=2.5, color="#c0392b", label="two-way (this page): values carried onto the cell's dial")
ax[0].axvline(1.0, color="k", lw=0.8, ls=":"); ax[0].text(1.03, 3.3, "cell on the\nneighbours' dial:\nthe two agree", fontsize=8)
ax[0].set_xlabel("the cell's own dial k  (every entry's slope held fixed)"); ax[0].set_ylabel("slope of the next entry")
ax[0].set_title("A. The dial reaches the climb only in the two-way rule"); ax[0].legend(fontsize=8, loc="upper left")
pp = np.linspace(-1.5, 2.5, 300); a, kj = 0.5, 1.0
for ki, c in ((0.5, "#2471a3"), (2.0, "#ca6f1e")):
    ax[1].plot(pp, (1 + ki * a * (kj / ki) ** pp) / (1 + kj * a), lw=2.2, color=c, label=f"carried from dial {kj:g} to dial {ki:g}")
ax[1].axhline(1, color="k", lw=0.8); ax[1].axvline(1, color="#888", ls="--"); ax[1].axvline(0, color="#c0392b", ls="--")
ax[1].text(1.05, 2.1, "p = 1: keep the slope\n(climb runs alone)", fontsize=8, color="#555")
ax[1].text(0.05, 1.45, "p = 0: keep the value\n(dial steers the climb)", fontsize=8, color="#c0392b")
ax[1].set_xlabel("p in the carry a → a·(k_from / k_to)^p"); ax[1].set_ylabel("new slope / old slope")
ax[1].set_title("B. Every carry respects units; only p = 1 keeps the slope"); ax[1].legend(fontsize=8, loc="upper center")
fig.tight_layout(); fig.savefig("figures/ga1_the_dial_pushes_back.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- ga2: geometry and content moving each other
N, T = 160, 120; x = np.arange(N)
k_bg = 1.0; a_bg = 0.3
bump = 0.6 * np.exp(-((x - 100) / 6.0) ** 2)               # a dial bump: a curved patch of geometry
pulse = lambda s: 0.25 * np.exp(-((x - 40 - s) / 4.0) ** 2) # a pulse of content moving right
def seeds(kb):
    k = k_bg * (1 + kb)
    a0 = ((1 + k_bg * a_bg) * np.exp(pulse(0)) - 1) / k_bg; a1 = ((1 + k_bg * a_bg) * np.exp(pulse(1)) - 1) / k_bg
    return a0, a1, k, k.copy()
Af, Kf = runf(*seeds(0 * bump), T, "two")                  # flat dial: stays uniform (T7), the pulse just travels
At, Kt = runf(*seeds(bump), T, "two")                      # two-way, with the curved patch
Ax, Kx = runf(*seeds(bump), T, "fixed")                    # the same patch, but the dial never written
clim = lambda A, K: np.log(np.abs(1 + K * A))
fig, ax = plt.subplots(1, 3, figsize=(13, 4.4), sharey=True)
im = ax[0].imshow(clim(Af, Kf), aspect="auto", origin="lower", cmap="magma"); ax[0].set_title("A. Climb, uniform dial:\nthe pulse just travels (and its echo)")
plt.colorbar(im, ax=ax[0], fraction=0.046)
d = clim(At, Kt) - clim(Ax, Kx); v = np.abs(d).max()
im = ax[1].imshow(d, aspect="auto", origin="lower", cmap="RdBu_r", vmin=-v, vmax=v)
ax[1].set_title("B. Climb, two-way minus dial-not-written:\nthe dial's waves change the content they cross"); plt.colorbar(im, ax=ax[1], fraction=0.046)
dk = Kt - Kt[0]; v = np.abs(dk).max()
im = ax[2].imshow(dk, aspect="auto", origin="lower", cmap="PuOr", vmin=-v, vmax=v)
ax[2].set_title("C. Dial, change since the start:\nthe curved patch leaves as two waves at the write speed"); plt.colorbar(im, ax=ax[2], fraction=0.046)
for a_ in ax: a_.set_xlabel("cell")
ax[0].set_ylabel("write (time)")
fig.tight_layout(); fig.savefig("figures/ga2_geometry_and_content_move_each_other.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- ga3: a smooth start and no clumping
Nf, Tf = 128, 200; t = np.arange(Tf + 2)
fig, ax = plt.subplots(1, 2, figsize=(12, 4.4))
for mode, c, lab in (("two", "#c0392b", "two-way"), ("fixed", "#555", "dial never written")):
    S = []
    for sd in range(5):
        g = np.random.default_rng(sd); a = 0.3 + 0.1 * g.standard_normal(Nf); k = 1 + 1e-3 * g.standard_normal(Nf)
        A, K = runf(a, a.copy(), k, k.copy(), Tf, mode); S.append(np.log(np.abs(1 + K * A)).std(axis=1))
    s = np.median(S, axis=0)
    ax[0].plot(t, s, color=c, lw=2, label=lab); ax[0].plot(-t + 1, s, color=c, lw=2)   # rows 0 and 1 equal: history mirrors
ax[0].axvline(0.5, color="k", lw=0.8); ax[0].text(3, 0.05, "smooth slice", fontsize=8)
ax[0].annotate("", xy=(170, 1.85), xytext=(45, 1.85), arrowprops=dict(arrowstyle="->", lw=1.5))
ax[0].annotate("", xy=(-169, 1.85), xytext=(-44, 1.85), arrowprops=dict(arrowstyle="->", lw=1.5))
ax[0].text(0, 1.95, "spread grows away from the smooth slice, both ways", fontsize=8, ha="center")
ax[0].set_xlabel("write (time), both directions from the smooth slice"); ax[0].set_ylabel("spread of the climb")
ax[0].set_title("A. Same history both ways (T6); push-back adds nothing"); ax[0].legend(fontsize=8, loc="center right")
cbm = (-1.0) ** np.arange(Nf)
for amp, c in ((0.0, "#1f618d"), (0.1, "#c0392b")):
    for marg, ls in ((True, "-"), (False, "--")):
        S = []
        for sd in range(5):
            g = np.random.default_rng(100 + sd); r = g.standard_normal(Nf)
            if not marg: r -= r.mean(); r -= cbm * (r @ cbm) / Nf
            a = 0.3 + amp * g.standard_normal(Nf); k = 1 + 1e-3 * r
            A, K = runf(a, a.copy(), k, k.copy(), Tf, "two"); sk = np.log(np.abs(K)).std(axis=1); S.append(sk / sk[1])
        ax[1].plot(t[1:], np.median(S, axis=0)[1:], color=c, ls=ls, lw=2,
                   label=f"content ripple {amp:g}, " + ("as drawn" if marg else "grid's marginal modes removed"))
ax[1].set_xlabel("write (time)"); ax[1].set_ylabel("dial ripple / starting ripple")
ax[1].set_title("B. Content does not make the dial clump\n(dashed: ripples come back every 64 writes)"); ax[1].legend(fontsize=8, loc="upper left")
fig.tight_layout(); fig.savefig("figures/ga3_smooth_start_no_clumping.png", dpi=130); plt.close(fig)
print("ok")
