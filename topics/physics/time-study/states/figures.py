"""DRAFT figures for the states-per-step round. Reads results.json."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open("results.json"))
GREEN, ORANGE, RED, BLUE, MAG, GRAY = "#2e9e4f", "#e08a1e", "#c8343a", "#1f6fb4", "#c2189b", "#999999"

# st1: what the law allows
fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
Ds = np.arange(2, 21)
axs[0].bar(Ds, np.log(Ds), color=GREEN)
axs[0].set_xlabel("states per step D"); axs[0].set_ylabel("entropy per step, ln D")
axs[0].set_title("a. The law's counting (k = 1) works for every D:\nno bar is special (H1)", fontsize=10)
Ns = np.arange(2, 13); lat = R["lattice_N"]
axs[1].bar(Ns, np.ones_like(Ns), color=[MAG if n in lat else GRAY for n in Ns])
axs[1].set_yticks([]); axs[1].set_xlabel("steps for the turn chain to close, N"); axs[1].set_xticks(Ns)
axs[1].set_title("b. The turn chain closes for every N (grey and magenta);\non a lattice only 2, 3, 4, 6 fit (magenta): a menu, not one number (H2)", fontsize=10)
fig.suptitle("st1. Does the law pick how many states each step holds? No", y=1.03)
plt.tight_layout(); plt.savefig("figures/st1_no_pick.png", dpi=150, bbox_inches="tight"); plt.close()

# st2: every D fits G
e = R["ell_over_lP"]; d = [int(k) for k in e]; v = list(e.values())
fig, ax = plt.subplots(figsize=(7.5, 4.2))
ax.bar(d, v, color=ORANGE)
for x, y in zip(d, v): ax.text(x, y + 0.05, "G ✓", ha="center", fontsize=8, color=GREEN)
ax.set_xlabel("states per step D"); ax.set_ylabel("step length / Planck length")
ax.set_title("st2. Every count D matches G exactly with its own step length (H3, H4):\na count sets the step in Planck units, so it can't predict G", fontsize=10)
plt.tight_layout(); plt.savefig("figures/st2_every_D_fits.png", dpi=150); plt.close()

# st3: where D would show: black-hole lines
fig, ax = plt.subplots(figsize=(10, 4.4))
ax.axvline(0.37367, color=BLUE, lw=3, label="main ringing tone (l = 2), seen by LIGO")
for D, c, off in [(2, GREEN, 0.0), (3, MAG, 0.0)]:
    w = np.log(D)/(8*np.pi)
    for n in range(1, 9):
        ax.vlines(n*w, 0, 1 - 0.08*n if D == 2 else 0.9 - 0.08*n, color=c, lw=2, label=f"lines if D = {D}" if n == 1 else None)
ax.plot(np.log(3)/(8*np.pi), 1.0, "*", ms=16, color=RED, label="Hod 2000: high-overtone limit, ln 3/8π")
ax.set_xlim(0, 0.42); ax.set_ylim(0, 1.1); ax.set_yticks([])
ax.set_xlabel("frequency × black-hole mass  (ωM, Planck units)")
ax.legend(fontsize=8, loc="upper right")
ax.set_title("st3. Where the count would show: a non-spinning black hole could only take in or give out energy\n"
             "in evenly spaced lines ωM = n ln D / 8π, below its main tone. No step length needed (H5–H7)", fontsize=10)
plt.tight_layout(); plt.savefig("figures/st3_black_hole_lines.png", dpi=150); plt.close()
