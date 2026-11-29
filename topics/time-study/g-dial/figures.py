"""DRAFT figures for the G-dial round. Reads results.json."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open("results.json"))
GREEN, ORANGE, RED, BLUE, MAG = "#2e9e4f", "#e08a1e", "#c8343a", "#1f6fb4", "#c2189b"

# gd1 scorecard
sc = R["scorecard"]; cols = [ORANGE, RED, RED, RED, RED, RED, RED, MAG]
fig, ax = plt.subplots(figsize=(11, 4.8))
for i, ((name, note), c) in enumerate(zip(sc[::-1], cols[::-1])):
    ax.barh(i, 1, color=c, alpha=0.85)
    ax.text(0.01, i, name, va="center", color="white", fontsize=11, weight="bold")
    ax.text(0.99, i, note, va="center", ha="right", color="white", fontsize=9)
ax.set_xlim(0, 1); ax.set_yticks([]); ax.set_xticks([])
for sp_ in ax.spines.values(): sp_.set_visible(False)
ax.set_title("gd1. Can a dial fix the entropy per area η (and so G = 1/4η)?\n"
             "orange = gives part (the per-field number)   red = can't (no length)   magenta = the new step-length dial", fontsize=11)
plt.tight_layout(); plt.savefig("figures/gd1_dials.png", dpi=150); plt.close()

# gd2 species counting: entropy and induced 1/4G move together; the level is free
eps = np.logspace(0, 1, 50); A = 1.0
fig, ax = plt.subplots(figsize=(7.5, 4.4))
for N, c in [(1, BLUE), (100, GREEN)]:
    S = N*A/(48*np.pi*eps**2); quarterG = A*N/(4*12*np.pi*eps**2)
    ax.plot(eps, S, color=c, lw=3, alpha=0.5, label=f"horizon entropy, N = {N} fields")
    ax.plot(eps, quarterG, "--", color="k", lw=1)
ax.plot([], [], "--", color="k", label="area / 4G from the same fields (lies on top)")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("cutoff length (any units)"); ax.set_ylabel("per unit area")
ax.legend(fontsize=8)
ax.set_title("gd2. Counting fields makes entropy = area/4G automatic (F2–F4),\nbut slide the cutoff and both move: the value of G is still free", fontsize=10)
plt.tight_layout(); plt.savefig("figures/gd2_species.png", dpi=150); plt.close()

# gd3 does the step-length dial earn its place?
fig, axs = plt.subplots(1, 2, figsize=(11, 4.4))
Ns = [int(n) for n in R["ell_over_lP"]]; vals = list(R["ell_over_lP"].values())
axs[0].loglog(Ns, vals, "o-", color=MAG); axs[0].axhline(1, ls=":", color="gray")
axs[0].set_xlabel("number of fields N"); axs[0].set_ylabel("step length / Planck length")
axs[0].set_title("a. Fit to G, the step sits at the species scale:\nmore fields, longer step (Dvali's species bound)", fontsize=10)
labels = ["G\n(fit, not predicted)", "light delay, GRB 090510\n(predicted vs bound)", "empty-space energy\n(predicted vs seen)"]
logs = [0, np.log10(R["delay_s"]/1.0), np.log10(R["vac_mismatch"]["100"])]
axs[1].bar(labels, logs, color=[ORANGE, BLUE, RED])
for i, v in enumerate(logs): axs[1].text(i, v + (3 if v >= 0 else -9), f"{v:+.0f}", ha="center")
axs[1].axhline(0, color="k", lw=0.8)
axs[1].set_ylabel("log10 (prediction / what's measured)")
axs[1].set_title("b. What the one fitted step then says (N = 100):\nallowed but untestable, and 10^122 off on empty space", fontsize=10)
fig.suptitle("gd3. Does a step-length dial earn its place? (F5–F7)", y=1.03)
plt.tight_layout(); plt.savefig("figures/gd3_step_dial.png", dpi=150, bbox_inches="tight"); plt.close()
