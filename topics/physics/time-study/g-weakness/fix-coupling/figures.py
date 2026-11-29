"""DRAFT figures: can anything fix the strong coupling at Planck? Reads results.json."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open("results.json"))
GREEN, ORANGE, RED, BLUE, MAG, GRAY = "#2e9e4f", "#e08a1e", "#c8343a", "#1f6fb4", "#c2189b", "#888888"
COL = {"U(1)": GREEN, "SU(2)": ORANGE, "SU(3)": BLUE}
NAME = {"U(1)": "hypercharge U(1)", "SU(2)": "weak SU(2)", "SU(3)": "strong SU(3)"}

# fc1: above Planck with gravity on
fig, axs = plt.subplots(1, 2, figsize=(12, 4.8))
ax = axs[0]
for g, v in R["runs"].items(): ax.plot(R["runs_t"], v, color=COL[g], lw=2.5, label=NAME[g])
ax.set_xlabel("e-folds of scale above the Planck mass"); ax.set_ylabel("coupling α")
ax.set_title("a. Gravity on (f = 0.0098): hypercharge stays put at its fixed point;\nweak and strong fall toward zero, so their Planck values stay free", fontsize=10)
ax.legend(fontsize=9)
ax = axs[1]
xs = np.linspace(0, 6, 200)
ax.plot(xs, 1 - xs/4, color=GRAY, lw=2.5, label="gravity off: linear lift, hits −1/k at a finite scale (a wall)")
ax.plot(xs, np.exp(-0.6*xs), color=MAG, lw=2.5, label="gravity on: exponential lift, never reaches −1/k (one-equation form)")
ax.axhline(0, color=ORANGE, ls="--", lw=1.5); ax.text(0.1, -0.07, "−1/k  (1 + A = 0)", color=ORANGE, ha="left", fontsize=9)
ax.set_ylim(-0.1, 1.05); ax.set_xlabel("scale steps (e-folds)"); ax.set_ylabel("1 + A")
ax.set_title("b. Gravity's term turns the coupling's lift from a line\ninto the one-equation exponential (A1)", fontsize=10)
ax.legend(fontsize=8, loc="upper right")
fig.suptitle("fc1 (DRAFT). Asymptotically safe gravity fixes hypercharge at Planck, not the strong coupling", fontsize=11)
plt.tight_layout(); plt.savefig("figures/fc1_above_planck.png", dpi=150); plt.close()

# fc2: the f each force would need, with sign
fig, axs = plt.subplots(1, 2, figsize=(12, 4.8))
ax = axs[0]; gs = ["U(1)", "SU(2)", "SU(3)"]
for j, (tag, hatch) in enumerate([("Planck mass", None), ("reduced Planck mass", "//")]):
    vals = [R["f_needed"][tag][g] for g in gs]
    ax.bar(np.arange(3) + (j - 0.5)*0.38, vals, 0.36, color=[COL[g] for g in gs], hatch=hatch, alpha=0.85, edgecolor="k", label=tag)
ax.axhline(0, color="k", lw=0.8); ax.axhspan(0, 0.014, color=GREEN, alpha=0.06)
ax.text(2.45, 0.0125, "gravity's known sign\n(antiscreening, f > 0)", ha="right", fontsize=8, color=GREEN)
ax.set_xticks(range(3)); ax.set_xticklabels([NAME[g] for g in gs], fontsize=9); ax.set_ylabel("f a fixed point would need")
ax.set_title(f"a. The gravity strength f each force needs to sit at a fixed point.\nOnly hypercharge needs the known sign. Strong: |f| ×{R['near_miss_ratio'][0]:.2f}–{R['near_miss_ratio'][1]:.2f}, wrong sign", fontsize=10)
ax.legend(fontsize=8, loc="lower left")
ax = axs[1]
t = np.array(R["lines_t"]) / np.log(10)
for g, v in R["lines"].items(): ax.plot(t, v, color=COL[g], lw=2.5, label=NAME[g])
ax.axvline(np.log10(R["min_spread_GeV"]), color=GRAY, ls=":"); ax.text(np.log10(R["min_spread_GeV"]) + 0.2, 55, f"closest: gap {R['min_spread']:.1f}", fontsize=9, color=GRAY)
ax.set_xlabel("log₁₀ scale (GeV)"); ax.set_ylabel("1/α")
ax.set_title("b. The last door, a tie between the chains: in the Standard Model\nthe three lines never meet, so hypercharge's value can't pass to the strong force", fontsize=10)
ax.legend(fontsize=9)
fig.suptitle("fc2 (DRAFT). Why 0.019 stays an input: wrong sign for a fixed point, and no meeting point to inherit one", fontsize=11)
plt.tight_layout(); plt.savefig("figures/fc2_signs_and_tie.png", dpi=150); plt.close()
print("figures done")
