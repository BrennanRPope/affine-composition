"""DRAFT figures: the forces-meeting door. Reads results.json."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open("results.json"))
GREEN, ORANGE, RED, BLUE, MAG, GRAY = "#2e9e4f", "#e08a1e", "#c8343a", "#1f6fb4", "#c2189b", "#888888"
COL = {"1": GREEN, "2": ORANGE, "3": BLUE}; NAME = {"1": "hypercharge", "2": "weak", "3": "strong"}
t = np.array(R["lines_t"])/np.log(10)

fig, axs = plt.subplots(1, 2, figsize=(12, 4.8))
ax = axs[0]
for i in "123":
    ax.plot(t, R["lines_sm"][i], color=COL[i], lw=1.2, ls=":", alpha=0.7)
    ax.plot(t, R["lines_susy"][i], color=COL[i], lw=2.5, label=NAME[i] + " (with partners)")
ax.plot([], [], color=GRAY, ls=":", label="without partners (they miss)")
ax.axvline(np.log10(R["MG"]), color=GRAY, lw=0.8); ax.axvline(3, color=GRAY, lw=0.6, ls="--")
ax.text(3.1, 40, "partners\nfrom 1 TeV", fontsize=8, color=GRAY)
ax.text(np.log10(R["MG"]) - 0.2, 55, f"meet at {R['MG']:.1e} GeV\n1/α ≈ {R['inv_alphaG']:.0f}", fontsize=8, ha="right")
ax.set_xlabel("log₁₀ scale (GeV)"); ax.set_ylabel("1/α"); ax.legend(fontsize=8, loc="lower left")
ax.set_title(f"a. With supersymmetric partners the three forces meet (known).\nRun back down, α_s(M_Z) = {R['alpha_s_pred']:.3f} at one loop (measured 0.118)", fontsize=10)

ax = axs[1]
b = np.array(R["b_scan"]); f = np.array(R["f_need"])
ax.semilogy(b[:-1], f[:-1], "o-", color=MAG, ms=4, label="gravity strength f needed to pin it")
ax.axvspan(0, 4, color=RED, alpha=0.08); ax.text(3.8, 0.5, "antiscreening:\ngravity can't pin\n(sign rule)", ha="right", fontsize=8, color=RED)
ax.plot([3], [0.004], "s", color=RED, ms=8); ax.text(3, 0.0048, "minimal\nSU(5), b = 3", ha="center", fontsize=8, color=RED, va="bottom")
ax.axvspan(-25, R["b_floor"], color=GRAY, alpha=0.15); ax.text(-24, 0.01, "blows up\nbefore Planck", fontsize=8, color=GRAY)
ax.set_xlim(-25, 4); ax.set_xlabel("matter content of the unified theory, b (more matter → more negative)")
ax.set_ylabel("f"); ax.legend(fontsize=8, loc="upper right")
ax.set_title("b. Gravity can pin the unified coupling only with extra matter (b < 0),\nand every b works with its own f: two knobs, one target", fontsize=10)
fig.suptitle("fm1 (DRAFT). The last door: forces meeting lets gravity reach the 0.019, but only by choosing the matter and gravity's strength", fontsize=11)
plt.tight_layout(); plt.savefig("figures/fm1_meeting_door.png", dpi=150); plt.close()

# fm2: the chain and its knobs
steps = [("gravity's fixed point", "pins the unified coupling at Planck", ORANGE, "knob: f"),
         ("unified theory", "runs it down to 10¹⁶ GeV", ORANGE, "knob: matter b"),
         ("forces split", "three couplings at the meeting point", GREEN, "known"),
         ("partners from 1 TeV", "α_s at the Z (0.110 at one loop)", ORANGE, "knob: partner mass"),
         ("strong force's wall (−1/k)", "proton mass", BLUE, "law check, ../"),
         ("helix clocks", "α_G = (proton turn per Planck tick)²", MAG, "his reading, ../")]
fig, ax = plt.subplots(figsize=(11, 4.8))
for i, (a, bb, col, knob) in enumerate(steps[::-1]):
    ax.barh(i, 1, color=col, alpha=0.85); ax.text(0.01, i + 0.12, a, va="center", color="white", fontsize=10, weight="bold")
    ax.text(0.01, i - 0.2, bb, va="center", color="white", fontsize=8.5); ax.text(0.99, i, knob, va="center", ha="right", color="white", fontsize=9)
ax.set_xlim(0, 1); ax.set_yticks([]); ax.set_xticks([])
for s in ax.spines.values(): s.set_visible(False)
ax.set_title("fm2 (DRAFT). The whole chain from gravity's fixed point to gravity's weakness, top to bottom\n"
             "orange = a choice (knob)   green = known   blue = law check   magenta = his reading", fontsize=11)
plt.tight_layout(); plt.savefig("figures/fm2_chain.png", dpi=150); plt.close()
print("ok")
