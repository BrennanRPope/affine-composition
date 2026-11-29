"""DRAFT figures: the dimension door. Reads results.json."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open("results.json"))
GREEN, ORANGE, BLUE, RED, GRAY = "#2e9e4f", "#e08a1e", "#1f6fb4", "#c8343a", "#888888"
COL = {"U(1)": GREEN, "SU(2)": ORANGE, "SU(3)": BLUE}; NAME = {"U(1)": "hypercharge", "SU(2)": "weak", "SU(3)": "strong"}
t = np.array(R["runs_t"]); aPl = R["alpha_Pl"]

# dd1: dimension profile, and runs down from many starts
fig, axs = plt.subplots(1, 3, figsize=(15, 4.6), gridspec_kw={"width_ratios": [1, 1.3, 1.3]})
ax = axs[0]; ax.plot(t, R["dim"], color=RED, lw=2.5)
ax.set_xlabel("e-folds above Planck"); ax.set_ylabel("spacetime dimension d"); ax.set_ylim(1.8, 4.2)
ax.axhline(4, color=GRAY, lw=0.6, ls="--"); ax.axhline(2, color=GRAY, lw=0.6, ls="--")
ax.text(7, 3.9, "d = 4 at Planck", fontsize=8, color=GRAY); ax.text(0.3, 2.1, "d → 2 far above", fontsize=8, color=GRAY)
ax.set_title("a. An illustrative fall from 4 to 2\n(quantum gravity models find a fall toward 2; known)", fontsize=10)
for ax, g, note in [(axs[1], "U(1)", "every start lands on one value: pinned"), (axs[2], "SU(3)", "starts keep their spread: free")]:
    for r in R["runs"][g]: ax.plot(t, r, color=COL[g], lw=1.4, alpha=0.8)
    ax.axhline(aPl[g], color="k", lw=1, ls="--"); ax.text(11.6, aPl[g]*0.6, f"measured at Planck {aPl[g]:.3f}", fontsize=8, ha="left")
    ax.set_yscale("log"); ax.invert_xaxis(); ax.set_xlabel("e-folds above Planck (running down →)"); ax.set_ylabel(f"α ({NAME[g]})")
    lab = f"lands at {np.mean(R['landed'][g]):.2f}, about {np.mean(R['landed'][g])/aPl[g]:.0f}× too strong" if g == "U(1)" else f"lands from {min(R['landed'][g]):.4f} to {max(R['landed'][g]):.3f}"
    ax.set_title(f"{'b' if g=='U(1)' else 'c'}. {NAME[g].capitalize()}: {note}\n{lab}", fontsize=10)
fig.suptitle("DRAFT: a falling dimension pins hypercharge, not the strong force (sign rule, like gravity's term)", fontsize=11)
fig.tight_layout(); fig.savefig("figures/dd1_falling_dimension.png", dpi=130); plt.close(fig)

# dd2: needed push per force vs what dimension options give
fig, ax = plt.subplots(figsize=(10, 4.8))
gs = ["U(1)", "SU(2)", "SU(3)"]; need = [R["c_needed"][g] for g in gs]
ax.barh(range(3), need, color=[COL[g] for g in gs], height=0.5)
for i, (g, v) in enumerate(zip(gs, need)):
    ax.text(v + (0.0015 if v > 0 else -0.0015), i, f"needs d = {4+v:.3f}", va="center", ha="left" if v > 0 else "right", fontsize=9)
ax.axvline(0, color="k", lw=0.8)
ax.axvspan(-0.06, 0, color=RED, alpha=0.06); ax.axvspan(0, 0.06, color=BLUE, alpha=0.06)
ax.text(-0.058, 2.45, "falling dimension (quantum gravity, d → 2)\nsame sign as gravity: only hypercharge\nfull d = 2 is c = −2, pins it at α = 3.1 (100× too strong)", fontsize=8, va="top")
ax.text(0.058, -0.45, "extra dimensions (d > 4)\nright sign for strong and weak\none extra dimension is c = +1:\nstrong pinned at α = 0.90 (47× too strong)", fontsize=8, ha="right", va="bottom")
ax.set_yticks(range(3)); ax.set_yticklabels([NAME[g] for g in gs]); ax.set_xlim(-0.06, 0.06); ax.set_ylim(-0.6, 2.6)
ax.set_xlabel("push needed per e-fold, c = d − 4, for the force to sit at its measured Planck value")
ax.set_title("DRAFT: to pin the strong force at 0.019, spacetime would need d = 4.021 near Planck.\nNo known mechanism gives that fraction; both known options miss by far", fontsize=10)
fig.tight_layout(); fig.savefig("figures/dd2_needed_push.png", dpi=130); plt.close(fig)
print("ok")
