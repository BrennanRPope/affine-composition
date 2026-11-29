"""DRAFT figures for the gravity's-weakness round. Reads results.json."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open("results.json"))
GREEN, ORANGE, RED, BLUE, MAG, GRAY = "#2e9e4f", "#e08a1e", "#c8343a", "#1f6fb4", "#c2189b", "#888888"
MPl = 1.220890e19

# gw1: the strong coupling's chain falls to the wall
fig, axs = plt.subplots(1, 2, figsize=(12, 4.8))
p = np.array(R["path"]); efold = np.log(MPl) - p[:, 0]
ax = axs[0]; ax.plot(efold, p[:, 1], color=BLUE, lw=2.5, label="chain total q (steps composed with a ∘₁ b)")
ax.axhline(-1, color=ORANGE, lw=2, ls="--", label="the wall, −1/k (k = 1)")
dw, dp = R["efolds_Pl_to_wall"], R["efolds_Pl_to_p"]
ax.axvline(dp, color=MAG, lw=1.5); ax.text(dp - 0.4, -0.45, "proton\n44.0 e-folds", color=MAG, ha="right", fontsize=9)
ax.axvline(dw, color=ORANGE, lw=1, ls=":"); ax.text(dw + 0.2, -0.2, f"wall\n{dw:.1f}", color=ORANGE, fontsize=9)
for name, m in [("top quark", 172.57), ("bottom", 4.18), ("charm", 1.27)]:
    x = np.log(MPl/m); ax.axvline(x, color=GRAY, lw=0.6); ax.text(x, 0.03, name, rotation=90, fontsize=7, color=GRAY, va="bottom")
ax.set_xlim(0, 47.5); ax.set_ylim(-1.1, 0.25)
ax.set_xlabel("e-folds of scale below the Planck mass"); ax.set_ylabel("q = α(start)/α(now) − 1")
ax.set_title("a. The strong coupling, as a chain of law steps, falls to −1/k\n45.9 e-folds below Planck; the proton sits 1.9 above it", fontsize=10)
ax.legend(fontsize=8, loc="lower left")
ax = axs[1]
ax.semilogy(R["scan_alpha"], R["scan_ratio"], color=BLUE, lw=2.5, label="m_p / M_Pl from the chain")
ax.semilogy([R["alpha_s_MPl"]], [R["mp_over_MPl"]], "o", color=MAG, ms=9, label=f"measured: {R['mp_over_MPl']:.1e} at α_s ≈ {R['alpha_s_MPl']:.4f}")
ax.set_xlabel("strong coupling at the Planck mass (input from outside)"); ax.set_ylabel("proton mass / Planck mass")
ax.set_title(f"b. One modest number sets the tiny one:\n10% more coupling, ×{R['factor_plus10']:.0f} heavier proton (so ×{R['factor_plus10']**2:.0f} stronger gravity)", fontsize=10)
ax.legend(fontsize=8)
fig.suptitle("gw1 (DRAFT). Route W: gravity looks weak because the proton is light, and the proton is light because the wall is far", fontsize=11)
plt.tight_layout(); plt.savefig("figures/gw1_wall.png", dpi=150); plt.close()

# gw2: the quantum helix reading
fig, axs = plt.subplots(1, 2, figsize=(12, 4.8))
ax = axs[0]
tP = 5.391e-44; tp = 2*np.pi*1.054571817e-34/(1.67262192e-27*2.99792458e8**2); tloop = tp
items = [("Planck tick  t_P", tP, BLUE), ("proton helix turn  h/m_pc²", tp, MAG),
         ("Hawking loop of a\n4.2×10³⁷-proton hole", tloop, ORANGE)]
for i, (lab, t, col) in enumerate(items):
    ax.barh(i, np.log10(t) + 45, color=col, alpha=0.85); ax.text(np.log10(t) + 45.3, i, f"{t:.1e} s", va="center", fontsize=9)
ax.set_yticks(range(3)); ax.set_yticklabels([x[0] for x in items], fontsize=9)
ax.set_xticks(range(0, 25, 4)); ax.set_xticklabels([f"10^{x-45}" for x in range(0, 25, 4)], fontsize=8); ax.set_xlim(0, 26)
ax.set_xlabel("time (seconds, log scale)")
ax.set_title(f"a. Gravity's weakness is a ratio of helix clocks:\nproton turns {R['turn_per_tick']:.1e} rad per Planck tick; squared = α_G = 5.9e-39", fontsize=10)
ax = axs[1]
holes = ["M=1", "a=.5", "a=.9", "a=.3,Q=.5", "M=2,a=1,Q=.8", "M=5,a=3,Q=2"]
ax.bar(range(6), [2]*6, color=GREEN, alpha=0.85); ax.axhline(2, color="k", lw=0.8)
ax.set_xticks(range(6)); ax.set_xticklabels(holes, rotation=25, fontsize=8); ax.set_ylim(0, 2.6)
ax.set_ylabel("horizon area per radian of helix phase\n(in ħG/c³)")
ax.set_title("b. Wind the hole's helix once round its Wick loop:\narea per radian is 2ħG/c³ for every hole (Smarr, known)", fontsize=10)
fig.suptitle("gw2 (DRAFT). Route H: G read as quantum area, ħG/c³ per half radian of the helix. A reading: the size still comes from outside", fontsize=11)
plt.tight_layout(); plt.savefig("figures/gw2_helix.png", dpi=150); plt.close()

# gw3: what the law supplies vs what stays outside
rows = [("composition of the coupling's steps (a ∘₁ b)", "law, exact (W1)", BLUE),
        ("the wall = where the strong force turns strong", "law's −1/k (W2)", BLUE),
        ("tiny number = e^(−2 × wall distance)", "known physics, Wilczek (W4, H5)", GREEN),
        ("α_G = (proton turn per Planck tick)²", "his helix, a reading (H1)", MAG),
        ("G = area per quantum step", "reading of winding-twist (H4)", MAG),
        ("strong coupling at one scale (0.118 at the Z)", "outside: measured", ORANGE),
        ("quark masses, m_p/Λ (bound-state number)", "outside: measured, lattice", ORANGE),
        ("the size of the Planck length itself", "outside: it is the unit", ORANGE)]
fig, ax = plt.subplots(figsize=(11, 4.6))
for i, (a, b, col) in enumerate(rows[::-1]):
    ax.barh(i, 1, color=col, alpha=0.85); ax.text(0.01, i, a, va="center", color="white", fontsize=10, weight="bold")
    ax.text(0.99, i, b, va="center", ha="right", color="white", fontsize=9)
ax.set_xlim(0, 1); ax.set_yticks([]); ax.set_xticks([])
for s in ax.spines.values(): s.set_visible(False)
ax.set_title("gw3 (DRAFT). Where gravity's weakness comes from\nblue = law check   green = known   magenta = his reading   orange = still from outside", fontsize=11)
plt.tight_layout(); plt.savefig("figures/gw3_scorecard.png", dpi=150); plt.close()
print("figures done")
