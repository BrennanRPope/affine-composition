"""DRAFT figure: what each structure says about the count D."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
rows = [("-1/k point (M1)", "D = 0 only: no positive count", []),
        ("k = 0 additivity (M2)", "any D", "any"),
        ("d = +1 circle (M3)", "any D", "any"),
        ("circle on a lattice (M3)", "menu 2, 3, 4, 6", [2, 3, 4, 6]),
        ("i in each step (M4)", "4", [4]),
        ("d-flip (M4)", "2", [2]),
        ("Klein / torus (M5)", "follows a chosen group", "any")]
fig, ax = plt.subplots(figsize=(10.5, 4.8))
ax.axvspan(2.3, 36.1, color="#1f6fb4", alpha=0.15, label="LIGO–Virgo allowed range (Laghi et al. 2021)")
for i, (name, note, Ds) in enumerate(rows[::-1]):
    if Ds == "any": ax.plot([2.77, 16], [i, i], color="#888888", lw=6, alpha=0.5)
    elif Ds: ax.plot([4*np.log(D) for D in Ds], [i]*len(Ds), "o", ms=10, color="#c2189b")
    else: ax.plot([0.3], [i], "x", ms=10, color="#c8343a")
    ax.text(16.5, i, note, va="center", fontsize=9)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows[::-1]])
ax.set_xlim(0, 24); ax.set_xlabel("area step α = 4 ln D (Planck areas)")
ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.14))
ax.set_title("fc1. What each of the theory's structures says about the states per step D.\n"
             "Grey bar = allows any count; magenta = gives specific counts; they disagree (2 vs 4), so nothing forces one", fontsize=10)
plt.tight_layout(); plt.savefig("figures/fc1_structures.png", dpi=150); plt.close()
