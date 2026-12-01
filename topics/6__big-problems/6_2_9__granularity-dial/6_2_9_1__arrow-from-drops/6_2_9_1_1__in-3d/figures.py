"""Pictures for 6.2.9.1.1, from runs_results.json (and the parent page's 2D runs for comparison)."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from checks import R, stretched  # noqa: E402  (checks prints its results too)

R2 = json.load(open("../runs_results.json"))
os.makedirs("figures", exist_ok=True)
TC = {0.25: "#8fb8ef", 0.5: "#2a6fdb", 1.0: "#d08a17", 2.0: "#c23b3b"}
cases = [r for r in R if "back" in r and r["name"] != "exact" and r["every"] == 0.125]

fig, ax = plt.subplots(1, 2, figsize=(11, 4.8))
x = np.logspace(-3, 0.5)
for a in ax:
    a.loglog(x, x, "k-", lw=1); a.fill_between(x, x / 2, 2 * x, color="k", alpha=0.06)
for r in R2:
    if "back" in r and r["name"].split(":")[0] in ("hard", "soft", "cut") and r.get("every", 0.25) == 0.25:
        ax[0].loglog(r["D"], r["back"], ".", color="0.6", ms=6)
for r in cases:
    ax[0].loglog(r["D"], r["back"], "s" if r["name"] == "stam" else "o", color=TC[r["T"]], ms=7)
ax[0].set_xlabel("what the setting drops, D = √(Σ dₙ²)"); ax[0].set_ylabel("back-to-start error")
ax[0].set_xlim(5e-3, 3); ax[0].set_ylim(5e-3, 4)
ax[0].set_title("In 3D small drops leave the 2D line (grey)\nand climb further the longer the run")
for r in cases:
    if r["D"] < 0.15:
        ax[1].loglog(stretched(r), r["back"], "o", color=TC[r["T"]], ms=7)
ax[1].set_xlabel("drops stretched by the flow before they get home"); ax[1].set_ylabel("back-to-start error")
ax[1].set_xlim(5e-3, 5); ax[1].set_ylim(5e-3, 5)
ax[1].set_title("Small drops: the stretched drops fit\n(the law at k > 0)")
from matplotlib.lines import Line2D
h = [Line2D([], [], color=TC[T], marker="o", ls="", label=f"3D, out and back for T = {T}") for T in TC]
h += [Line2D([], [], color="k", marker="s", ls="", label="3D graphics solver"),
      Line2D([], [], color="0.6", marker=".", ls="", label="2D filters (6.2.9.1)")]
ax[0].legend(handles=h, fontsize=8, loc="lower right")
fig.tight_layout(); fig.savefig("figures/1-small-drops-ride-the-stretch.png", dpi=130); plt.close(fig)
print("ok")
