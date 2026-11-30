"""DRAFT probability figures. Colour key: green = known, blue = check, magenta = his chain, orange = what's left over."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
G, B, O, M = "#2e7d32", "#1f5fbf", "#e07b00", "#c2185b"; out = __file__.replace("figures.py", "figures/")
res = json.load(open(__file__.replace("figures.py", "results.json")))
labs = [r[0] for r in res["funnel"]]; vals = [r[1] for r in res["funnel"]]
fig, ax = plt.subplots(figsize=(9.5, 4))
bars = ax.bar(range(5), vals, color=["grey", M, G, G, O])
for i, v in enumerate(vals): ax.text(i, v + 0.08, str(v), ha="center")
ax.set_xticks(range(5)); ax.set_xticklabels([l.replace("after ", "after\n") for l in labs], fontsize=8)
ax.set_ylabel("pieces that can ride along with the wave"); ax.set_ylim(0, 4.8)
ax.set_title("pb1. What removes the riding-along pieces (P1-P4). Keeping probability at 1 removes none. Positive energy only bounds them.\n"
             "'Moves at c, so massless' leaves one: light. Only 'nothing is here' removes that, and it is Einstein's vacuum statement.", fontsize=9)
fig.savefig(out + "pb1_funnel.png", dpi=130, bbox_inches="tight"); plt.close(fig)

g = np.linspace(-1, 1, 301); VX, VZ = np.meshgrid(g, g); inside = VX**2 + VZ**2 < 1
fig, axs = plt.subplots(1, 3, figsize=(12, 3.9))
for ax, (a, b, c, title) in zip(axs, [(1, 0, 0, "light riding along (a = 1)\npositive for everyone: allowed"),
                                       (1, 1, 1.5, "spin 1 with c² ≤ 4ab\npositive for everyone: allowed"),
                                       (1, 1, 2.5, "spin 1 with c² > 4ab\nnegative for some observers")]):
    Eo = a*(1 - VZ)**2 + b*VX**2 + (1 - VZ)*c*VX; Eo = np.where(inside, Eo, np.nan)
    im = ax.imshow(np.sign(Eo)*np.abs(Eo)**0.5, extent=[-1, 1, -1, 1], origin="lower", cmap="RdBu", vmin=-1.5, vmax=1.5)
    ax.contour(VX, VZ, np.where(inside, Eo, np.nan), levels=[0], colors="k", linewidths=1)
    ax.set_title(title, fontsize=9); ax.set_xlabel("observer speed across (vx)"); ax.set_ylabel("observer speed along (vz)")
fig.suptitle("pb2. Energy each moving observer sees (blue positive, red negative; black line = zero). Positive energy limits the spin-1 pieces\n"
             "but doesn't rule them out; it's the 'massless at c' step that leaves only light (P2, P3).", fontsize=9, y=1.08)
fig.savefig(out + "pb2_observers.png", dpi=130, bbox_inches="tight"); plt.close(fig)
print("2 figures")
