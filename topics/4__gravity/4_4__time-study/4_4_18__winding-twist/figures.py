import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
r = json.load(open("results.json"))
fig, ax = plt.subplots(1, 2, figsize=(14, 5.6), gridspec_kw={"width_ratios": [1.15, 1]})
a = ax[0]; a.set_aspect("equal"); a.axis("off"); a.set_xlim(-0.3, 6.3); a.set_ylim(-1.9, 2.4)
th = np.linspace(0, 2*np.pi, 200)
def ring(cx, cy, col, lab, direc):
    a.plot(cx + np.cos(th), cy + np.sin(th), color=col, lw=2.5)
    i = 50 if direc > 0 else 150
    a.annotate("", xy=(cx + np.cos(th[i + 3*direc]), cy + np.sin(th[i + 3*direc])), xytext=(cx + np.cos(th[i]), cy + np.sin(th[i])),
               arrowprops=dict(arrowstyle="-|>", color=col, lw=2.5, mutation_scale=18))
    a.text(cx, cy, lab, ha="center", va="center", fontsize=9.5)
ring(1.2, 0.6, "#3b6ea5", "helix winding\n(time tE, x)\ncloses at 2 pi", +1)
ring(4.8, 0.6, "#4a9a5b", "twist about\nthe horizon line\n(y, z)", +1)
a.text(3.0, 1.2, "one hand:\nsame turn", ha="center", fontsize=10, weight="bold", color="#333")
a.annotate("", xy=(3.7, 0.6), xytext=(2.3, 0.6), arrowprops=dict(arrowstyle="<->", color="#333", lw=2))
a.text(3.0, -1.1, "other hand: same size, opposite sign (the d-flip)\nso twist h = +w or -w, never 0 when it winds (W3, W5)", ha="center", fontsize=9.5)
a.set_title("(a) At a horizon, for light's and the wave's own fields,\nthe helix's winding and the twist are locked", fontsize=11)
b = ax[1]; t = r["free_winders"]; names = list(t); vals = [t[n] for n in names]
b.barh(range(len(names)), vals, color=["#4a9a5b" if v == 0 else "#d1813a" for v in vals])
b.set_yticks(range(len(names))); b.set_yticklabels(names, fontsize=9.5); b.invert_yaxis()
for i, v in enumerate(vals): b.text(v + .05, i, str(v), va="center", fontsize=10)
b.set_xlim(0, 3); b.set_xlabel("states that wind with zero twist")
b.set_title("(b) Only potentials (gauge pieces) can wind\nwithout twisting; one-handed fields can't (W4)", fontsize=11)
fig.suptitle("Does the helix's winding force horizon steps to twist?  Yes, for gauge-free fields   (DRAFT)", fontsize=13, weight="bold")
fig.tight_layout(); fig.savefig("figures/wt1_winding_twist.png", dpi=130, bbox_inches="tight")
