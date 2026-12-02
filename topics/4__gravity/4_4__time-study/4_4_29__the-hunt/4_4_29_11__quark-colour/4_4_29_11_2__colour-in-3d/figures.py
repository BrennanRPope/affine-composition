"""Draws figures/c3d1_colour_in_3d.png from scan_results.json (and one fresh relaxed field on the diagonal grid)."""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import grain
R = json.load(open("scan_results.json"))
INK, MUTED, C = "#1a1a1a", "#6b6b6b", {"001": "#2a6fdb", "110": "#e08a1e", "111": "#0f9d74"}
NAME = {"001": "along an axis", "110": "along a face diagonal", "111": "along the body diagonal"}
fig = plt.figure(figsize=(14, 8.6))

# 1. the three grids seen down the strands
for n, k in enumerate(("001", "110", "111")):
    ax = fig.add_axes([0.03 + 0.105 * n, 0.58, 0.1, 0.3]); ax.set_aspect("equal"); ax.axis("off")
    b1, b2, links, plaq, ell = grain.lattice(k); s = 1 / grain.h
    P = np.array([i * b1 + j * b2 for i in range(-4, 5) for j in range(-4, 5)]) * s
    keep = np.hypot(*P.T) < 2.2; ax.scatter(*P[keep].T, s=9, color=INK)
    for o in links:
        v = (o[0] * b1 + o[1] * b2) * s
        ax.annotate("", xy=v, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=C[k], lw=2))
    ax.set_xlim(-2.3, 2.3); ax.set_ylim(-2.3, 2.3)
    ax.set_title(f"{NAME[k]}\n({k[0]},{k[1]},{k[2]})", fontsize=9.5, color=INK)
fig.text(0.03, 0.93, "1. The cubic grid of cells seen down the strands", fontsize=12, color=INK)
fig.text(0.03, 0.53, "Arrows: the cell links the strands' fields cross.\nTurn symmetry: 4-fold, 2-fold, 3-fold.",
         fontsize=8.5, color=MUTED)

# 2. energy against row angle
ax = fig.add_axes([0.40, 0.58, 0.27, 0.3])
for k in ("001", "110", "111"):
    d = R["scan"][k]; a = [x["start"] for x in d] + [180]; e = [x["energy"] for x in d] + [d[0]["energy"]]
    e0 = min(e); mult = 100 if k == "111" else 1
    ax.plot(a, [(x - e0) * 1000 * mult for x in e], "-o", ms=4, lw=2, color=C[k],
            label=NAME[k] + (" (x100)" if mult > 1 else ""))
ax.set_xticks(range(0, 181, 30)); ax.set_xlabel("row angle (degrees)", fontsize=9.5)
ax.set_ylabel("extra energy per length (x 10^-3)", fontsize=9.5)
ax.legend(fontsize=8.5, frameon=False, loc="upper center"); ax.grid(color="#e7e7e7", lw=0.6)
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
ax.set_title("2. Where the row wants to point", loc="left", fontsize=12, color=INK)

# 3. cost per length by direction, three cell sizes
ax = fig.add_axes([0.74, 0.58, 0.23, 0.3])
hs = sorted(R["h_scan"], key=float)
for n, hh in enumerate(hs):
    d = R["h_scan"][hh]
    e001 = min(d["001@0.0"][0], d["001@45.0"][0]); e111 = min(d["111@0.0"][0], d["111@30.0"][0])
    ax.bar(n - 0.18, (e111 - e001) * 1000, 0.34, color=C["111"])
    ax.bar(n + 0.18, abs(d["111@0.0"][0] - d["111@30.0"][0]) * 1000, 0.34, color="#9bd8c4")
    ax.text(n - 0.18, (e111 - e001) * 1000 + 3, f"{(e111 - e001) * 1000:.0f}", ha="center", fontsize=8.5)
ax.set_xticks(range(len(hs))); ax.set_xticklabels([f"cell {h}" for h in hs], fontsize=9)
ax.set_ylabel("energy per length (x 10^-3)", fontsize=9.5)
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
ax.set_title("3. Diagonal's extra cost vs its pin", loc="left", fontsize=12, color=INK)
ax.text(0, -0.24, "dark: extra cost of running diagonal, not axis\nlight: depth of the diagonal's 3-way pin (too small to see)",
        transform=ax.transAxes, fontsize=8, color=MUTED)

# 4. relaxed held quark on the two grids, best orientations dashed
for n, (k, a, orient) in enumerate((("001", 45.0, (45, 135)), ("111", 30.0, (30, 90, 150)))):
    G = grain.Grid(k, R=9.0); r, G, psi, ph = grain.run(k, a, 3000, G)
    ax = fig.add_axes([0.05 + 0.33 * n, 0.06, 0.28, 0.4]); ax.set_aspect("equal")
    m = G.free
    sc = ax.tricontourf(G.X[m], G.Y[m], abs(psi[0][m]) * abs(psi[1][m]), levels=20, cmap="Greys_r")
    for o in orient:
        t = np.radians(o); ax.plot([-4 * np.cos(t), 4 * np.cos(t)], [-4 * np.sin(t), 4 * np.sin(t)], "--", color=C[k], lw=1.6)
    ax.set_xlim(-4.5, 4.5); ax.set_ylim(-4.5, 4.5); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(f"4{'ab'[n]}. Held quark {NAME[k]}: {len(orient)} best row directions", loc="left", fontsize=11, color=INK)
fig.text(0.69, 0.36, "What it comes to", fontsize=12, color=INK)
fig.text(0.69, 0.33,
         "Strands run where they are cheapest:\nalong a grid axis. There the row has\n"
         "two best directions (45 degrees to the\naxes on finer cells). Two places, not three.\n\n"
         "Only the body diagonal has a 3-way\nturn, and its pin is 350 times weaker,\n"
         "while running that way costs\n3000 times the pin. So the grain\ngives no three colours.",
         fontsize=10, color=INK, va="top")
fig.savefig("figures/c3d1_colour_in_3d.png", dpi=120)
