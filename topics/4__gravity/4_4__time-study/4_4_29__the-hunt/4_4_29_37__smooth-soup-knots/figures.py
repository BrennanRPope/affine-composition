"""4.4.29.37 pictures -> figures/. Reads runs_*.txt, knot_slices.npz and decay/decay_scope_fit.npz."""
import numpy as np, json, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, AQUA, YELLOW, GRAY, INK = "#257de0", "#f47230", "#00b894", "#f2a600", "#9c9c9c", "#191919"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": GRAY, "axes.labelcolor": INK, "xtick.color": "#666666",
                     "ytick.color": "#666666", "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2})

def log(path):
    rows = []
    for line in open(path):
        p = [t for t in line.split() if t != "Q"]
        if p and p[0].isdigit():
            rows.append([float(x) for x in p])
    return np.array(rows)  # step E E2 E4 core rms min_n3 Q seconds

RUNS = [("runs_80_0.1_1.0_1.6.txt", "twist on, small start", BLUE), ("runs_80_0.1_1.0_2.4.txt", "twist on, large start", AQUA),
        ("runs_96_0.1_2.0_2.2.txt", "twist doubled", YELLOW), ("runs_80_0.1_0.0_1.6.txt", "twist off (commuting values)", ORANGE)]

# 1. the knot: two linked loops, and a cut through it with and without the twist cost
S = np.load("knot_slices.npz")
fig = plt.figure(figsize=(12, 4))
ax = fig.add_subplot(1, 3, 1, projection="3d")
for key, col, lab in [("loop_south", BLUE, "where the field points south"), ("loop_east", ORANGE, "where it points east")]:
    p = S[key]; ax.scatter(p[:, 0], p[:, 1], p[:, 2], s=3, c=col, label=lab, depthshade=False)
ax.set_title("The knot: two lines of the field,\nlinked once (Hopf charge 1)", fontsize=10)
ax.set_xlim(-2.5, 2.5); ax.set_ylim(-2.5, 2.5); ax.set_zlim(-2.5, 2.5); ax.set_box_aspect((1, 1, 1))
ax.legend(loc="lower left", fontsize=8, frameon=False); ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])
for i, (key, title) in enumerate([("knot", "With the twist cost: held at a fixed size\n(after 1,900 steps)"),
                                   ("bare", "Without it: shrunk to a few cells\n(after 400 steps)")]):
    a = fig.add_subplot(1, 3, i + 2); N = int(S[key + "_N"]); L = N*0.1/2
    im = a.imshow(S[key + "_n3_xz"].T, origin="lower", extent=[-L, L, -L, L], cmap="RdBu", vmin=-1, vmax=1)
    a.set_title(title, fontsize=10); a.set_xlabel("x"); a.set_ylabel("z")
fig.colorbar(im, ax=fig.axes[1:], shrink=0.8, label="n₃ (blue = vacuum, red = core)")
fig.savefig("figures/fig1_knot.png", dpi=130, bbox_inches="tight"); plt.close(fig)

# 2. size and charge over the relaxation
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 3.8))
for path, lab, col in RUNS:
    try: d = log(path)
    except FileNotFoundError: continue
    a1.plot(d[:, 0], d[:, 4], color=col, label=lab, marker="o", ms=3)
    a2.plot(d[:, 0], -d[:, 7], color=col, label=lab, marker="o", ms=3)
a1.set_xlabel("relaxation step"); a1.set_ylabel("core radius (length unit √(k₄/k₂) at k₄ = 1)")
a1.set_title("Core size: settles with the twist cost, collapses without", fontsize=10); a1.legend(frameon=False, fontsize=8)
a2.set_xlabel("relaxation step"); a2.set_ylabel("knot count |Q|"); a2.set_ylim(-0.05, 1.1)
a2.set_title("Without the twist cost the knot shrinks below\nthe grid and the count drains away", fontsize=10)
fig.savefig("figures/fig2_size.png", dpi=130, bbox_inches="tight"); plt.close(fig)

# 3. Derrick: energy against size
d = log(RUNS[0][0]); E2, E4 = d[-1, 2], d[-1, 3]
s = np.linspace(0.2, 2.5, 300)
fig, a = plt.subplots(figsize=(6.4, 4))
a.plot(s, E2*s + E4/s, color=BLUE, label="stretch + twist: a lowest point, a size of its own")
a.plot(s, E2*s, color=ORANGE, label="stretch only (commuting values): cheaper smaller, all the way down")
a.plot(s, E2*s + E4/s + 40*s**3, color=YELLOW, label="plus a hot soup's pressure: squeezes, moves the size inward")
a.axvline(np.sqrt(E4/E2), color=GRAY, lw=1, ls=":")
a.set_xlabel("size, relative to the relaxed knot"); a.set_ylabel("energy (grid units)"); a.set_ylim(0, 900)
a.set_title("Why the twist cost holds a size and pressure cannot", fontsize=10); a.legend(frameon=False, fontsize=8)
fig.savefig("figures/fig3_derrick.png", dpi=130, bbox_inches="tight"); plt.close(fig)

# 4. decay as soup hits: one hit rate across 30 decades, and the clocks
D = np.load("decay/decay_scope_fit.npz"); R = json.load(open("decay/decay_scope_results.json"))
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.5, 4))
model = D["logT"] - D["res"]
a1.plot([-8, 24], [-8, 24], color=GRAY, lw=1)
a1.scatter(model, D["logT"], color=BLUE, s=28, zorder=3)
a1.set_xlabel("log₁₀ half-life from one hit rate × tear chance (s)"); a1.set_ylabel("log₁₀ measured half-life (s)")
a1.set_title(f"One hit rate (10^{R['log10_hit_rate_per_s']:.1f}/s) fits 16 nuclei over 30 decades\n"
             f"(scatter {R['rms_residual_decades']} decades; tear chance borrowed from Gamow)", fontsize=10)
HBAR = 6.582e-16  # eV s
clocks = [("entanglement forms\n(232 as, simulated)", 232e-18, ORANGE), ("one nuclear hit\n(fitted rate)", 10**-R['log10_hit_rate_per_s'], BLUE),
          ("fastest strong decays", 1e-23, AQUA)]
for i, (lab, t, col) in enumerate(clocks):
    a2.scatter([np.log10(t)], [i], s=80, color=col, zorder=3)
    a2.annotate(f"{lab}\nħ/t ≈ {HBAR/t:.2g} eV", (np.log10(t), i), xytext=(8, -4), textcoords="offset points", fontsize=8)
a2.set_yticks([]); a2.set_ylim(-0.6, 2.8); a2.set_xlim(-24, -12)
a2.set_xlabel("log₁₀ time (s)")
a2.set_title("Not one clock: each system ticks at ħ/(its energy),\nabout 5 decades apart", fontsize=10)
a2.spines["left"].set_visible(False)
fig.savefig("figures/fig4_decay.png", dpi=130, bbox_inches="tight"); plt.close(fig)
print("figures written")
