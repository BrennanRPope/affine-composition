"""6.2.9 pictures. Reads runs_results.json, runs2_results.json and snapshots.npz. About 15 s."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from grain import *

R = json.load(open("runs_results.json")); R2 = json.load(open("runs2_results.json")); S = np.load("snapshots.npz")
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
BLUE, ORANGE, GREEN, RED, GREY = "#2b6cb0", "#dd6b20", "#2f855a", "#c53030", "#718096"

# 1. the bridge
fig, ax = plt.subplots(figsize=(10, 4.6)); ax.axis("off")
rows = [("add force", "+ f", "same", GREEN),
        ("advect: trace back, read between points", "− (u·∇)u", "same, plus a heat-flow step a(1−a)h²/2\n(the grain's own viscosity, ≈ C·U·h)", ORANGE),
        ("diffuse: implicit solve", "+ ν ∇²u", "same (grid Laplacian)", GREEN),
        ("project: remove divergence", "− ∇p,  ∇·u = 0", "exact on the grid at every grain", GREEN)]
ax.text(0.02, 0.95, "Stam's stable fluids (graphics)", weight="bold"); ax.text(0.42, 0.95, "Navier–Stokes term", weight="bold")
ax.text(0.62, 0.95, "what the grain changes", weight="bold")
for i, (a, b, c, col) in enumerate(rows):
    y = 0.78 - 0.2 * i
    ax.add_patch(plt.Rectangle((0.0, y - 0.07), 0.38, 0.14, color=col, alpha=0.15))
    ax.text(0.02, y, a, va="center"); ax.text(0.42, y, b, va="center", family="monospace")
    ax.text(0.62, y, c, va="center", color=col if col != GREEN else "black")
    ax.annotate("", (0.41, y), (0.385, y), arrowprops=dict(arrowstyle="->", color=GREY))
ax.text(0.02, 0.02, "So the graphics fluid is Navier–Stokes run at ν + C·U·h: one dial, the grain h. "
        "In the law's letters (Burgers' lens, page 5.3.2) that is k* = −1/(2(ν + C·U·h)).", style="italic")
fig.savefig("figures/1-the-bridge.png", dpi=150, bbox_inches="tight"); plt.close(fig)

# 2. Burgers
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2))
n = 64; h = TWO_PI / n; x = np.arange(n) * h; nu = 0.05
u = stam_burgers(np.sin(x), nu, 1.5, 0.5 * h)
b = [r for r in R["burgers"] if r["n"] == 64 and r["nu"] == 0.05 and r["cfl"] == 0.5 and r["trace"] == 1][0]
xf = np.linspace(0, TWO_PI, 800)
a1.plot(xf, colehopf_burgers(np.sin, nu, 1.5, xf, m=2048), color=GREY, lw=2, label=f"exact, ν = {nu}")
a1.plot(xf, colehopf_burgers(np.sin, b["nu_eff"], 1.5, xf, m=2048), color=BLUE, lw=1.5, label=f"exact, ν_eff = {b['nu_eff']:.3f}")
a1.plot(x, u, "o", color=ORANGE, ms=4, label="graphics run, 64 cells")
a1.set_xlim(2.0, 4.3); a1.set_xlabel("x"); a1.set_ylabel("u"); a1.legend(frameon=False, fontsize=8)
a1.set_title("A coarse graphics run is exact Burgers at a larger viscosity")
for nuv, col in ((0.05, BLUE), (0.02, GREEN), (0.0, ORANGE)):
    r = sorted([r for r in R["burgers"] if r["nu"] == nuv and r["cfl"] == 0.5 and r["trace"] == 1], key=lambda r: r["n"])
    a2.loglog([r["h"] for r in r], [r["nu_eff"] - nuv for r in r], "o-", color=col, label=f"ν = {nuv}")
hh = np.array([0.012, 0.2]); a2.loglog(hh, 0.25 * hh, "--", color=GREY, label="0.25·h (slope 1)")
a2.set_xlabel("grain h (cell size)"); a2.set_ylabel("ν_eff − ν"); a2.legend(frameon=False, fontsize=8)
a2.set_title("The grain's viscosity grows like h, whatever ν is")
fig.tight_layout(); fig.savefig("figures/2-burgers-grain-is-viscosity.png", dpi=150); plt.close(fig)

# 3. vorticity panels
keys = [("spec_0.0005_12.0", "Navier–Stokes, ν = 0.0005\n(256², spectral)"), ("stam_256_0.0_12.0", "graphics, 256²"),
        ("stam_64_0.0_12.0", "graphics, 64²"), ("spec_0.008_12.0", "Navier–Stokes, ν = 0.008\n(the shape a 64–128² run picks)"),
        ("stam_64_6.0_12.0", "graphics 64² + vorticity\nconfinement (ε = 6)")]
fig, axs = plt.subplots(1, 5, figsize=(15, 3.4))
vm = np.abs(S["spec_0.0005_12.0"]).max()
for ax, (k, t) in zip(axs, keys):
    ax.imshow(S[k], origin="lower", cmap="RdBu_r", vmin=-vm, vmax=vm, extent=[0, TWO_PI, 0, TWO_PI])
    ax.set_title(t, fontsize=9); ax.set_xticks([]); ax.set_yticks([])
fig.suptitle("Spin (vorticity) at t = 12 after the shear layer rolls up", y=1.02)
fig.savefig("figures/3-vorticity-at-each-grain.png", dpi=130, bbox_inches="tight"); plt.close(fig)

# 4. the law's dial
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4))
for nuv, col in ((0.05, BLUE), (0.02, GREEN), (0.0, ORANGE)):
    r = sorted([r for r in R["burgers"] if r["nu"] == nuv and r["cfl"] == 0.5 and r["trace"] == 1], key=lambda r: r["n"])
    a1.semilogx([r["h"] for r in r], [-1 / (2 * r["nu_eff"]) for r in r], "o-", color=col, label=f"ν = {nuv}")
    if nuv:
        a1.axhline(-1 / (2 * nuv), color=col, ls=":", lw=1)
a1.set_xlabel("grain h"); a1.set_ylabel("lens dial k* = −1/(2 ν_eff)"); a1.legend(frameon=False, fontsize=8)
a1.set_title("Coarser grain turns the dial toward 0\n(dotted: the true equations' setting)")
r = sorted([r for r in R["burgers"] if r["nu"] == 0.0 and r["cfl"] == 0.5 and r["trace"] == 1], key=lambda r: r["n"])
a2.loglog([r["h"] for r in r], [2 * r["nu_eff"] for r in r], "o-", color=ORANGE, label="wall −1/k* = 2 ν_eff, ν = 0")
a2.loglog([r["h"] for r in r], [r["h"] for r in r], "--", color=GREY, label="one pixel h")
a2.set_xlabel("grain h"); a2.set_ylabel("wall"); a2.legend(frameon=False, fontsize=8)
a2.set_title("With no viscosity the wall sits at about 0.4 pixel")
fig.tight_layout(); fig.savefig("figures/4-the-law-dial.png", dpi=150); plt.close(fig)

# 5. wavelet dial
w = S["spec_0.0005_12.0"].astype(float); c = wavedec2(w, 6); eps, _ = farge_threshold(c)
wc = waverec2(split(c, eps)); wi = w - wc
fig = plt.figure(figsize=(13, 4)); g = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.4])
for i, (f, t, vmax) in enumerate(((wc, f"coherent part: {R2['12.0']['kept_share']:.1%} of coefficients,\n"
                                     f"{R2['12.0']['enstrophy_kept']:.2%} of the enstrophy", vm),
                                    (wi, "incoherent part (scale ×20)", vm / 20))):
    ax = fig.add_subplot(g[i]); ax.imshow(f, origin="lower", cmap="RdBu_r", vmin=-vmax, vmax=vmax); ax.set_title(t, fontsize=9)
    ax.set_xticks([]); ax.set_yticks([])
ax = fig.add_subplot(g[2]); rows = R2["12.0"]["rows"][:3]; Ns = [r["N"] for r in rows]; xx = np.arange(3)
ax.bar(xx - 0.27, [r["coherent"] for r in rows], 0.27, color=GREEN, label="coherent dial (grid + coherent below it)")
ax.bar(xx, [r["cut"] for r in rows], 0.27, color=BLUE, label="plain cut (only what the grid holds)")
ax.bar(xx + 0.27, [r["stam"] for r in rows], 0.27, color=ORANGE, label="graphics run on that grid")
ax.set_xticks(xx, [f"{N}²" for N in Ns]); ax.set_ylabel("field error at t = 12"); ax.legend(frameon=False, fontsize=8)
ax.set_title("Error at each grain")
fig.tight_layout(); fig.savefig("figures/5-wavelet-dial.png", dpi=140); plt.close(fig)

# 6. reversal
rv = {(r["kind"], r["n"]): r["back"] for r in R["reversal"]}
labels = ["exact 256²", "exact 128²", "coherent only\n128²", "graphics 256²", "graphics 128²", "graphics 64²", "graphics 32²"]
vals = [rv[("spectral", 256)], rv[("spectral", 128)], R2["cvs_reversal"]["back"], rv[("stam", 256)], rv[("stam", 128)],
        rv[("stam", 64)], rv[("stam", 32)]]
fig, ax = plt.subplots(figsize=(9, 3.8))
ax.bar(range(7), vals, color=[BLUE, BLUE, GREEN, ORANGE, ORANGE, ORANGE, ORANGE]); ax.set_yscale("log")
ax.set_xticks(range(7), labels, fontsize=8); ax.set_ylabel("how far from the start after\nrunning to t = 4 and back")
ax.set_title("No viscosity anywhere: what each grain fails to bring back is its arrow of time")
fig.tight_layout(); fig.savefig("figures/6-run-it-backwards.png", dpi=150); plt.close(fig)

# 7. threshold as a drifting fixed point
th = R2["threshold_in_time"]
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 3.8))
a1.semilogy([x["t"] for x in th], [x["eps"] for x in th], "o-", color=GREEN)
a1.set_xlabel("time"); a1.set_ylabel("self-set threshold ε"); a1.set_title("The split's threshold drifts with the flow")
a1.axvspan(6.5, 7.75, color=GREY, alpha=0.15); a1.text(6.6, a1.get_ylim()[0] * 3, "roll-up", fontsize=8)
c8 = wavedec2(S["spec_0.0005_8.0"].astype(float), 6)
d = np.concatenate([y.ravel() for lev in c8[1:] for y in lev]); N = d.size + c8[0].size
E = np.logspace(-4, 1, 300); d2 = np.sort(d ** 2); cs = np.cumsum(d2); idx = np.searchsorted(d2, E ** 2, side="right")
gmap = np.sqrt(2 * np.log(N) * np.where(idx > 0, cs[np.maximum(idx - 1, 0)] / np.maximum(idx, 1), 0))
a2.loglog(E, gmap, color=GREEN, label="next ε from this ε"); a2.loglog(E, E, "--", color=GREY, label="ε = ε")
a2.set_xlabel("ε"); a2.set_ylabel("next ε"); a2.legend(frameon=False, fontsize=8)
a2.set_title("t = 8: one stable fixed point, no number chosen")
fig.tight_layout(); fig.savefig("figures/7-threshold-fixed-point.png", dpi=150); plt.close(fig)
print("figures written")
