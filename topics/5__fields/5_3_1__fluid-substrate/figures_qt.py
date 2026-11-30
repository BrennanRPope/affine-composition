"""Pictures for the quantum turbulence round."""
import numpy as np, json, os, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = os.path.dirname(os.path.abspath(__file__)); F = os.path.join(D, "figures")
r = json.load(open(os.path.join(D, "quantum_turbulence_results.json"))); f = np.load(os.path.join(D, "qt_fields.npz"))
x, snaps, gp, ns, ns0 = f["x"], f["snaps"], f["gp"], f["ns"], f["ns0"]; best = r["best_nu"]
fig = plt.figure(figsize=(14, 10)); gs = fig.add_gridspec(3, 4)
vm = np.abs(gp[0]).max()
cols = [0, 2, 4]
for j, i in enumerate(cols):
    a = fig.add_subplot(gs[0, j]); a.pcolormesh(x, x, gp[i].T, cmap="RdBu_r", vmin=-vm, vmax=vm, shading="auto")
    pos = f["pos0"] if i == 0 else (f["posT"] if i == 4 else None)
    if pos is not None:
        a.scatter(pos[:, 0], pos[:, 1], c=np.where(pos[:, 2] > 0, "darkred", "navy"), s=8)
    a.set_title(f"superfluid, blurred, t = {snaps[i]}" + ("\n(dots: each 2π vortex)" if pos is not None else "")); a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([])
    a = fig.add_subplot(gs[1, j]); a.pcolormesh(x, x, ns[i].T, cmap="RdBu_r", vmin=-vm, vmax=vm, shading="auto")
    a.set_title(f"ordinary fluid, viscosity {best}, t = {snaps[i]}"); a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([])
a = fig.add_subplot(gs[0:2, 3])
for nu, c in r["comparisons"].items():
    a.plot(snaps, [c[str(s)]["corr"] for s in snaps], "o-", label=f"ordinary fluid, viscosity {float(nu):g}")
a.plot(snaps, [r["unchanged_baseline_corr"][str(s)] for s in snaps], "k--", lw=2, label="nothing moves (baseline)")
a.set_xlabel("time"); a.set_ylabel("match with blurred superfluid (correlation)"); a.legend(fontsize=7.5)
a.set_title("How well ordinary flow tracks\nthe blurred vortex tangle")
a = fig.add_subplot(gs[2, 0:2]); nus = [float(k) for k in r["comparisons"]]
err = [sum(c[str(s)]["rel_rms"] for s in snaps[1:])/4 for c in r["comparisons"].values()]
a.plot(nus, err, "o-", lw=2, color="C2"); a.axvline(best, color="k", ls=":")
a.set_xlabel("viscosity of the ordinary fluid"); a.set_ylabel("average mismatch (rms, relative)")
a.set_title(f"Best effective viscosity ≈ {best} = {best/(2*np.pi):.2f} × (one vortex's circulation 2π);\nzero viscosity is clearly worse, but the minimum is shallow")
a = fig.add_subplot(gs[2, 2:4]); a.axis("off")
a.text(0, 0.95, "What was run", weight="bold", va="top")
a.text(0, 0.8, "• The law's lift at the imaginary dial, plus a superfluid's self-interaction\n  (Gross–Pitaevskii), in a 192 × 192 box (units: vortex core size).\n"
       "• Two clusters of 10 same-sign 2π vortices close enough to merge, balanced by\n  two opposite clusters (a periodic box needs zero net swirl).\n"
       "• Each vortex blurred over ~10 core sizes, then compared with an ordinary\n  2D fluid started from the same blurred swirl.\n"
       f"• Vortex count {sum(r['gp_counts']['0'])} → {sum(r['gp_counts']['1200'])}: one extra pair appeared early (sound from the start).", va="top", fontsize=9)
fig.suptitle("Figure 6. Tangled 2π vortices, blurred, roughly follow an ordinary fluid with a small viscosity", weight="bold")
fig.tight_layout(); fig.savefig(os.path.join(F, "fig6-quantum-turbulence.png"), dpi=120); plt.close(fig); print("ok")
