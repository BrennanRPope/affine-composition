"""Pictures for the Cole-Hopf round."""
import numpy as np, json, os, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = os.path.dirname(os.path.abspath(__file__)); F = os.path.join(D, "figures"); P = lambda f: os.path.join(D, f)
r1 = json.load(open(P("colehopf_1d_results.json"))); r2 = json.load(open(P("colehopf_2d_results.json")))
d = np.load(P("ch1d_det.npz")); s = np.load(P("ch1d_sweep.npz")); t = np.load(P("ch1d_turb.npz"))
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
a = ax[0]; a.plot(d["x"], d["psi0"]*np.cos(d["x"])/np.cos(d["x"]).max()*0 + np.cos(d["x"]), color="gray", lw=1, label="start")
a.plot(d["x"], d["u"], lw=3, color="C0", label="Burgers solved directly (nonlinear)")
a.plot(d["x"], d["u_law"], "--", lw=2, color="C1", label="law route: plain heat equation, then back")
a.set_xlabel("x"); a.set_ylabel("fluid speed u"); a.legend(fontsize=8)
a.set_title(f"A. A shock forms; the law's linear route matches\n(max gap {r1['det_max_err']:.1e})")
a = ax[1]; a.semilogy(s["k"], s["res"] + 1e-16, lw=2, color="C2"); a.axvline(s["ks"], color="k", ls="--")
a.text(s["ks"] + 0.4, 1e-6, "k* = −λ/(2ν)\n= −1/(2 × viscosity)", fontsize=9)
a.text(0.4, 1e-14, "k = 0: trivial\n(no lift at all)", fontsize=8)
a.set_xlabel("dial k"); a.set_ylabel("leftover nonlinearity (log scale)")
a.set_title("B. Only one dial setting makes the fluid linear:\nminus nonlinearity over twice the viscosity")
a = ax[2]; x = t["x"]
a.plot(x, t["mean_th"], lw=3, color="k", label="average of 2,000 randomly stirred fluids")
a.plot(x, t["pred"], "--", lw=2, color="C2", label="one closed formula: e^(k²σ²t/2) × heat flow")
a.set_xlabel("x"); a.set_ylabel("lift θ = 1 + k·a (averaged)"); a.legend(fontsize=8)
a.set_title(f"C. Random stirring averages out exactly in the law's lift\n(gap {r1['turb_mean_theta_relerr']:.1%}, sampling noise {r1['turb_mean_theta_sampling_err']:.1%})")
fig.suptitle("Figure 4. One dimension: the law's log move is Cole–Hopf, at dial k* = −1/(2 × viscosity)", weight="bold")
fig.tight_layout(); fig.savefig(os.path.join(F, "fig4-colehopf-1d.png"), dpi=125); plt.close(fig)

fig, ax = plt.subplots(2, 2, figsize=(11, 9.5)); ts = np.array(r2["ts"]); h = r2["hist"]
a = ax[0, 0]
a.semilogy(ts, np.array(h["curl_free"]["err"]) + 1e-12, lw=2, label="no swirl: law route vs direct")
a.semilogy(ts, np.array(h["with_swirl"]["err"]) + 1e-12, lw=2, label="with swirl: law route vs direct")
a.semilogy(ts, h["with_swirl"]["vort_direct"], ":", lw=2, label="swirl in the true flow (rms vorticity)")
a.set_xlabel("time"); a.set_ylabel("size (log)"); a.legend(fontsize=8)
a.set_title("A. 2D: perfect without swirl, stuck with it.\nThe law route has zero swirl, always")
sw = np.load(P("ch2d_swirl.npz")); n = sw["w"].shape[0]; xg = np.arange(n)*2*np.pi/n
a = ax[0, 1]; im = a.pcolormesh(xg, xg, sw["w"].T, cmap="RdBu_r", shading="auto"); plt.colorbar(im, ax=a, label="vorticity")
q = slice(None, None, 4); a.quiver(xg[q], xg[q], sw["u"][q, q].T, sw["v"][q, q].T, color="k", scale=25)
a.set_title("B. The true flow keeps its swirl (colour).\nNo single real lift can draw this"); a.set_aspect("equal")
im_ = np.load(P("ch2d_imag.npz")); a = ax[1, 0]
im = a.pcolormesh(xg if im_["ph"].shape[0] == n else np.arange(im_["ph"].shape[0])*2*np.pi/im_["ph"].shape[0],
                  np.arange(im_["ph"].shape[0])*2*np.pi/im_["ph"].shape[0], im_["ph"].T, cmap="twilight", shading="auto")
plt.colorbar(im, ax=a, label="phase of θ (radians)")
for zx, zy, wnd in im_["zeros"]:
    a.plot(zx, zy, "o", ms=10, color="w", mec="k"); a.text(zx + 0.15, zy + 0.15, f"{int(wnd):+d}×2π", color="w", weight="bold")
a.set_title("C. Turn the dial to imaginary (a superfluid):\nswirl comes only in whole 2π vortices"); a.set_aspect("equal")
c = np.load(P("ch2d_clebsch.npz")); a = ax[1, 1]
im = a.pcolormesh(xg, xg, c["wc"].T, cmap="RdBu_r", shading="auto", vmin=-4, vmax=4); plt.colorbar(im, ax=a, label="vorticity")
a.quiver(xg[q], xg[q], c["ua"][q, q].T, c["va"][q, q].T, color="k", scale=20)
a.set_title("D. Two lifts (Clebsch) draw smooth swirl,\nbut then the motion is no longer linear"); a.set_aspect("equal")
fig.suptitle("Figure 5. Two dimensions: swirl is exactly what the law's log move can't carry linearly", weight="bold")
fig.tight_layout(); fig.savefig(os.path.join(F, "fig5-colehopf-2d-swirl.png"), dpi=125); plt.close(fig)
print("ok")
