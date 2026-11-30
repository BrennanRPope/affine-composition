import numpy as np, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import fluid_lens as fl
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(os.path.join(D, "swirl_results.json")))
P = np.load(os.path.join(D, "swirl_pictures.npz"))
x = y = np.linspace(-4, 4, 401); X, Y = np.meshgrid(x, y); om = 2*np.exp(-(X**2 + Y**2))
fig, ax = plt.subplots(2, 2, figsize=(11.5, 10))
# (a) the lift between vortices
z, s = fl.into_vortices(om, x, y, scale=1/60)
g = np.linspace(-2.2, 2.2, 300); GX, GY = np.meshgrid(g, g); pts = (GX + 1j*GY).ravel()
ph = np.mod(fl.crowd_phase(z, s, pts), 2*np.pi).reshape(GX.shape)
a = ax[0, 0]; a.imshow(ph, extent=[g[0], g[-1], g[0], g[-1]], origin="lower", cmap="twilight")
a.plot(z.real, z.imag, "k.", ms=5); a.add_patch(plt.Circle((0, 0), 1, fill=False, color="w", ls="--"))
a.set_title("(a) Into: 60 vortices, each exactly 2π.\nColour = the lift's phase; it winds once round each dot, smooth between")
a.set_xlabel("x (core radii)"); a.set_ylabel("y")
# (b) speed profile
def lo(z, c): r2 = np.abs(z)**2 + 1e-300; return (1 - np.exp(-r2/c**2))/r2*(1j*z)
r = np.linspace(0.02, 3, 120); th = np.linspace(0, 2*np.pi, 24, endpoint=False)
a = ax[0, 1]; a.plot(r, (1 - np.exp(-r**2))/r, "k", lw=3, label="Lamb–Oseen vortex (target)")
for N, c in [(25, "C3"), (400, "C2")]:
    z, s = fl.into_vortices(om, x, y, scale=1/N); d = 1.5*np.sqrt(np.pi/N)
    sp = [np.mean(np.real(np.conj(1j*np.exp(1j*th))*fl.crowd_velocity(z, s, rr*np.exp(1j*th), d, 1/N))) for rr in r]
    a.plot(r, sp, c + "--", lw=2, label=f"Out of: crowd of {N}, blurred over 1.5 spacings")
a.set_xlabel("distance from centre (core radii)"); a.set_ylabel("swirl speed (target total circulation 2π)")
a.set_title("(b) Out of: the crowd's blurred speed vs the smooth vortex"); a.legend(fontsize=8.5); a.grid(alpha=.3)
# (c) error vs count
N = R["lamb_oseen"]["N"]; L = R["lamb_oseen"]; a = ax[1, 0]
a.loglog(N, L["even_vs_raw"], "C2-o", lw=2, label=f"Lamb–Oseen, even placement (∝ N^{R['lamb_oseen_slopes']['even_vs_raw']:.2f})")
a.loglog(N, L["random_vs_raw"], "C3-^", lw=2, label=f"Lamb–Oseen, random placement (∝ N^{R['lamb_oseen_slopes']['random_vs_raw']:.2f})")
a.loglog(N, R["rankine_even_vs_raw"], "C0-s", lw=2, label=f"Rankine (sharp edge), even (∝ N^{R['rankine_slope']:.2f})")
a.loglog(N, R["shear_even_vs_raw"], "C4-d", lw=2, label=f"shear layer, even (∝ N^{R['shear_slope']:.2f})")
a.set_xlabel("number of 2π vortices"); a.set_ylabel("error in the flow (rms, relative)")
a.set_title("(c) The match improves as the crowd grows"); a.legend(fontsize=8); a.grid(alpha=.3, which="both")
# (d) run
a = ax[1, 1]; a.plot(P["z0"].real, P["z0"].imag, ".", color="0.6", ms=4, label="start")
a.plot(P["z1"].real, P["z1"].imag, "C1.", ms=4, label="after one turn of the core")
a.add_patch(plt.Circle((0, 0), 1, fill=False, color="k", ls="--")); a.set_aspect("equal"); a.set_xlim(-3, 3); a.set_ylim(-3, 3)
a.set_title(f"(d) Run: 400 vortices move themselves for one turn.\nerror vs Lamb–Oseen {R['run']['before']:.1%} → {R['run']['after']:.1%}")
a.legend(fontsize=8.5, loc="upper right"); a.set_xlabel("x (core radii)")
fig.suptitle("Worked example 2: swirl as a crowd of 2π vortices", fontsize=14); fig.tight_layout()
os.makedirs(os.path.join(D, "figures"), exist_ok=True); fig.savefig(os.path.join(D, "figures/ex2-swirl-vortex-crowd.png"), dpi=120)
