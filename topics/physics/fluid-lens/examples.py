"""Worked examples A and B for the fluid lens (layers 1 and 2). Light: a few seconds."""
import numpy as np, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fluid_lens as fl
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = os.path.dirname(os.path.abspath(__file__)); out = {}

# ---- Example A: compose a growth factor through a churning setting -------------------------------
rng = np.random.default_rng(3); k = 1.0; M, N, tau, s = 20000, 400, 30.0, 0.012
g = np.zeros((M, N)); x = rng.standard_normal(M)*s
for n in range(N):                       # correlated over ~30 steps, like eddies (Ornstein-Uhlenbeck)
    x = x*np.exp(-1/tau) + rng.standard_normal(M)*s*np.sqrt(1 - np.exp(-2/tau)); g[:, n] = x + 0.004
steps = fl.out_of(g, k)                  # each step is an element of the law (Gaussian in the lens)
Ns = [25, 50, 100, 200, 300, 400]; truth, lens, naive = [], [], []
for n in Ns:
    truth.append(fl.compose(steps[:, :n], k).mean())
    lens.append(fl.average(steps[:, :n], k))
    naive.append(fl.compose(steps[:, :n].mean(0), k))   # average first, compose after (drops k*Cov)
out["A"] = dict(N=Ns, truth=truth, lens=lens, naive=naive,
                lens_err=abs(lens[-1]/truth[-1]-1), naive_err=abs(naive[-1]/truth[-1]-1),
                truth_noise=float(fl.compose(steps, k).std()/np.sqrt(M)/truth[-1]))

# ---- Example B1: a shock forms in a 1D flow; direct solve vs the lens route ------------------------
lens1 = fl.FieldLens(viscosity=0.05, nonlinearity=1.0); Nx = 512
xg = np.arange(Nx)*2*np.pi/Nx; kx = np.fft.fftfreq(Nx, 1/Nx)
u0 = np.sin(xg); F = 0.3*np.cos(2*xg); T = 1.5
def direct(u, T, dt=2e-4):
    E = np.exp(-lens1.nu*kx**2*dt/2); E2 = E*E; G = np.fft.fft(np.real(np.fft.ifft(1j*kx*np.fft.fft(F))))
    def Nl(v): return -lens1.lam*np.fft.fft(v*np.real(np.fft.ifft(1j*kx*np.fft.fft(v)))) + G
    for _ in range(int(T/dt)):
        uh = np.fft.fft(u); a = dt*Nl(u); b = dt*Nl(np.real(np.fft.ifft(E*(uh + a/2))))
        c = dt*Nl(np.real(np.fft.ifft(E*uh + b/2))); d = dt*Nl(np.real(np.fft.ifft(E2*uh + E*c)))
        u = np.real(np.fft.ifft(E2*uh + (E2*a + 2*E*(b + c) + d)/6))
    return u
u_dir = direct(u0, T)
u_lens = lens1.out_of(lens1.run(lens1.into(u0), T, F=F, steps=3000))
out["B1"] = dict(dial=lens1.k, max_err=float(np.abs(u_dir-u_lens).max()), max_u=float(np.abs(u_dir).max()))

# ---- Example B2: the lens checks a 2D flow before it starts -----------------------------------------
lens2 = fl.FieldLens(viscosity=0.1); n2 = 128; X, Y = np.meshgrid(np.arange(n2)*2*np.pi/n2, np.arange(n2)*2*np.pi/n2)
psi = np.sin(X)*np.cos(Y) + 0.5*np.cos(2*X)
ux, uy = np.cos(X)*np.cos(Y) - np.sin(2*X), -np.sin(X)*np.sin(Y)          # grad psi: no swirl
r2 = (X-np.pi)**2 + (Y-np.pi)**2; vth = (1 - np.exp(-r2/0.3))/np.maximum(r2, 1e-12)  # Lamb-Oseen-like swirl
sx, sy = -(Y-np.pi)*vth, (X-np.pi)*vth
shares = {}
for name, u in [("no swirl", (ux, uy)), ("plus one swirl", (ux + 0.5*sx, uy + 0.5*sy)),
                ("mostly swirl", (0.2*ux + sx, 0.2*uy + sy))]:
    shares[name] = lens2.swirl_share(u)
    try: lens2.into(u); shares[name+" accepted"] = True
    except ValueError as e: shares[name+" accepted"] = False; shares[name+" message"] = str(e)
th = lens2.into((ux, uy)); bx, by = lens2.out_of(th)
out["B2"] = dict(shares=shares, roundtrip_err=float(max(np.abs(bx-ux).max(), np.abs(by-uy).max())))
json.dump(out, open(os.path.join(D, "examples_results.json"), "w"), indent=1)
print(json.dumps(out, indent=1, default=str))

# ---- pictures --------------------------------------------------------------------------------------
os.makedirs(os.path.join(D, "figures"), exist_ok=True)
fig, ax = plt.subplots(figsize=(7, 4.4))
ax.plot(Ns, truth, "k-o", lw=2.5, label="truth: compose each of 20,000 paths, then average")
ax.plot(Ns, lens, "C2--s", lw=2, label="lens: average(paths)  (two numbers)")
ax.plot(Ns, naive, "C3:^", lw=2, label="average the setting first, then compose")
ax.set_xlabel("number of steps along the path"); ax.set_ylabel("mean composed growth factor")
ax.set_title(f"Example A: a growth factor through a churning setting\nlens off by {out['A']['lens_err']:.1%},"
             f" (truth's own noise ±{out['A']['truth_noise']:.1%}); average-first off by {out['A']['naive_err']:.0%}, at 400 steps")
ax.legend(fontsize=8.5); ax.grid(alpha=.3); fig.tight_layout(); fig.savefig(os.path.join(D, "figures/exA-churning-setting.png"), dpi=130)

fig, axs = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw=dict(width_ratios=[1.3, 1]))
axs[0].plot(xg, u0, color="0.7", label="start")
axs[0].plot(xg, u_dir, "k", lw=3, label="direct fluid solver")
axs[0].plot(xg, u_lens, "C1--", lw=1.8, label="lens: into → heat flow → out_of")
axs[0].set_title(f"Example B1: a stirred flow forms a shock (1D)\nlens matches the solver to {out['B1']['max_err']:.0e}")
axs[0].set_xlabel("position"); axs[0].set_ylabel("flow speed"); axs[0].legend(fontsize=8.5); axs[0].grid(alpha=.3)
names = ["no swirl", "plus one swirl", "mostly swirl"]; vals = [shares[nm] for nm in names]
cols = ["C2" if shares[nm+" accepted"] else "C3" for nm in names]
axs[1].bar(names, vals, color=cols); axs[1].set_ylim(0, 1); axs[1].set_ylabel("share of flow energy that is swirl")
for i, v in enumerate(vals): axs[1].text(i, v + .03, ("accepted" if cols[i] == "C2" else "refused") + f"\n{v:.0%}", ha="center", fontsize=9)
axs[1].set_title("Example B2: the lens checks for swirl first (2D)\ngreen = lens is exact, red = needs the vortex layer")
fig.tight_layout(); fig.savefig(os.path.join(D, "figures/exB-shock-and-swirl-check.png"), dpi=130)
