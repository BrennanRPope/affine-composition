"""Quantum turbulence through the dial: do tangled 2*pi vortices average into ordinary flow?

The law's lift at an imaginary dial is a complex wave theta (round 2, figure 5C). Adding the self-interaction a real
superfluid has gives the Gross-Pitaevskii equation (units hbar = m = healing length = sound speed = 1):
    i psi_t = -1/2 Lap psi + (|psi|^2 - 1) psi,     swirl only at zeros of psi, each with circulation 2*pi.
Test: two clusters of 12 same-sign quantised vortices close enough that the classical rule says two vortex patches
merge, balanced by two opposite clusters (periodic box needs zero net swirl). Blur the vortex positions over a few
vortex spacings ("coarse-grain") and compare with an ordinary 2D fluid (Navier-Stokes) started from the same blurred
swirl, for several viscosities. If the blurred superfluid follows the ordinary fluid, tangled quantised vortices
average into classical flow; the best-matching viscosity is the effective viscosity the tangle carries.
"""
import numpy as np, json, os, time
D = os.path.dirname(os.path.abspath(__file__)); rng = np.random.default_rng(7)
L, N = 192.0, 256; dx = L/N; x = np.arange(N)*dx; X, Y = np.meshgrid(x, x, indexing="ij")
k1 = 2*np.pi*np.fft.fftfreq(N, dx); KX, KY = np.meshgrid(k1, k1, indexing="ij"); K2 = KX**2 + KY**2
nc, R, Dsep = 10, 25.0, 65.0      # edge speed nc/R = 0.4 < sound speed 1 (first try at 1.5 nucleated new vortices)
centres = [(L/2 - Dsep/2, L/2, +1), (L/2 + Dsep/2, L/2, +1), (L/2 - Dsep/2, 0.0, -1), (L/2 + Dsep/2, 0.0, -1)]
vort = []
for cx, cy, s in centres:
    pts = []
    while len(pts) < nc:                              # random points in a disc, kept >= 3 apart
        r, a = R*np.sqrt(rng.random()), 2*np.pi*rng.random(); p = (cx + r*np.cos(a), cy + r*np.sin(a))
        if all((p[0]-q[0])**2 + (p[1]-q[1])**2 > 100 for q in pts): pts.append(p)
    vort += [(px % L, py % L, s) for px, py in pts]
vort = np.array(vort)
# doubly periodic phase: sum of arg sin(pi (z - z_i)/L) over images in y (net charge zero makes it periodic)
th = np.zeros((N, N))
for xi, yi, s in vort:
    for n in range(-3, 4):
        th += s*np.angle(np.sin(np.pi*((X - xi) + 1j*(Y - yi - n*L))/L))
amp = np.ones((N, N))
for xi, yi, s in vort:
    ddx = (X - xi + L/2) % L - L/2; ddy = (Y - yi + L/2) % L - L/2; r2 = ddx**2 + ddy**2
    amp *= np.sqrt(r2/(r2 + 2.0))
psi = amp*np.exp(1j*th)
# brief imaginary-time relaxation to settle the cores (vortices barely move)
for _ in range(40):
    psi = np.fft.ifft2(np.exp(-K2/2*0.05)*np.fft.fft2(psi)); psi *= np.exp(-(np.abs(psi)**2 - 1)*0.05)
    psi /= np.sqrt((np.abs(psi)**2).mean())

def find_vortices(p):
    a = np.angle(np.roll(p, -1, 0)/p) + np.angle(np.roll(np.roll(p, -1, 0), -1, 1)/np.roll(p, -1, 0)) \
      + np.angle(np.roll(p, -1, 1)/np.roll(np.roll(p, -1, 0), -1, 1)) + np.angle(p/np.roll(p, -1, 1))
    w = np.rint(a/(2*np.pi)).astype(int); return w                           # winding per plaquette
SIG = 10.0
G = np.exp(-K2*SIG**2/2)
def blur(w, g=None):                               # coarse-grained vorticity: 2*pi per vortex, Gaussian width SIG
    dens = w.astype(float)*2*np.pi/dx**2
    return np.real(np.fft.ifft2((G if g is None else g)*np.fft.fft2(dens)))
Ghalf = np.exp(-K2*(SIG**2/2)/2)                   # width SIG/sqrt(2): half-blur twice = full blur
T, dt = 1200.0, 0.05; snaps = [0, 300, 600, 900, 1200]
gp_w, gp_counts, gp_pos = {}, {}, {}
t0 = time.time(); Kin = np.exp(-1j*K2/2*dt/2); n_steps = int(T/dt)
for n in range(n_steps + 1):
    t = n*dt
    if any(abs(t - s) < dt/2 for s in snaps):
        w = find_vortices(psi); key = int(round(t))
        gp_w[key] = blur(w)
        if key == 0: gp_half0 = blur(w, Ghalf)
        gp_counts[key] = (int((w > 0).sum()), int((w < 0).sum()))
        ii, jj = np.nonzero(w); gp_pos[key] = np.c_[x[ii] + dx/2, x[jj] + dx/2, w[ii, jj]]
    if n == n_steps: break
    psi = np.fft.ifft2(Kin*np.fft.fft2(psi)); psi *= np.exp(-1j*(np.abs(psi)**2 - 1)*dt)
    psi = np.fft.ifft2(Kin*np.fft.fft2(psi))
print(f"GP run {time.time()-t0:.0f}s; vortex counts (+,-):", gp_counts)
# ordinary 2D fluid from the same blurred start
Nc = 128; kc = 2*np.pi*np.fft.fftfreq(Nc, L/Nc); KX, KY = np.meshgrid(kc, kc, indexing="ij"); K2 = KX**2 + KY**2
def down(f): return f[::N//Nc, ::N//Nc]
dealias = (np.abs(KX) < 2/3*np.abs(kc).max()) & (np.abs(KY) < 2/3*np.abs(kc).max())
iK2 = np.where(K2 > 0, 1/np.where(K2 > 0, K2, 1), 0)
def ns(w0, nu, T, dt=0.5):
    out = {0: w0.copy()}; wh = np.fft.fft2(w0); E = np.exp(-nu*K2*dt/2); E2 = E*E
    def Nl(h):
        ps = h*iK2; u = np.real(np.fft.ifft2(1j*KY*ps)); v = np.real(np.fft.ifft2(-1j*KX*ps))
        wx = np.real(np.fft.ifft2(1j*KX*h)); wy = np.real(np.fft.ifft2(1j*KY*h))
        return -np.fft.fft2(u*wx + v*wy)*dealias
    for n in range(1, int(T/dt) + 1):
        a = dt*Nl(wh); b = dt*Nl(E*(wh + a/2)); c = dt*Nl(E*wh + b/2); d = dt*Nl(E2*wh + E*c)
        wh = E2*wh + (E2*a + 2*E*(b + c) + d)/6
        t = n*dt
        if any(abs(t - s) < dt/2 for s in snaps): out[int(round(t))] = np.real(np.fft.ifft2(wh))
    return out
gp_w = {s_: down(v_) for s_, v_ in gp_w.items()}; x = x[::N//Nc]; gp_half0 = down(gp_half0)
Gh_c = np.exp(-K2*(SIG**2/2)/2); hb = lambda f: np.real(np.fft.ifft2(Gh_c*np.fft.fft2(f)))
# fair comparison: the ordinary fluid starts half-blurred and its output gets the other half-blur,
# so both sides pass through the same coarse-graining (otherwise thin filaments the blur would hide count as error)
nus = [0.0, 0.2, 0.6, 1.2, 2.5]; cmp = {}; ns_runs = {}
for nu in nus:
    r = ns(gp_half0, nu, T); r = {s_: hb(v_) for s_, v_ in r.items()}; ns_runs[nu] = r
    cmp[nu] = {s: dict(rel_rms=float(np.sqrt(((r[s] - gp_w[s])**2).mean()/(gp_w[s]**2).mean())),
                       corr=float(np.corrcoef(r[s].ravel(), gp_w[s].ravel())[0, 1])) for s in snaps}
    print(f"nu={nu:4.2f} (= {nu/(2*np.pi):.3f} kappa):", {s: round(cmp[nu][s]['corr'], 3) for s in snaps})
best = min(nus, key=lambda nu: sum(cmp[nu][s]['rel_rms'] for s in snaps[1:]))
# a "no motion" baseline: how much does the blurred field change at all?
base = {s: float(np.corrcoef(gp_w[0].ravel(), gp_w[s].ravel())[0, 1]) for s in snaps}
res = dict(best_nu=best, best_nu_over_kappa=best/(2*np.pi), comparisons={str(k): v for k, v in cmp.items()},
           unchanged_baseline_corr=base, gp_counts=gp_counts, sigma_blur=SIG, vortices_per_cluster=nc)
json.dump(res, open(os.path.join(D, "quantum_turbulence_results.json"), "w"), indent=1)
np.savez_compressed(os.path.join(D, "qt_fields.npz"), x=x, snaps=np.array(snaps),
                    gp=np.array([gp_w[s] for s in snaps]), ns=np.array([ns_runs[best][s] for s in snaps]),
                    ns0=np.array([ns_runs[0.0][s] for s in snaps]),
                    pos0=gp_pos[0], posT=gp_pos[int(T)])
assert max(sum(c) for c in gp_counts.values()) <= 1.1*sum(gp_counts[0]), "vortex number grew: flow went supersonic or the grid is too coarse"
print("best nu", best, "baseline (frozen) corr", {s: round(v, 3) for s, v in base.items()})
