"""Cole-Hopf test, 1D. Does the law's log move linearise Burgers, and at which dial?

Burgers (with nonlinearity strength lam): u_t + lam*u*u_x = nu*u_xx + F_x.  Potential u = psi_x:
    psi_t + (lam/2) psi_x^2 = nu psi_xx + F.
Law's lift: theta = 1 + k*a = exp(k*psi)  (psi is the law's own coordinate phi).
Then theta_t - nu theta_xx = [ -(lam/2) k - nu k^2 ] psi_x^2 theta + k F theta.
The bracket vanishes only at k = 0 (trivial) and k* = -lam/(2 nu): the dial must be minus the ratio of
nonlinearity to twice the viscosity. There the fluid equation becomes the LINEAR heat equation (Cole 1951, Hopf 1950).
Checks:
 1. direct Burgers solve == law route (heat equation on theta, back to u) for deterministic forcing;
 2. dial sweep: linearity residual is zero only at k*;
 3. random (white-in-time) forcing = a turbulent setting: the AVERAGE of theta obeys a closed linear equation,
    <theta>(t) = exp(k^2 s^2 t / 2) * heat_flow(theta_0)  (exact), while the average velocity is not -2nu d_x ln<theta>.
"""
import numpy as np, json, os
D = os.path.dirname(os.path.abspath(__file__))
N, Lx = 512, 2*np.pi
x = np.arange(N)*Lx/N; kx = np.fft.fftfreq(N, 1/N)
dx = lambda f: np.real(np.fft.ifft(1j*kx*np.fft.fft(f)))
def heat(f, nu, t): return np.real(np.fft.ifft(np.exp(-nu*kx**2*t)*np.fft.fft(f)))
def burgers_step(u, nu, lam, dt, G=None):           # RK4 with integrating factor for viscosity
    E = np.exp(-nu*kx**2*dt/2); E2 = E*E
    def Nl(v):
        vh = np.fft.fft(v); r = -lam*np.fft.fft(v*np.real(np.fft.ifft(1j*kx*vh)))
        return r if G is None else r + G
    uh = np.fft.fft(u)
    a = dt*Nl(u); b = dt*Nl(np.real(np.fft.ifft(E*(uh + a/2))))
    c = dt*Nl(np.real(np.fft.ifft(E*uh + b/2)))
    d = dt*Nl(np.real(np.fft.ifft(E2*uh + E*c)))
    return np.real(np.fft.ifft(E2*uh + (E2*a + 2*E*(b + c) + d)/6))
out = {}
# ---- 1. deterministic: steady forcing F(x) = 0.3 cos(2x), start psi0 = sin x
nu, lam, T, dt = 0.05, 1.0, 1.5, 2e-4
ks = -lam/(2*nu)
psi0 = np.sin(x); u = dx(psi0); F = 0.3*np.cos(2*x); G = np.fft.fft(dx(F))
for _ in range(int(T/dt)): u = burgers_step(u, nu, lam, dt, G)
th = np.exp(ks*psi0)
for _ in range(int(T/dt)):                           # theta_t = nu theta_xx + k F theta (Strang split)
    th = heat(th, nu, dt/2); th = th*np.exp(ks*F*dt); th = heat(th, nu, dt/2)
u_law = dx(np.log(th))/ks
out["det_max_err"] = float(np.abs(u - u_law).max()); out["det_max_u"] = float(np.abs(u).max())
np.savez(os.path.join(D, "ch1d_det.npz"), x=x, u=u, u_law=u_law, psi0=psi0)
# ---- 2. dial sweep: residual of the heat equation for theta = exp(k psi) along the true solution
psi = psi0.copy(); ksweep = np.linspace(-2.5*abs(ks), 1.0*abs(ks), 141); res = []
uu = dx(psi0);
for _ in range(int(0.5/dt)): uu = burgers_step(uu, nu, lam, dt)   # a nontrivial snapshot
P = np.cumsum(uu)*Lx/N; P -= P.mean()             # psi up to a constant
up = burgers_step(uu, nu, lam, dt); Pp = np.cumsum(up)*Lx/N; Pp -= Pp.mean()
# psi_t from the potential equation (constant fixed by the mean): use the PDE form directly
Pt = nu*dx(dx(P)) - lam/2*dx(P)**2; Pt -= Pt.mean()*0
for kk in ksweep:
    thk = np.exp(kk*(P - P.max())); tht = kk*Pt*thk
    r = tht - nu*dx(dx(thk)); res.append(float(np.linalg.norm(r)/max(np.linalg.norm(thk), 1e-300)))
res = np.array(res); out["k_star"] = ks; out["k_at_min_residual"] = float(ksweep[np.argmin(res[np.abs(ksweep) > 0.5])] if False else ksweep[np.argmin(res + 1e9*(np.abs(ksweep) < 0.5))])
np.savez(os.path.join(D, "ch1d_sweep.npz"), k=ksweep, res=res, ks=ks)
# ---- 3. turbulent setting: white-in-time random forcing, ensemble of M flows
rng = np.random.default_rng(11); M, T3, dt3 = 2000, 1.0, 2e-3; modes = [1, 2, 3]; sm = 0.05
s2 = sum(2*sm**2/2 for m in modes)                 # var of xi per unit time: each cos+sin pair gives sm^2
s2 = len(modes)*sm**2
psi0 = 0.5*np.sin(x); th0 = np.exp(ks*psi0)
TH = np.tile(th0, (M, 1)); U = np.tile(dx(psi0), (M, 1))
def heatM(f, t): return np.real(np.fft.ifft(np.exp(-nu*kx**2*t)*np.fft.fft(f, axis=1), axis=1))
for n in range(int(T3/dt3)):
    xi = np.zeros((M, N))
    for m in modes:
        a = rng.standard_normal((M, 1)); b = rng.standard_normal((M, 1))
        xi += sm*np.sqrt(dt3)*(a*np.cos(m*x) + b*np.sin(m*x))
    TH = heatM(TH*np.exp(ks*xi), dt3)
mean_th = TH.mean(0)
pred = np.exp(ks**2*s2*T3/2)*heat(th0, nu, T3)
out["turb_mean_theta_relerr"] = float(np.abs(mean_th - pred).max()/np.abs(pred).max())
u_true_mean = (dx(np.log(TH).T).T if False else np.array([dx(np.log(t)) for t in TH])).mean(0)/ks
u_naive = dx(np.log(mean_th))/ks
out["turb_mean_u_naive_err_over_max"] = float(np.abs(u_naive - u_true_mean).max()/np.abs(u_true_mean).max())
np.savez(os.path.join(D, "ch1d_turb.npz"), x=x, mean_th=mean_th, pred=pred, u_true=u_true_mean, u_naive=u_naive,
         samples=np.array([dx(np.log(t))/ks for t in TH[:6]]))
out["turb_mean_theta_sampling_err"] = float((TH.std(0)/np.sqrt(M)).max()/np.abs(pred).max())
for k_, v_ in out.items(): print(f"{k_:32s} {v_:.6g}")
assert out["det_max_err"] < 1e-3*out["det_max_u"] + 1e-3
assert abs(out["k_at_min_residual"] - ks) < 0.2
assert out["turb_mean_theta_relerr"] < 4*out["turb_mean_theta_sampling_err"] + 1e-3
print("1D CHECKS PASS")
json.dump(out, open(os.path.join(D, "colehopf_1d_results.json"), "w"), indent=1)
