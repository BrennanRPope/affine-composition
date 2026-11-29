"""Cole-Hopf test, 2D. Where does swirl (vorticity) break the law's log move, and do more dials help?

2D Burgers: u_t + (u.grad)u = nu Lap u.  Law route: theta = exp(k* psi), k* = -1/(2 nu), heat equation, u = grad(ln theta)/k*.
 a. curl-free start: law route == direct solve.
 b. start with swirl: the law route has exactly zero vorticity (curl of a gradient), so it cannot follow; error stays.
 c. imaginary dial (theta complex, Schrodinger/Madelung): u = grad arg(theta) carries swirl ONLY as point vortices at
    zeros of theta, each with circulation exactly 2*pi*n (quantised, like a superfluid).
 d. two lifts (Clebsch form u = grad(phi) + alpha*grad(beta)) carry smooth swirl, omega = grad(alpha) x grad(beta),
    but their evolution is transport (D alpha/Dt = D beta/Dt = 0), which is not linear.
"""
import numpy as np, json, os
D = os.path.dirname(os.path.abspath(__file__))
N = 64; L = 2*np.pi; x = np.arange(N)*L/N; X, Y = np.meshgrid(x, x, indexing="ij")
k1 = np.fft.fftfreq(N, 1/N); KX, KY = np.meshgrid(k1, k1, indexing="ij"); K2 = KX**2 + KY**2
dX = lambda f: np.real(np.fft.ifft2(1j*KX*np.fft.fft2(f))); dY = lambda f: np.real(np.fft.ifft2(1j*KY*np.fft.fft2(f)))
heat = lambda f, nu, t: np.real(np.fft.ifft2(np.exp(-nu*K2*t)*np.fft.fft2(f)))
curl = lambda u, v: dX(v) - dY(u)
def step(u, v, nu, dt):
    E = np.exp(-nu*K2*dt/2); E2 = E*E
    def Nl(a, b): return (np.fft.fft2(-(a*dX(a) + b*dY(a))), np.fft.fft2(-(a*dX(b) + b*dY(b))))
    uh, vh = np.fft.fft2(u), np.fft.fft2(v); back = lambda h: np.real(np.fft.ifft2(h))
    A = [dt*z for z in Nl(u, v)]
    B = [dt*z for z in Nl(back(E*(uh + A[0]/2)), back(E*(vh + A[1]/2)))]
    C = [dt*z for z in Nl(back(E*uh + B[0]/2), back(E*vh + B[1]/2))]
    Dd = [dt*z for z in Nl(back(E2*uh + E*C[0]), back(E2*vh + E*C[1]))]
    return (back(E2*uh + (E2*A[0] + 2*E*(B[0] + C[0]) + Dd[0])/6), back(E2*vh + (E2*A[1] + 2*E*(B[1] + C[1]) + Dd[1])/6))
nu, T, dt = 0.1, 0.8, 1e-3; ks = -1/(2*nu); out = {}
psi0 = np.sin(X)*np.cos(Y) + 0.5*np.cos(2*X + Y)
chi = 0.6*np.sin(X)*np.sin(Y)                        # stream function of the swirl part
cases = {"curl_free": (dX(psi0), dY(psi0)), "with_swirl": (dX(psi0) - dY(chi), dY(psi0) + dX(chi))}
ts = np.arange(0, int(T/dt) + 1, 50)*dt; hist = {}
for name, (u, v) in cases.items():
    th0 = np.exp(ks*psi0); errs, vort_dir, vort_law = [], [], []
    for n in range(int(T/dt) + 1):
        if n % 50 == 0:
            th = heat(th0, nu, n*dt); ul, vl = dX(np.log(th))/ks, dY(np.log(th))/ks
            errs.append(float(np.sqrt(((u - ul)**2 + (v - vl)**2).mean())))
            vort_dir.append(float(np.sqrt((curl(u, v)**2).mean()))); vort_law.append(float(np.abs(curl(ul, vl)).max()))
        if n < int(T/dt): u, v = step(u, v, nu, dt)
    hist[name] = dict(err=errs, vort_direct=vort_dir, vort_law_max=vort_law)
    out[f"{name}_rms_err_end"] = errs[-1]; out[f"{name}_vorticity_direct_end"] = vort_dir[-1]
    out[f"{name}_vorticity_law_max"] = max(vort_law)
    if name == "with_swirl": np.savez(os.path.join(D, "ch2d_swirl.npz"), w=curl(u, v), ul=ul, vl=vl, u=u, v=v)
# c. imaginary dial: complex theta with zeros
th = np.sin(X - 2.0) + 1j*np.sin(Y - 1.0) + 0.3*np.sin(X + Y)
ph = np.angle(th)
def circulation(cx, cy, r=0.35, M=4000):
    t = np.linspace(0, 2*np.pi, M, endpoint=False); px, py = cx + r*np.cos(t), cy + r*np.sin(t)
    z = np.sin(px - 2.0) + 1j*np.sin(py - 1.0) + 0.3*np.sin(px + py)
    return float(np.sum(np.angle(np.roll(z, -1)/z)))
# find zeros on a fine grid by phase winding of cells
zeros = []
xf = np.linspace(0, L, 400, endpoint=False); XF, YF = np.meshgrid(xf, xf, indexing="ij")
zf = np.sin(XF - 2.0) + 1j*np.sin(YF - 1.0) + 0.3*np.sin(XF + YF)
w = (np.angle(np.roll(zf, -1, 0)/zf) + np.angle(np.roll(np.roll(zf, -1, 0), -1, 1)/np.roll(zf, -1, 0))
     + np.angle(np.roll(zf, -1, 1)/np.roll(np.roll(zf, -1, 0), -1, 1)) + np.angle(zf/np.roll(zf, -1, 1)))
for i, j in zip(*np.where(np.abs(w) > 1)): zeros.append((xf[i], xf[j], int(round(w[i, j]/(2*np.pi)))))
circ = [circulation(a, b)/(2*np.pi) for a, b, _ in zeros]
out["imag_dial_zeros"] = len(zeros); out["imag_dial_circulations_over_2pi"] = [round(c, 6) for c in circ]
# away from zeros the swirl of grad(arg theta) is zero: check on a loop that encloses no zero
out["imag_dial_loop_without_zero"] = circulation(np.pi + 0.7, 0.2, r=0.2)/(2*np.pi)
np.savez(os.path.join(D, "ch2d_imag.npz"), ph=ph, zeros=np.array(zeros))
# d. two lifts (Clebsch) carry a smooth vortex: alpha = g(r), beta = angle around the centre
r2 = (X - np.pi)**2 + (Y - np.pi)**2; g = 1 - np.exp(-r2/0.5)                # Lamb-Oseen-like
beta = np.arctan2(Y - np.pi, X - np.pi)
ua, va = -g*(Y - np.pi)/np.maximum(r2, 1e-12), g*(X - np.pi)/np.maximum(r2, 1e-12)   # alpha grad beta, analytic
wc = (2/0.5)*np.exp(-r2/0.5)                                                # omega = (1/r) d g / dr
out["clebsch_smooth_vortex_peak_vorticity"] = float(wc.max())
np.savez(os.path.join(D, "ch2d_clebsch.npz"), wc=wc, ua=ua, va=va)
json.dump(dict(out, ts=ts.tolist(), hist=hist), open(os.path.join(D, "colehopf_2d_results.json"), "w"), indent=1)
for k_, v_ in out.items(): print(f"{k_:40s} {v_}")
assert out["curl_free_rms_err_end"] < 1e-4 and out["curl_free_vorticity_law_max"] < 1e-8
assert out["with_swirl_rms_err_end"] > 0.05 and out["with_swirl_vorticity_law_max"] < 1e-8
assert all(abs(c - round(c)) < 1e-6 and round(c) != 0 for c in circ) and abs(out["imag_dial_loop_without_zero"]) < 1e-9
print("2D CHECKS PASS")
