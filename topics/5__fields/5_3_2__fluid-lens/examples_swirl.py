"""Worked example 2: swirl as a crowd of 2pi vortices. Light: well under a minute."""
import numpy as np, json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fluid_lens as fl
D = os.path.dirname(os.path.abspath(__file__)); out = {}; t0 = time.time()

def rel(a, b): return float(np.sqrt(np.mean(np.abs(a - b)**2)/np.mean(np.abs(b)**2)))
x = y = np.linspace(-4, 4, 401); X, Y = np.meshgrid(x, y); R2 = X**2 + Y**2
rc, Gam = 1.0, 2*np.pi                                   # target: total circulation Gam; N vortices of Gam/N each
def lamb_oseen(z, core):                                  # u + i v
    r2 = np.abs(z)**2 + 1e-300; return Gam/(2*np.pi)*(1 - np.exp(-r2/core**2))/r2*(1j*z)
omega_lo = Gam/(np.pi*rc**2)*np.exp(-R2/rc**2)
rng = np.random.default_rng(1); ev = (rng.random(3000)*2 - 1)*3 + 1j*(rng.random(3000)*2 - 1)*3
ev = ev[np.abs(ev) < 3*rc]                                # evaluation points inside 3 core radii
def blur_for(N, c): return c*rc*np.sqrt(np.pi/N)          # c x (vortex spacing in the core)

# ---- blur choice: small sweep at N = 400 (reported) ----
sweep = {}
for c in (0.5, 1.0, 1.5, 2.0, 3.0):
    z, s = fl.into_vortices(omega_lo, x, y, scale=1/400); d = blur_for(400, c)
    sweep[c] = dict(vs_blurred=rel(fl.crowd_velocity(z, s, ev, d, 1/400), lamb_oseen(ev, np.hypot(rc, d))),
                    vs_raw=rel(fl.crowd_velocity(z, s, ev, d, 1/400), lamb_oseen(ev, rc)))
cb = 1.5; out["blur_sweep_N400"] = sweep; out["blur_ratio_used"] = cb

# ---- Lamb-Oseen: error vs vortex count, even vs random placement ----
Ns = [25, 50, 100, 200, 400, 800, 1600]; LO = {"even_vs_blurred": [], "even_vs_raw": [], "random_vs_blurred": [], "random_vs_raw": []}
for N in Ns:
    d = blur_for(N, cb)
    for pl in ("even", "random"):
        errs_b, errs_r = [], []
        for rep in range(1 if pl == "even" else 5):
            z, s = fl.into_vortices(omega_lo, x, y, scale=1/N, placement=pl, rng=np.random.default_rng(10 + rep))
            w = fl.crowd_velocity(z, s, ev, d, 1/N)
            errs_b.append(rel(w, lamb_oseen(ev, np.hypot(rc, d)))); errs_r.append(rel(w, lamb_oseen(ev, rc)))
        LO[pl + "_vs_blurred"].append(float(np.mean(errs_b))); LO[pl + "_vs_raw"].append(float(np.mean(errs_r)))
out["lamb_oseen"] = dict(N=Ns, **LO)
slope = lambda e: float(np.polyfit(np.log(Ns), np.log(e), 1)[0])
out["lamb_oseen_slopes"] = {k: slope(v) for k, v in LO.items()}

# ---- the lift between vortices: circulation is exactly 2pi x count, density follows vorticity ----
N = 400; z, s = fl.into_vortices(omega_lo, x, y, scale=1/N)
circ = []
for r in (0.5, 1.0, 1.5, 2.5):
    inside = int(np.sum(np.abs(z) < r)); c = fl.circulation(z, s, 0, r, scale=1/N)
    circ.append(dict(r=r, crowd=c, two_pi_times_count=float(fl.QUANTUM*inside/N), lamb_oseen=float(Gam*(1 - np.exp(-r**2)))))
out["circulation_N400"] = circ
z16, s16 = fl.into_vortices(omega_lo, x, y, scale=1/1600)
edges = np.linspace(0, 3, 16); cnt, _ = np.histogram(np.abs(z16), edges); area = np.pi*np.diff(edges**2)
dens = cnt/area*fl.QUANTUM/1600; mid = (edges[1:] + edges[:-1])/2
out["density_vs_vorticity_N1600_maxrelerr_r<2"] = float(np.max(np.abs(dens - Gam/np.pi*np.exp(-mid**2))[mid < 2])/(Gam/np.pi))

# ---- Rankine (sharp edge) ----
Rr = 1.0; omega_rk = np.where(R2 < Rr**2, Gam/(np.pi*Rr**2), 0.0)
def rankine(z):
    r2 = np.abs(z)**2 + 1e-300; return Gam/(2*np.pi)*np.where(r2 < Rr**2, 1/Rr**2, 1/r2)*(1j*z)
RK = []
for N in Ns:
    z, s = fl.into_vortices(omega_rk, x, y, scale=1/N); RK.append(rel(fl.crowd_velocity(z, s, ev, blur_for(N, cb), 1/N), rankine(ev)))
out["rankine_even_vs_raw"] = RK; out["rankine_slope"] = slope(RK)

# ---- shear layer, periodic along x (all the swirl has one sign) ----
L, a, U = 2*np.pi, 0.5, 1.0; xs = np.linspace(0, L, 400, endpoint=False) + L/800; ys = np.linspace(-4*a, 4*a, 321)
XS, YS = np.meshgrid(xs, ys); omega_sh = -(U/a)/np.cosh(YS/a)**2
Gsh = 2*U*L                                                 # |circulation| per period
evs = rng.random(1500)*L + 1j*(rng.random(1500)*2 - 1)*3*a
SH = []
for N in Ns:
    z, s = fl.into_vortices(omega_sh, xs, ys, scale=Gsh/(2*np.pi)/N)
    w = fl.crowd_velocity(z, s, evs, cb*np.sqrt(L*2*a/N), Gsh/(2*np.pi)/N, period=L)
    SH.append(rel(w, U*np.tanh(evs.imag/a) + 0j))
out["shear_even_vs_raw"] = SH; out["shear_slope"] = slope(SH)

# ---- run: let a 400-vortex crowd move for one turn of the core; does it stay a Lamb-Oseen vortex? ----
N = 400; d = blur_for(N, cb); z0, s0 = fl.into_vortices(omega_lo, x, y, scale=1/N)
T_turn = 2*np.pi*rc/abs(lamb_oseen(np.array([rc + 0j]), rc)[0])
z1 = fl.run_vortices(z0, s0, T_turn, 150, d, 1/N)
out["run"] = dict(N=N, turn_time=float(T_turn), before=rel(fl.crowd_velocity(z0, s0, ev, d, 1/N), lamb_oseen(ev, np.hypot(rc, d))),
                  after=rel(fl.crowd_velocity(z1, s0, ev, d, 1/N), lamb_oseen(ev, np.hypot(rc, d))))
out["seconds"] = time.time() - t0
json.dump(out, open(os.path.join(D, "swirl_results.json"), "w"), indent=1)
np.savez(os.path.join(D, "swirl_pictures.npz"), z0=z0, z1=z1, ev=ev, rc=rc)
print(json.dumps(out, indent=1))
