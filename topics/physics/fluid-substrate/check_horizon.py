"""Test 2: the law on a flow reproduces a sonic horizon and its Hawking temperature.

Law: a o_k b = a + b + k*a*b, lift L_k(a) = 1 + k*a, L(a o b) = L(a) L(b).
Dial as a field: k(x) = -1/c_s(x) (inverse local sound speed, sign for the upstream wave).
Element: the flow speed v(x). Upstream sound moves in the lab at v - c_s = -c_s * L_k(v).
Claims checked:
  1. sonic horizon (acoustic g_tt = 0) is exactly where v hits the law's special point -1/k;
  2. along an upstream ray the wave's comoving frequency is a k=1 composition chain of
     per-step redshifts whose growth rate equals kappa = c_s |dL/dx| at the horizon
     (Unruh 1981; Visser 1998 give kappa = |d(v - c_s)/dx|);
  3. Hawking temperature T = kappa/(2 pi) (hbar = k_B = 1).
"""
import numpy as np, json

def cs(x):  return 1.0 - 0.10*np.tanh(x)          # sound speed varies: the dial is a real field
def v(x):   return 1.0 + 0.40*np.tanh(x/1.5) - 0.05 # flow speeds up through the throat
def k(x):   return -1.0/cs(x)
def L(x):   return 1.0 + k(x)*v(x)                    # the law's lift of the flow speed

x = np.linspace(-6, 6, 200001)
gtt = -(cs(x)**2 - v(x)**2)                           # acoustic metric g_tt (up to conformal factor)
xh_metric = x[np.argmin(np.abs(gtt))]
xh_law    = x[np.argmin(np.abs(L(x)))]
xh_minus  = x[np.argmin(np.abs(v(x) + 1.0/k(x)))]     # v = -1/k
# refine by bisection
def bis(f, a, b):
    for _ in range(200):
        m = 0.5*(a+b)
        if f(a)*f(m) <= 0: b = m
        else: a = m
    return 0.5*(a+b)
xh = bis(lambda s: v(s) - cs(s), -3, 3)
h = 1e-6
dL = (L(xh+h) - L(xh-h))/(2*h)
kappa_law = cs(xh)*abs(dL)
kappa_std = abs(((v(xh+h)-cs(xh+h)) - (v(xh-h)-cs(xh-h)))/(2*h))

# ray tracing: omega(x,K) = (v - c_s) K for the upstream branch (Hamilton's equations)
def rhs(s):
    X, K = s
    dvdx = (v(X+h)-v(X-h))/(2*h); dcdx = (cs(X+h)-cs(X-h))/(2*h)
    return np.array([v(X) - cs(X), -(dvdx - dcdx)*K])
dt, T = 1e-3, 12.0
s = np.array([xh - 1e-7, 1.0])     # start just inside, run backwards in time to see the pile-up
traj, zs = [s.copy()], []
for _ in range(int(T/dt)):
    k1 = rhs(s); k2 = rhs(s - 0.5*dt*k1); k3 = rhs(s - 0.5*dt*k2); k4 = rhs(s - dt*k3)
    new = s - dt*(k1 + 2*k2 + 2*k3 + k4)/6           # backward in time
    zs.append(new[1]/s[1] - 1.0)                      # per-step redshift z_i
    s = new; traj.append(s.copy())
traj = np.array(traj)
# compose the per-step redshifts with the law at k = 1
Z = 0.0
for z in zs: Z = Z + z + 1.0*Z*z
growth = np.log(1+Z)/T
t = np.arange(len(traj))*dt
fit = np.polyfit(t[len(t)//3:], np.log(traj[len(t)//3:,1]), 1)[0]

out = dict(horizon_from_metric=xh_metric, horizon_from_law=xh_law, horizon_v_equals_minus_1_over_k=xh_minus,
           horizon_bisection=xh, kappa_from_law=kappa_law, kappa_standard=kappa_std,
           growth_rate_from_k1_chain=growth, growth_rate_fit=fit,
           law_chain_matches_direct_ratio=abs((1+Z) - traj[-1,1]/traj[0,1])/(traj[-1,1]/traj[0,1]),
           hawking_T=kappa_law/(2*np.pi))
for kk, vv in out.items(): print(f"{kk:34s} {vv:.10g}")
assert abs(xh_metric - xh_law) < 1e-3 and abs(xh_law - xh_minus) < 1e-3
assert abs(kappa_law - kappa_std) < 1e-6
assert abs(growth - kappa_std)/kappa_std < 1e-3
assert out['law_chain_matches_direct_ratio'] < 1e-8
print("ALL CHECKS PASS")
json.dump({kk: float(vv) for kk, vv in out.items()}, open(__file__.replace('check_horizon.py','horizon_results.json'),'w'), indent=1)
np.savez(__file__.replace('check_horizon.py','horizon_ray.npz'), t=t, X=traj[:,0], K=traj[:,1])
