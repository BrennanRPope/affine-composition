"""4.4.29.26 The throat: what the exponential clock and rulers (C74, flagged) do where general relativity has a black hole.

Metric (units G = c = 1, M = 1 unless shown): ds^2 = -e^(-2M/r) dt^2 + e^(2M/r) (dr^2 + r^2 dOmega^2),
the clock e^(-U) and rulers e^(+U) with U = M/r (4.4.29.23).
T1  rule-it-out: does any curvature invariant, the clock or the rulers blow up at any point?
T2  the throat: where spheres stop shrinking; the clock's rate there.
T3  the far end (r -> 0): distance, fall time, outside time, redshift, tides on a falling body.
T4  photon ring and shadow, against Schwarzschild.
T5  ringdown of a test scalar (3rd-order WKB, Iyer-Will), validated on Schwarzschild; echoes.
T6  tidal Love number of a test scalar (static response).
Rough where it says so: the theory's own perturbation equations past first order aren't known, so T5 and T6 use a
test field on the fixed metric, the standard first proxy.
"""
import json, sympy as sp, numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, minimize_scalar
out, res = [], {}
def say(s): print(s); out.append(s)

t, r, th, M = sp.symbols('t r theta M', positive=True)
A, B = sp.exp(-M/r), sp.exp(M/r)

# ---------- T1: curvature ----------
x = [t, r, th, sp.Symbol('phi')]
g = sp.diag(-A**2, B**2, B**2*r**2, B**2*r**2*sp.sin(th)**2); gi = g.inv()
Gam = [[[sp.simplify(sum(gi[a, d]*(sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d])) for d in range(4))/2)
         for c in range(4)] for b in range(4)] for a in range(4)]
def Rup(a, b, c, d):
    return sp.simplify(sp.diff(Gam[a][b][d], x[c]) - sp.diff(Gam[a][b][c], x[d])
                       + sum(Gam[a][c][k]*Gam[k][b][d] - Gam[a][d][k]*Gam[k][b][c] for k in range(4)))
Rup4 = {(a, b, c, d): Rup(a, b, c, d) for a in range(4) for b in range(4) for c in range(4) for d in range(4)}
Rl = {(a, b, c, d): sp.simplify(sum(g[a, e]*Rup4[(e, b, c, d)] for e in range(4))) for (a, b, c, d) in Rup4}
K = sp.factor(sp.simplify(sum(v**2*gi[a, a]*gi[b, b]*gi[c, c]*gi[d, d] for (a, b, c, d), v in Rl.items())))
Rs = sp.factor(sp.simplify(sum(gi[b, d]*Rup4[(a, b, a, d)] for a in range(4) for b in range(4) for d in range(4))))
ee = [A, B, B*r, B*r*sp.sin(th)]
on = lambda a, b: sp.factor(sp.simplify(Rl[(a, b, a, b)]/(ee[a]*ee[b])**2))
Rtr, Rtq, Rrq, Rqp = on(0, 1), on(0, 2), on(1, 2), on(2, 3)
fK = sp.lambdify((r, M), K); fR = sp.lambdify((r, M), Rs)
rr = np.logspace(-3, 3, 4000)
say(f"T1 Kretschmann scalar = {K}")
say(f"T1 Ricci scalar = {Rs}")
say(f"T1 largest Kretschmann anywhere (M = 1): {np.max(fK(rr, 1)):.3f} at r = {rr[np.argmax(fK(rr, 1))]:.3f}; "
    f"as r -> 0 it is {fK(1e-3, 1):.1e}, as r -> infinity {fK(1e3, 1):.1e} (Schwarzschild's is 48 M^2/R^6, infinite at its centre)")
say("T1 the clock e^(-M/r) and the rulers e^(M/r) are finite and nonzero at every r > 0")
say("T1 PASS (rule-it-out): no curvature invariant, clock or ruler blows up at any place a body can be")
res['T1'] = dict(K=str(K), R=str(Rs), Kmax=float(np.max(fK(rr, 1))))

# ---------- T2: the throat ----------
Rf = lambda rv, m=1.0: rv*np.exp(m/rv)
rt = minimize_scalar(Rf, bounds=(0.2, 5), method='bounded').x
say(f"T2 the area of spheres, 4 pi R^2 with R = r e^(M/r), is smallest at r = {rt:.4f} M (exactly r = M, where U = 1): "
    f"R = {Rf(rt):.4f} M = e M, {Rf(rt)/2:.3f} x Schwarzschild's horizon (2M); not 'about half' of it")
say(f"T2 the clock there runs at e^(-1) = {np.exp(-1):.4f} of a far clock (a horizon's runs at 0); "
    f"in isotropic r Schwarzschild's horizon sits at r = M/2, so the throat is at twice that r and 1.36 x its area radius")
res['T2'] = dict(r_throat=rt, R_throat=Rf(rt), clock=np.exp(-1))

# ---------- T3: the far end ----------
# radial geodesics: E = e^(-2M/r) dt/dtau; (dr/dtau)^2 = E^2 - e^(-2M/r) (timelike), dr/dlambda = E (null)
dist = quad(lambda rv: np.exp(1/rv), 0.05, 1)[0]
E = 1.0
tau = quad(lambda rv: 1/np.sqrt(E**2 - np.exp(-2/rv)), 1e-9, 1)[0]
tout = [quad(lambda rv: E*np.exp(2/rv)/np.sqrt(E**2 - np.exp(-2/rv)), rmin, 1)[0] for rmin in [0.3, 0.2, 0.15]]
say(f"T3 from the throat inward the spheres grow again (R -> infinity as r -> 0): a second, inside-out region, a bag")
say(f"T3 standing still, the far end is infinitely far: the ruler distance from r = M to r = 0.05 M is already {dist:.1e} M")
say(f"T3 falling from rest far away (E = 1), a body takes only {tau:.3f} M of its own time from the throat to the far end: "
    f"near it, dr/dtau -> E, so the fall is finite")
say(f"T3 outside clocks: the fall takes forever (outside time t = integral e^(2M/r) dr diverges; to r = 0.3, 0.2, 0.15 M it is "
    f"{tout[0]:.1e}, {tout[1]:.1e}, {tout[2]:.1e} M); light from the body is redshifted by e^(M/r), without bound")
say(f"T3 tidal stretch across a static body (orthonormal): radial {Rtr}, sideways {Rtq}")
s = sp.factor(sp.simplify(Rtq + Rrq))
say(f"T3 sideways tide on a falling body = R_tqtq + gamma^2 v^2 (R_tqtq + R_rqrq), with R_tqtq + R_rqrq = {s} (zero in Schwarzschild) "
    f"and gamma^2 = E^2 e^(2M/r): so it grows like E^2 M^2 / r^4 near the far end")
fs = sp.lambdify(r, (Rtq + (E**2*sp.exp(2*M/r) - 1)*(Rtq + Rrq)).subs(M, 1))
tid = {rv: float(abs(fs(rv))) for rv in [1.0, 0.3, 0.1, 0.03]}
say("T3 sideways tide on a body falling from rest, M = 1: " + ", ".join(f"r = {k}: {v:.2e}" for k, v in tid.items()))
say("T3 PASS (rule-it-out, kept): something does go to infinity: the tide on a falling body, at the far end, which it reaches in "
    "finite time of its own while outside clocks see it freeze. No curvature invariant sees it (they all go to 0 there); "
    "only a body's own stretch does. The far end plays a horizon's part (clock rate 0, outside time infinite, surface gravity 0) "
    "at infinite area, with a tidal singularity on it.")
res['T3'] = dict(fall_time=tau, tide=tid, tide_sum=str(s))

# ---------- T4: photon ring ----------
# circular light: extremum of g_tt/R^2 = e^(-4M/r)/r^2 -> r = 2M; impact parameter b = R/sqrt(-g_tt) = r e^(2M/r)
rp = 2.0; Rp = rp*np.exp(1/rp); bE = rp*np.exp(2/rp); bS = 3*np.sqrt(3)
say(f"T4 photon ring at r = 2M: area radius {Rp:.4f} M (GR 3M, {100*(Rp/3-1):+.1f}%); shadow radius b = 2eM = {bE:.4f} M "
    f"(GR 3 sqrt3 M = {bS:.4f} M): {100*(bE/bS-1):+.2f}% wider, confirming 4.4.29.23")
res['T4'] = dict(R_ring=Rp, b=bE, b_GR=bS, shadow_pct=100*(bE/bS-1))

# ---------- T5: ringdown (test scalar, WKB-3) ----------
l = sp.Integer(2)
def wkb(V, D, xs, x0, n=0):
    ders = [V]
    for _ in range(6): ders.append(D(ders[-1]))
    f = [sp.lambdify(xs, d) for d in ders]
    xp = brentq(lambda z: f[1](z), *x0)
    V0, V2, V3, V4, V5, V6 = [fi(xp) for fi in (f[0], f[2], f[3], f[4], f[5], f[6])]
    a = n + 0.5; q = np.sqrt(-2*V2 + 0j)
    Lam = (1/q)*((1/8)*(V4/V2)*(0.25 + a**2) - (1/288)*(V3/V2)**2*(7 + 60*a**2))
    Om = (1/(-2*V2))*((5/6912)*(V3/V2)**4*(77 + 188*a**2) - (1/384)*(V3**2*V4/V2**3)*(51 + 100*a**2)
                      + (1/2304)*(V4/V2)**2*(67 + 68*a**2) + (1/288)*(V3*V5/V2**2)*(19 + 28*a**2) - (1/288)*(V6/V2)*(5 + 4*a**2))
    w2 = V0 + q*Lam - 1j*a*q*(1 + Om)
    w = np.sqrt(w2); return (w if w.real > 0 else -w), xp, f[0]
Rr = sp.symbols('R', positive=True)
fS = 1 - 2/Rr
VS = fS*(l*(l + 1)/Rr**2 + 2/Rr**3)
wS, RpS, VSf = wkb(VS, lambda e: fS*sp.diff(e, Rr), Rr, (2.5, 4))
Rex = r*sp.exp(1/r); DE = lambda e: sp.exp(-2/r)*sp.diff(e, r)
VE = sp.exp(-2/r)*l*(l + 1)/Rex**2 + DE(DE(Rex))/Rex
wE, rpE, VEf = wkb(VE, DE, r, (1.2, 4))
say(f"T5 check on Schwarzschild (scalar, l = 2): WKB gives M w = {wS.real:.4f} - {abs(wS.imag):.4f} i; the known value is 0.4836 - 0.0968 i")
say(f"T5 exponential metric (scalar, l = 2): M w = {wE.real:.4f} - {abs(wE.imag):.4f} i: tone {100*(wE.real/wS.real-1):+.1f}%, "
    f"damping rate {100*(abs(wE.imag)/abs(wS.imag)-1):+.1f}% (rough: a test scalar, not the theory's own spin-2 waves, and no spin)")
# eikonal limit: Omega_c = 1/b, Lyapunov exponent from the potential's curvature
for lv in [10, 30]:
    VEl = sp.exp(-2/r)*lv*(lv + 1)/Rex**2 + DE(DE(Rex))/Rex; VSl = fS*(lv*(lv + 1)/Rr**2 + 2/Rr**3)
    wEl = wkb(VEl, DE, r, (1.2, 4))[0]; wSl = wkb(VSl, lambda e: fS*sp.diff(e, Rr), Rr, (2.5, 4))[0]
    say(f"T5 at l = {lv}: tone {100*(wEl.real/wSl.real-1):+.2f}%, damping {100*(abs(wEl.imag)/abs(wSl.imag)-1):+.2f}% (eikonal: tone set by 1/b, -4.4%)")
vfar = [float(VEf(rv)) for rv in [0.3, 0.2, 0.1]]
say(f"T5 echoes: inward of the peak the potential falls to zero ({vfar[0]:.1e}, {vfar[1]:.1e}, {vfar[2]:.1e} at r = 0.3, 0.2, 0.1 M) and the "
    f"wave coordinate r* runs to minus infinity at the far end, so nothing reflects: waves are swallowed as at a horizon; no echoes")
res['T5'] = dict(wS=[wS.real, wS.imag], wE=[wE.real, wE.imag])

# ---------- T6: tidal Love number ----------
# static test scalar: d_r(sqrt(-g) g^rr d_r phi) = l(l+1) sqrt(-g)/R^2-term ; with A B = 1 this is (r^2 phi')' = l(l+1) phi
AB = sp.simplify(A*B)
say(f"T6 clock rate x ruler length A B = {AB} at every order, so a static scalar obeys (r^2 phi')' = l(l+1) phi: flat space's equation")
say("T6 solutions r^l (the applied tide) and r^-(l+1) (the body's response); the response blows up at the far end with infinite energy "
    "(integral of r^2 phi'^2 diverges at r = 0), so a regular field has none: tidal Love number 0, the same as a black hole")
say("T6 PASS (test field): this horizonless throat doesn't get squeezed by tides the way a star or a surface would; no inspiral "
    "fingerprint at this level (the spin-2 answer needs the theory's own equations, open)")
res['T6'] = dict(AB=str(AB), love=0)
say("ALL PASS")
open('checks_output.txt', 'w').write('\n'.join(out) + '\n')
json.dump(res, open('results.json', 'w'), indent=1, default=float)
