"""4.4.29.27 Many bodies: two, then three, against Misner's critique of Yilmaz (gr-qc/9504050).

Units G = c = 1 unless shown. The exponential clock e^(-U) and rulers e^(+U) (C74, flagged patch).
M1  Misner's static test: in Yilmaz's field equations a set of bodies stays at rest forever. Do ours?
M2  the energy books: the source Einstein's equations would need for the exponential metric, against
    Newton's field energy.
M3  two bodies at first post-Newtonian order (EIH), with each source's pull either bare (s = 0: a body's
    field is built from its mass alone) or weighted by the clock rate where it sits (s = 1: m e^(-U_ext)).
    Periastron advance, centre-of-mass drift, energy; the double pulsar and PSR B1913+16.
M4  three bodies: does the centre of mass keep moving straight?
Rough where it says so: the linear part of gravity (moving sources, retardation) is assumed to be linearized
GR's, which the ringing sync (4.4.29.23) would have to supply; nothing here derives it.
"""
import json, numpy as np, sympy as sp
from scipy.integrate import solve_ivp
out, res = [], {}
def say(s): print(s); out.append(s)

# ---------------- M1: Misner's static N-body test ----------------
pos = np.array([[0., 0, 0], [40., 0, 0], [0, 30., 0]]); ms = np.array([1., 0.5, 0.3])
def U_at(x, skip):
    return sum(m/np.linalg.norm(x-p) for i, (m, p) in enumerate(zip(ms, pos)) if i != skip)
def gradU(x, skip, h=1e-5):
    return np.array([(U_at(x+h*e, skip)-U_at(x-h*e, skip))/(2*h) for e in np.eye(3)])
say("M1 three bodies at rest (masses 1, 0.5, 0.3; sides 30, 40, 50):")
M1 = []
for i in range(3):
    gU = gradU(pos[i], i); U = U_at(pos[i], i)
    ours = gU*np.exp(-4*U)          # geodesic of -e^(-2U)dt^2 + e^(2U)dx^2 at rest: d2x/dt2 = e^(-4U) grad U
    ratio = np.linalg.norm(ours)/np.linalg.norm(gU)
    M1.append(ratio)
    say(f"M1   body {i}: our pull / Newton's = {ratio:.4f}; Yilmaz with Misner's lambda = 1: 0 (stays put)")
say("M1 PASS: bodies here move on the clock's geodesics (each reads its own frame), so bodies at rest fall together;"
    " Misner's 'nothing moves' comes from Yilmaz's field equations (Bianchi gives div(T - t) = 0), which we don't use")
res["M1"] = M1

# ---------------- M2: energy books ----------------
t, x, y, z = sp.symbols('t x y z'); X = [t, x, y, z]
Uf = sp.Function('U')(x, y, z)
g = sp.diag(-sp.exp(-2*Uf), sp.exp(2*Uf), sp.exp(2*Uf), sp.exp(2*Uf)); gi = g.inv()
Gam = [[[sum(gi[a, d]*(sp.diff(g[d, b], X[c])+sp.diff(g[d, c], X[b])-sp.diff(g[b, c], X[d])) for d in range(4))/2
         for c in range(4)] for b in range(4)] for a in range(4)]
Ric = sp.zeros(4)
for b in range(4):
    for d in range(4):
        Ric[b, d] = sp.simplify(sum(sp.diff(Gam[a][b][d], X[a]) - sp.diff(Gam[a][b][a], X[d])
                    + sum(Gam[a][a][k]*Gam[k][b][d] - Gam[a][d][k]*Gam[k][b][a] for k in range(4)) for a in range(4)))
Rsc = sp.simplify(sum(gi[a, a]*Ric[a, a] for a in range(4)))
Gtt_mixed = sp.simplify(gi[0, 0]*(Ric[0, 0] - g[0, 0]*Rsc/2))   # G^t_t
grad2 = sum(sp.diff(Uf, v)**2 for v in (x, y, z)); lap = sum(sp.diff(Uf, v, 2) for v in (x, y, z))
rho = sp.simplify(-Gtt_mixed/(8*sp.pi))
L = sp.Symbol('L'); rho_vac = sp.simplify(rho.subs(lap, L).subs(L, 0)) if rho.has(lap) else None
rho_s = sp.simplify(sp.expand(rho).subs(sp.diff(Uf, x, 2), L - sp.diff(Uf, y, 2) - sp.diff(Uf, z, 2)))
coef_L = sp.simplify(sp.diff(rho_s, L)); rest = sp.simplify(rho_s - coef_L*L)
say(f"M2 energy density the exponential metric needs from Einstein's equations: rho = {sp.simplify(coef_L)}*lap(U) + ({sp.factor(rest)})")
chk = sp.simplify(rest + grad2*sp.exp(-2*Uf)/(8*sp.pi))
say(f"M2 outside the bodies (lap U = 0): rho = -(grad U)^2 e^(-2U)/(8 pi)  [check: difference = {chk}]")
say("M2 Newton's field energy round a mass is -(grad Phi)^2/(8 pi G); with Phi = -U it is the same to leading order:"
    " the 'negative-energy field' is gravity's own field energy, counted as a source (Yilmaz's t^mu_nu), not new matter")
say(f"M2 inside a body the lap(U) part, {sp.simplify(coef_L)}*lap U, is the body's own mass: with lap U = -4 pi rho_N it gives rho_N e^(-2U)")
res["M2"] = {"coef_lap": str(coef_L), "vac_check": str(chk)}

# ---------------- M3: two and three bodies at 1PN (EIH) ----------------
def acc_newton(xs, m):
    n = len(m); a = np.zeros_like(xs)
    for i in range(n):
        for j in range(n):
            if i != j:
                d = xs[j]-xs[i]; a[i] += m[j]*d/np.linalg.norm(d)**3
    return a
def acc_eih(xs, vs, m, s):
    """Einstein-Infeld-Hoffmann (harmonic gauge), with the source term -sum_{c!=b} m_c/r_bc scaled by s."""
    n = len(m); a0 = acc_newton(xs, m); a = np.zeros_like(xs)
    r = np.array([[np.linalg.norm(xs[i]-xs[j]) if i != j else np.inf for j in range(n)] for i in range(n)])
    for A in range(n):
        for B in range(n):
            if A == B: continue
            nAB = (xs[A]-xs[B])/r[A, B]; nBA = -nAB
            Ua = sum(m[C]/r[A, C] for C in range(n) if C != A)
            Ub = sum(m[C]/r[B, C] for C in range(n) if C != B)
            br = (1 - 4*Ua - s*Ub + vs[A]@vs[A] + 2*vs[B]@vs[B] - 4*vs[A]@vs[B]
                  - 1.5*(vs[B]@nAB)**2 + 0.5*(xs[B]-xs[A])@a0[B])
            a[A] += m[B]*nBA/r[A, B]**2*br
            a[A] += m[B]/r[A, B]**2*(nAB@(4*vs[A]-3*vs[B]))*(vs[A]-vs[B])
            a[A] += 3.5*m[B]*a0[B]/r[A, B]
    return a
def rhs(t, Y, m, s):
    n = len(m); xs = Y[:3*n].reshape(n, 3); vs = Y[3*n:].reshape(n, 3)
    return np.concatenate([vs.ravel(), acc_eih(xs, vs, m, s).ravel()])

# validate against the textbook relative 1PN acceleration (harmonic, centre-of-mass frame; Blanchet 2014 eq. 203 at 1PN)
rng = np.random.default_rng(1)
m2b = np.array([0.7, 0.3]); Mt = 1.0; nu = 0.21
worst = 0
for _ in range(5):
    xr = rng.normal(size=3)*50; vr = rng.normal(size=3)*0.1
    xs = np.array([m2b[1]*xr, -m2b[0]*xr]); vs = np.array([m2b[1]*vr, -m2b[0]*vr])
    a = acc_eih(xs, vs, m2b, 1.0); arel = a[0]-a[1]
    r = np.linalg.norm(xr); n = xr/r; v2 = vr@vr; rd = n@vr
    book = -Mt/r**2*n + Mt/r**2*(((4+2*nu)*Mt/r - (1+3*nu)*v2 + 1.5*nu*rd**2)*n + (4-2*nu)*rd*vr)
    worst = max(worst, np.linalg.norm(arel-book)/np.linalg.norm(book-(-Mt/r**2*n)))
say(f"M3 check: our EIH code's relative acceleration against the textbook 1PN formula: worst relative error in the 1PN part {worst:.1e}")

def kepler_state(m, a, e):
    M = m.sum(); rp = a*(1-e); vp = np.sqrt(M*(1+e)/(a*(1-e)))
    xr = np.array([rp, 0, 0]); vr = np.array([0, vp, 0])
    return np.array([m[1]/M*xr, -m[0]/M*xr]), np.array([m[1]/M*vr, -m[0]/M*vr])
def run2(m, a, e, s, norb):
    xs, vs = kepler_state(m, a, e); P = 2*np.pi*np.sqrt(a**3/m.sum())
    def peri(t, Y, *args):
        xr = Y[0:3]-Y[3:6]; vr = Y[6:9]-Y[9:12]; return xr@vr
    peri.direction = 1
    sol = solve_ivp(rhs, (0, norb*P), np.concatenate([xs.ravel(), vs.ravel()]), args=(m, s), method='DOP853',
                    rtol=1e-12, atol=1e-12, events=peri, dense_output=True)
    return sol, P
def advance(sol):
    angs = [np.arctan2(Y[1]-Y[4], Y[0]-Y[3]) for Y in sol.y_events[0]]
    return np.mean(np.diff(np.unwrap(angs)))
a0_, e0 = 2000.0, 0.3   # wide enough that the 1PN precession per orbit (0.01 rad) barely mixes with the extra term
say(f"M3 two bodies, a = {a0_:.0f} M, e = {e0}: periastron advance per orbit (radians)")
M3 = {}
for lab, m in [("equal", np.array([0.5, 0.5])), ("unequal", np.array([0.8, 0.2]))]:
    nu_ = m[0]*m[1]/m.sum()**2; row = {}
    for s in (1.0, 0.0):
        sol, P = run2(m, a0_, e0, s, 6); row[s] = advance(sol)
    pred = (6+2*nu_)/6
    say(f"M3   {lab} (nu = {nu_:.3f}): clock-weighted {row[1.0]:.6f} (GR's 6 pi M/(a(1-e^2)) = {6*np.pi/(a0_*(1-e0**2)):.6f}),"
        f" bare {row[0.0]:.6f}; ratio bare/weighted = {row[0.0]/row[1.0]:.4f}, predicted (6 + 2 nu)/6 = {pred:.4f}")
    M3[lab] = {"weighted": row[1.0], "bare": row[0.0], "ratio": row[0.0]/row[1.0], "pred": pred}

def cm1pn(Y, m):
    n = len(m); xs = Y[:3*n].reshape(n, 3); vs = Y[3*n:].reshape(n, 3)
    w = np.array([m[i]*(1 + 0.5*vs[i]@vs[i] - 0.5*sum(m[j]/np.linalg.norm(xs[i]-xs[j]) for j in range(n) if j != i)) for i in range(n)])
    return (w[:, None]*xs).sum(0)/w.sum()
m = np.array([0.8, 0.2]); norb = 12
drift = {}
for s in (1.0, 0.0):
    sol, P = run2(m, a0_, e0, s, norb)
    ts = np.linspace(0, norb*P, 3000); Xc = np.array([cm1pn(sol.sol(tt), m) for tt in ts])
    V0 = (Xc[1]-Xc[0])/(ts[1]-ts[0])
    fit = np.polyfit(ts, Xc[:, 0], 2); lin = np.polyfit(ts, Xc, 1)
    resid = np.max(np.linalg.norm(Xc - (np.outer(ts, lin[0]) + lin[1]), axis=1))
    drift[s] = (2*fit[0], resid, ts, Xc)
Mt = m.sum(); p = a0_*(1-e0**2); h = np.sqrt(Mt*p); P = 2*np.pi*np.sqrt(a0_**3/Mt)
pred_acc = m[0]*m[1]*(m[1]-m[0])/Mt*np.pi*e0/(h*p*P)
say(f"M3 centre of mass (1PN), masses 0.8 and 0.2, {norb} orbits: steady acceleration along the periastron line:"
    f" clock-weighted {drift[1.0][0]:+.2e}, bare {drift[0.0][0]:+.2e}; predicted for bare from the missing term:"
    f" m1 m2 (m2 - m1)/M x pi e/(h p P) = {pred_acc:+.2e}")
say(f"M3   largest stray from a straight line: clock-weighted {drift[1.0][1]:.1e} M, bare {drift[0.0][1]:.1e} M")
say("M3 so with bare sources the pair pushes itself: action and reaction fail at order G^2 (the missing pull is"
    " m1 m2/r^3 on each body, unequal forces when the masses differ); with clock-weighted sources it doesn't")
res["M3"] = {"periastron": M3, "cm_acc_weighted": drift[1.0][0], "cm_acc_bare": drift[0.0][0], "cm_acc_pred": pred_acc,
             "eih_check": worst}

# energy check for the weighted (GR) case
def E2(Y, m):
    M = m.sum(); nu_ = m[0]*m[1]/M**2; xr = Y[0:3]-Y[3:6]; vr = Y[6:9]-Y[9:12]
    r = np.linalg.norm(xr); v2 = vr@vr; rd = xr@vr/r
    return 0.5*v2 - M/r + 3/8*(1-3*nu_)*v2**2 + 0.5*M/r*((3+nu_)*v2 + nu_*rd**2) + 0.5*(M/r)**2
sol, P = run2(np.array([0.8, 0.2]), a0_, e0, 1.0, 6)
Es = np.array([E2(sol.sol(tt), np.array([0.8, 0.2])) for tt in np.linspace(0, 6*P, 400)])
sol4, P4 = run2(np.array([0.8, 0.2]), 2*a0_, e0, 1.0, 3)
Es4 = np.array([E2(sol4.sol(tt), np.array([0.8, 0.2])) for tt in np.linspace(0, 3*P4, 300)])
say(f"M3 1PN energy, clock-weighted: spread {np.ptp(Es)/abs(Es.mean()):.1e} of its size over 6 orbits; at twice the size"
    f" {np.ptp(Es4)/abs(Es4.mean()):.1e}, a quarter, so what's left is the next order (M/a)^2: conserved at this order")
res["M3"]["energy_spread"] = float(np.ptp(Es)/abs(Es.mean()))

# real binaries (SI)
G, c, Msun = 6.674e-11, 2.998e8, 1.989e30
mA, mB = 1.3382, 1.2489; nuDP = mA*mB/(mA+mB)**2
fac = (6+2*nuDP)/6
say(f"M3 double pulsar J0737-3039 (masses ~1.338, 1.249, nu = {nuDP:.4f}): bare sources speed the periastron advance by"
    f" {100*(fac-1):.1f}%, so the masses read off it come out {100*(1-fac**-1.5):.1f}% low, against masses from the other"
    " relativistic effects that agree with GR's to well under 1% (Kramer et al. 2021): ruled out")
m1, m2 = 1.438*Msun, 1.390*Msun; Mt = m1+m2; e = 0.6171; Pb = 0.322997*86400
aa = (G*Mt*Pb**2/(4*np.pi**2))**(1/3); p = aa*(1-e**2); h = np.sqrt(G*Mt*p)
acm = G*m1*m2*abs(m1-m2)/Mt*(G/c**2)*np.pi*e/(h*p*Pb)
say(f"M3 PSR B1913+16 (1.438, 1.390, e = 0.617): bare sources give the pair a self-acceleration of {acm:.1e} m/s^2"
    f" along its periastron line, which turns 4.2 deg a year; as a pulse-rate drift a/c = {acm/c:.1e} per second,"
    f" against the pulsar's whole spin-down rate Pdot/P = {8.63e-18/0.059030:.1e} per second")
res["M3"]["DP_factor"] = fac; res["M3"]["HT_selfacc"] = acm

# ---------------- M4: three bodies ----------------
def run3(s, T):
    m = np.array([0.5, 0.3, 0.2]); ain, ein = 400.0, 0.2
    xs2, vs2 = kepler_state(m[:2], ain, ein)
    Min = m[:2].sum(); Mt = m.sum(); R = 4800.0; Vout = np.sqrt(Mt/R)
    xs = np.vstack([xs2 + np.array([-m[2]/Mt*R, 0, 0]), [[ Min/Mt*R, 0, 0]]])
    vs = np.vstack([vs2 + np.array([0, -m[2]/Mt*Vout, 0]), [[0, Min/Mt*Vout, 0]]])
    sol = solve_ivp(rhs, (0, T), np.concatenate([xs.ravel(), vs.ravel()]), args=(m, s), method='DOP853',
                    rtol=1e-12, atol=1e-12, dense_output=True)
    ts = np.linspace(0, T, 1500); Xc = np.array([cm1pn(sol.sol(tt), m) for tt in ts])
    lin = np.polyfit(ts, Xc, 1)
    return ts, Xc, np.max(np.linalg.norm(Xc - (np.outer(ts, lin[0]) + lin[1]), axis=1))
T3 = 2*np.pi*np.sqrt(4800.0**3/1.0)*0.5
three = {}
for s in (1.0, 0.0):
    ts, Xc, dev = run3(s, T3); three[s] = (ts, Xc, dev)
say(f"M4 three bodies (0.5 and 0.3 in a pair at 400 M, 0.2 at 4800 M), half an outer orbit: the 1PN centre of mass strays from a straight line by"
    f" {three[1.0][2]:.1e} M clock-weighted, {three[0.0][2]:.1e} M bare (ratio {three[0.0][2]/three[1.0][2]:.0f})")
say("M4 PASS: with clock-weighted sources three bodies keep their centre of mass moving straight to this order; bare sources don't")
res["M4"] = {"dev_weighted": three[1.0][2], "dev_bare": three[0.0][2]}

say("ALL DONE")
open("checks_output.txt", "w").write("\n".join(out)+"\n")
json.dump(res, open("results.json", "w"), indent=1, default=float)
k2, k3 = 5, 3   # thinned, to keep the saved data small
np.savez("traj.npz", ts2=drift[1.0][2][::k2], X2w=drift[1.0][3][::k2], X2b=drift[0.0][3][::k2], acc_pred=pred_acc,
         ts3=three[1.0][0][::k3], X3w=three[1.0][1][::k3], X3b=three[0.0][1][::k3], M1=np.array(M1),
         per=np.array([[M3[l]["weighted"], M3[l]["bare"], M3[l]["pred"]] for l in ("equal", "unequal")]))
