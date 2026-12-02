"""4.4.29.30 The ruler check: does whole-frame sync give the near-hole ruler stretch, with no new axiom?

4.4.29.29 (C79) found the flagged exponential frame fails GW250114's ringing, and that the miss is the rulers'
second-order term: rulers e^(2U - c U^2) need c >= 1/3; the exponential patch has c = 0. Here: the frame-sync axiom
(axioms 2 and 3, widened to frames) with its stated working assumption, the cheapest sync cost that charges nothing for
sliding points around (relabelling), as 4.4.29.21 used at lowest order. Taken at every order, what c does it give?
R1  for the family clock e^(-U), rulers e^(U - c U^2 / 2) (metric g_ij = e^(2U - cU^2)), U = M/r: the fair cost's field
    equation (Einstein's tensor; Lovelock 1971: the only fair, local, two-derivative cost in four dimensions) to second
    order in M. Empty space needs it to vanish: which c? What extra source does any other c need?
R2  the fair cost's exact empty-space solution in these coordinates: clock and rulers to all orders, the clock-ruler
    budget, and a horizon.
R3  the ringing with that frame: tone and cycles against what GW250114 saw, spinning included; and the truncated case.
R4  the fairness test on the exponential: its extra source is gravity's own energy counted a second time (cf. 4.4.29.27).
"""
import json, numpy as np, sympy as sp
out, res = [], {}
def say(s): print(s); out.append(s)

t, r, th, ph, M, c, eps = sp.symbols('t r theta phi M c epsilon', positive=True)
X = [t, r, th, ph]
def einstein(A, B):
    """mixed Einstein tensor G^mu_nu for ds^2 = -A dt^2 + B (dr^2 + r^2 dOmega^2)"""
    g = sp.diag(-A, B, B*r**2, B*r**2*sp.sin(th)**2); gi = g.inv()
    Gam = [[[sum(gi[a, d]*(sp.diff(g[d, b], X[cc]) + sp.diff(g[d, cc], X[b]) - sp.diff(g[b, cc], X[d])) for d in range(4))/2
             for cc in range(4)] for b in range(4)] for a in range(4)]
    Ric = sp.zeros(4)
    for b in range(4):
        for cc in range(4):
            Ric[b, cc] = sum(sp.diff(Gam[a][b][cc], X[a]) - sp.diff(Gam[a][b][a], X[cc])
                             + sum(Gam[a][a][d]*Gam[d][b][cc] - Gam[a][cc][d]*Gam[d][b][a] for d in range(4)) for a in range(4))
    R = sum(gi[a, b]*Ric[b, a] for a in range(4) for b in range(4))
    G = gi*Ric - sp.eye(4)*R/2
    return [sp.simplify(G[i, i]) for i in range(3)], g
U = M/r
# ---------- R1 ----------
Gf, _ = einstein(sp.exp(-2*U), sp.exp(2*U - c*U**2))
ser = [sp.simplify(sp.series(gg.subs(M, eps*M), eps, 0, 3).removeO().subs(eps, 1)) for gg in Gf]
say("R1 Einstein's tensor (G^t_t, G^r_r, G^th_th) for clock e^(-U), rulers squared e^(2U - cU^2), to second order in M:")
for lab, s_ in zip(("G^t_t", "G^r_r", "G^th_th"), ser): say(f"   {lab} = {sp.factor(s_)}")
sol = sp.solve([sp.expand(s_) for s_ in ser], c, dict=True)
say(f"R1 all three vanish (empty space) only for c = {sol}: Einstein's 1/2. First order is empty for every c (that is 4.4.29.21's result)")
rho = sp.simplify(-ser[0]/(8*sp.pi))                      # energy density = -T^t_t = -G^t_t/8pi
newton = sp.diff(U, r)**2/(8*sp.pi)                       # Newton's field energy density (grad U)^2 / 8 pi
say(f"R1 any other c needs a source of energy density {sp.factor(rho)} = {sp.factor(sp.simplify(rho/newton))} x Newton's field energy (grad U)^2/8pi:"
    " negative for c below 1/2, and for c = 0 (the exponential patch) exactly minus Newton's field energy")
res["R1"] = {"series": [str(sp.factor(s_)) for s_ in ser], "c": str(sol), "rho_over_newton": str(sp.factor(sp.simplify(rho/newton)))}

# ---------- R2 ----------
x = M/(2*r)
A_s, B_s = ((1 - x)/(1 + x))**2, (1 + x)**4
Gs, _ = einstein(A_s, B_s)
say(f"R2 Schwarzschild in these coordinates (isotropic): Einstein's tensor = {[sp.simplify(gg) for gg in Gs]}: the fair cost's empty-space solution"
    " (Birkhoff: the only round one)")
lc = sp.series(sp.log(A_s)/2, M, 0, 4).removeO(); lr = sp.series(sp.log(B_s)/2, M, 0, 4).removeO()
say(f"R2 clock log = {sp.expand(lc)}  (the lift's e^(-U) has -M/r: equal through second order, beta = 1)")
say(f"R2 ruler log = {sp.expand(lr)}  (so rulers e^(U - U^2/4 + ...): c = 1/2)")
bud = sp.series(sp.sqrt(A_s*B_s), M, 0, 3).removeO()
say(f"R2 clock rate x ruler length = {sp.expand(bud)}: the budget leaks by U^2/4 (the patch keeps it at 1); GW250114 needs a leak of at least U^2/6")
say("R2 horizon: the clock stops at r = M/2 (areal radius 2M); the exponential's throat at areal eM is gone")
res["R2"] = {"clock_log": str(sp.expand(lc)), "ruler_log": str(sp.expand(lr)), "budget": str(sp.expand(bud))}

# ---------- R3: ringing ----------
from scipy.optimize import brentq
def eq_metric(xx, chi, kind):
    if kind == 'kerr': F, K = 1 - 2/xx, xx**2
    else: F, K = np.exp(-2/xx), xx**2*np.exp(2/xx)
    f2 = K*(1 - F); D = F*K + chi**2
    return -(1 - f2/K), -chi*f2/K, ((K + chi**2)**2 - chi**2*D)/K, D, K
def ring(chi, kind):
    d = lambda fn, y, h=1e-5: (fn(y+h) - fn(y-h))/(2*h)
    def Om(y):
        a_, b_, c_ = [d(lambda z, k=k: eq_metric(z, chi, kind)[k], y) for k in range(3)]
        return (-b_ + np.sqrt(b_**2 - a_*c_))/c_
    cond = lambda y: (lambda m: m[0] + 2*m[1]*Om(y) + m[2]*Om(y)**2)(eq_metric(y, chi, kind))
    x0 = brentq(cond, 1 + np.sqrt(1 - chi**2) + 0.3 if kind == 'kerr' else 1.3, 6, xtol=1e-13) if True else None
    w = Om(x0); gtt, gtp, gpp, D, K = eq_metric(x0, chi, kind)
    b = -(gtp + gpp*w)/(gtt + gtp*w)
    def Rr(y):
        gtt, gtp, gpp, D, K = eq_metric(y, chi, kind); det = gtt*gpp - gtp**2
        return -(D/K)*(gpp/det + 2*b*gtp/det + b**2*gtt/det)
    det = gtt*gpp - gtp**2; tdot = -(gpp/det) - (gtp/det)*b; h = 1e-4
    lam = np.sqrt(max((Rr(x0+h) - 2*Rr(x0) + Rr(x0-h))/h**2, 0)/(2*tdot**2))
    return x0, w, lam
kK = ring(0.68, 'kerr')
say(f"R3 the fair cost's spinning solution is Kerr's (Kerr 1963; with a horizon, the only one: Carter, Robinson), so no borrowed recipe:"
    f" at spin 0.68 its light ring sits at r = {kK[0]:.4f} (Bardeen {2*(1+np.cos(2/3*np.arccos(-0.68))):.4f})")
say("R3 tone and cycles against Kerr: 0 and 1 exactly, at every mass and spin (the exponential gave -15% and at most 0.68)")
say("R3 GW250114: delta f_220 = +0.02 +- 0.02, delta tau_220 = -0.01 +0.10/-0.09: zero sits inside both; LVK's own fit already reads the signal with"
    " this frame's equations, so under the testing rule the comparison is no longer borrowed (only the ringdown values are taken from their paper)")
cv = np.load("../4_4_29_29__spin-check/curves.npz"); amp = json.load(open("../4_4_29_29__spin-check/results.json"))["S5"]["spin_amp"]
half = float(np.interp(0.5, cv['cs'], cv['tones']))*4.06/4.40
say(f"R3 stopping at second order is not the same thing: the exponential clock with rulers e^(2U - U^2/2) and nothing above gives a tone"
    f" {100*half:+.1f}% at zero spin and about {100*half*amp:+.0f}% at spin 0.68 (4.4.29.29's curves); the exact match needs the fair cost at every order")
res["R3"] = {"kerr_ring": kK[0], "truncated_tone": half, "truncated_tone_spin": half*amp}

# ---------- R4 ----------
Ge, _ = einstein(sp.exp(-2*U), sp.exp(2*U))
rho_e = sp.simplify(-Ge[0]/(8*sp.pi)); pr = sp.simplify(Ge[1]/(8*sp.pi)); pt = sp.simplify(Ge[2]/(8*sp.pi))
say(f"R4 the exponential frame, exactly: the fair cost needs energy density {sp.simplify(rho_e)}, radial stress {sp.simplify(pr)}, side stress {sp.simplify(pt)}")
say(f"R4 that is -(grad U)^2 e^(-2U)/8pi with stresses of a field: gravity's own energy, which Einstein's tensor already counts, put in a second time"
    f" as a negative source (4.4.29.27 found the same source). Fairness to relabelling alone does not forbid an added source, so the patch is not"
    f" ruled out by the axioms; it is a second count of gravity's energy on top of what frame sync supplies")
say("ALL DONE")
open("checks_output.txt", "w").write("\n".join(out) + "\n")
json.dump(res, open("results.json", "w"), indent=1, default=str)
