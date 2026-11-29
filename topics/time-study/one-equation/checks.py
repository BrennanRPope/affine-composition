"""DRAFT checks: one equation for the four jobs of the -1/k point (Nov 28, 2026).

Master equation (the law's lift written as an exponential):

    1 + k*A(t) = exp(-k * E * t / hbar),   k = e^{i*theta}

A(t) is a chain of law steps a = -E*dt/hbar composed with  a o_k b = a + b + k*a*b.
-1/k is the point where the left side is 0: the one value exp never takes.
"""
import json
import numpy as np
import sympy as sp

R = {}
out = []
def report(name, ok, msg):
    R[name] = {"pass": bool(ok), "detail": msg}
    out.append(f"{name}: {'PASS' if ok else 'FAIL'}  {msg}")

# physical constants (SI, CODATA 2018)
hbar = 1.054571817e-34; c = 2.99792458e8; G = 6.67430e-11; kB = 1.380649e-23
me = 9.1093837015e-31; Msun = 1.98847e30; h = 2*np.pi*hbar

# O1 the lift turns the law into multiplication; an N-step chain becomes the exponential
a, b, k, E, t, hb, N = sp.symbols('a b k E t hbar N', positive=True)
law = a + b + k*a*b
o1a = sp.simplify((1 + k*law) - (1 + k*a)*(1 + k*b)) == 0
chainN = ((1 - k*E*t/(hb*N))**N - 1)/k
lim = sp.limit((1 - k*E*t/(hb*N))**N, N, sp.oo)
o1b = sp.simplify(lim - sp.exp(-k*E*t/hb)) == 0
A_t = (sp.exp(-k*E*t/hb) - 1)/k
o1c = sp.simplify(sp.limit(A_t, k, 0) + E*t/hb) == 0
report("O1", o1a and o1b and o1c,
       "1+k(a o b)=(1+ka)(1+kb); N-step chain -> 1+kA = exp(-kEt/hbar); k->0 gives plain adding A=-Et/hbar")

# O2 real time (k = i): the chain is a helix whose axis is the point -1/k; pitch = h/E; E = mc^2 for a mass at rest
kk = 1j; Ev = me*c**2
ts = np.linspace(0, 5*h/Ev, 2001)
A = (np.exp(-kk*Ev*ts/hbar) - 1)/kk
dist = np.abs(A - (-1/kk))
per = 2*np.pi*hbar/Ev
# first return of the lift to 1
lift = np.exp(-kk*Ev*ts/hbar)
o2 = np.allclose(dist, 1/abs(kk), atol=1e-12) and abs(per - h/(me*c**2)) < 1e-30
R["electron_turn_period_s"] = per
report("O2", o2, f"k=i: |A-(-1/k)| = 1/|k| for all t (max dev {np.max(abs(dist-1)):.1e}); axis = -1/k; "
       f"one turn takes h/(mc^2) = {per:.3e} s for an electron")

# O3 arrow: exp omits 0, so finite chains of ordinary steps never reach -1/k; one step onto it erases everything
rng = np.random.default_rng(1)
kr = 1.0
states = rng.normal(size=1000) + 1j*rng.normal(size=1000)
s = states.copy()
for _ in range(2000):
    st = rng.normal(scale=0.05) + 1j*rng.normal(scale=0.05)   # ordinary steps (never exactly -1/k)
    s = s + st + kr*s*st
n_ord = len(np.unique(np.round(s, 9)))
minlift = np.min(np.abs(1 + kr*s))
s2 = s + (-1/kr) + kr*s*(-1/kr)          # one step exactly onto -1/k
n_abs = len(np.unique(np.round(s2, 12)))
# time reverse: (E,t) -> (-E,-t) leaves the equation unchanged, so the direction needs E bounded below
Es, ts_ = sp.symbols('E_s t_s', real=True)
sym = sp.simplify(sp.exp(-k*(-Es)*(-ts_)/hb) - sp.exp(-k*Es*ts_/hb)) == 0
o3 = n_ord == 1000 and n_abs == 1 and minlift > 0 and sym
report("O3", o3, f"2000 ordinary steps keep {n_ord}/1000 states (smallest lift {minlift:.2e} > 0); one step onto -1/k leaves {n_abs}; "
       "equation is unchanged by (E,t)->(-E,-t), so WHICH way the arrow points needs E >= 0 as an extra input")

# O4 the speed limit: Doppler factor is the lift; c is the point where it hits 0; mass sets the scale
eta, m, v1, v2 = sp.symbols('eta m v1 v2', positive=True)
beta = sp.tanh(eta)
dop = sp.sqrt((1 - beta)/(1 + beta))
o4a = sp.simplify((dop - sp.exp(-eta)).rewrite(sp.exp)) == 0
add = (v1 + v2)/(1 + v1*v2)
D = lambda u: (1 - u)/(1 + u)
o4b = sp.simplify(D(add) - D(v1)*D(v2)) == 0                   # velocity addition = multiplying lifts
cc = sp.symbols('c', positive=True)
Erel = m*cc**2*sp.cosh(eta); prel = m*cc*sp.sinh(eta)
o4c = sp.simplify((Erel - prel*cc - m*cc**2*sp.exp(-eta)).rewrite(sp.exp)) == 0   # light-cone energy = mc^2 x lift
# composing 0.5c over and over: approaches 1 (=c), never reaches
u = 0.0
for _ in range(30):
    u = (u + 0.5)/(1 + 0.5*u)
o4 = o4a and o4b and o4c and u < 1
report("O4", o4, f"Doppler factor sqrt((1-v/c)/(1+v/c)) = e^-eta is the lift; adding speeds multiplies it; "
       f"E - pc = mc^2 e^-eta; lift = 0 only at v = c; 30 x 0.5c gives {u:.15f}c")

# O5 Wick: turning k from i to 1 at fixed k*t; size and phase of the lift
th = np.deg2rad([90, 67.5, 45, 22.5, 0]); x = 2.0   # x = E t / hbar
L = np.exp(-np.exp(1j*th)*x)
o5a = np.allclose(abs(L), np.exp(-x*np.cos(th))) and np.allclose(np.angle(L), -x*np.sin(th))
o5b = sp.simplify(sp.exp(-(sp.I*k)*E*(-sp.I*t)/hb) - sp.exp(-k*E*t/hb)) == 0
report("O5", o5a and o5b, "k -> i k with t -> -i t leaves the lift unchanged; |lift| = e^{-x cos theta}, phase = -x sin theta "
       "(orbit at 90 deg, spiral between, straight fall at 0)")

# O6 the horizon: the SAME equation is the null coordinate near any horizon
rho, kap, tt, tau = sp.symbols('rho kappa t tau', positive=True)
X = rho*sp.cosh(kap*tt/cc); cT = rho*sp.sinh(kap*tt/cc)
o6a = sp.simplify((X - cT - rho*sp.exp(-kap*tt/cc)).rewrite(sp.exp)) == 0          # x - ct = rho e^{-kappa t/c}: lift with kE/hbar = kappa/c, k = 1
Zw = (X - cT).subs(tt, -sp.I*tau)
o6b = sp.simplify((Zw - rho*sp.exp(sp.I*kap*tau/cc)).rewrite(sp.exp)) == 0       # Wick: circles the horizon
# smoothness: circumference/(2 pi rho) for a small loop of Euclidean period P, metric d rho^2 + rho^2 (kappa/c)^2 d tau^2
kv = 1.0; cv = 1.0
ratios = {}
for f in [0.5, 1.0, 2.0]:
    P = f*2*np.pi*cv/kv
    rr = 1e-3
    tg = np.linspace(0, P, 20001)
    circ = np.trapezoid(np.full_like(tg, rr*kv/cv), tg)
    ratios[f] = circ/(2*np.pi*rr)
o6 = o6a and o6b and abs(ratios[1.0] - 1) < 1e-9 and abs(ratios[0.5]-0.5) < 1e-9
R['cone_ratios'] = {str(kq): float(vq) for kq, vq in ratios.items()}
report("O6", o6, f"x - ct = rho e^(-kappa t/c) (falls to the horizon = light cone); Wick-turned = rho e^(i kappa tau/c) (circles it); "
       f"smooth only for period 2 pi c/kappa: circumference/(2 pi r) = 0.5, 1, 2 for 0.5, 1, 2 periods")

# O7 Hawking temperature with all constants: hbar/(kB T) = 2 pi c/kappa, kappa = c^4/(4GM)
r, M, Gs, cs, hs, ks = sp.symbols('r M G c hbar k_B', positive=True)
fr = 1 - 2*Gs*M/(r*cs**2); rs = 2*Gs*M/cs**2
kap_s = sp.simplify(cs**2*sp.diff(fr, r).subs(r, rs)/2)
T_s = sp.simplify(hs*kap_s/(2*sp.pi*cs*ks))
o7a = sp.simplify(T_s - hs*cs**3/(8*sp.pi*Gs*M*ks)) == 0
Tsun = hbar*c**3/(8*np.pi*G*Msun*kB)
Tunruh = hbar*9.81/(2*np.pi*c*kB)
R["T_sun_K"] = Tsun; R["T_unruh_1g_K"] = Tunruh
o7 = o7a and abs(Tsun - 6.17e-8)/6.17e-8 < 0.01
report("O7", o7, f"kappa = c^4/(4GM); T = hbar kappa/(2 pi c kB) = hbar c^3/(8 pi G M kB); "
       f"1 solar mass: {Tsun:.3e} K; Unruh at 1 g: {Tunruh:.2e} K")

# O8 mass inside the exponent: the hole's own helix (rate Mc^2/hbar) wound once round its own Euclidean loop
beta_s = 1/(ks*T_s)                  # loop length in Euclidean time is hbar*beta
phase = sp.simplify(M*cs**2/hs * hs*beta_s)
Area = 4*sp.pi*rs**2
S_BH = sp.simplify(ks*Area*cs**3/(4*Gs*hs))   # Bekenstein-Hawking
o8 = sp.simplify(phase - 2*S_BH/ks) == 0
report("O8", o8, "phase = (Mc^2/hbar) x (hbar beta) = Mc^2/(kB T) = 8 pi G M^2/(hbar c) = 2 S_BH/kB: "
       "mass sets both the turn rate and (through kappa) the loop length")

# O9 helix meets horizon: a mode's own helix (rate E/hbar) wound once round the horizon's Euclidean loop (hbar*beta)
# has lift exp(-E/(kB T)), the Boltzmann factor; composing the loop n times multiplies lifts, and the average n is Planck's
Tv = hbar*c**3/(8*np.pi*G*Msun*kB)
ok10 = True; worst = 0
for Emode in [0.3, 1.0, 3.0]:
    Em = Emode*kB*Tv
    Lloop = np.exp(-Em*(hbar/(kB*Tv))/hbar)
    n = np.arange(0, 400)
    nbar = np.sum(n*Lloop**n)/np.sum(Lloop**n)
    planck = 1/(np.exp(Em/(kB*Tv)) - 1)
    worst = max(worst, abs(nbar - planck)/planck)
ok10 = worst < 1e-10
report("O9", ok10, f"one Euclidean loop of a mode's helix has lift e^(-E/kB T); n loops compose to e^(-nE/kB T); "
       f"average n = 1/(e^(E/kB T) - 1), Planck's spectrum (worst rel. error {worst:.1e})")

# O10 honest limit: the equation fixes shapes, not scales
lam = sp.symbols('lambda', positive=True)
o9a = sp.simplify(sp.exp(-k*(lam*E)*(t/lam)/hb) - sp.exp(-k*E*t/hb)) == 0
o9b = Gs in kap_s.free_symbols        # kappa needs G: it does not come from the lift
report("O10", o9a and o9b, "rescaling E -> lam E, t -> t/lam changes nothing, so the values of hbar, c, m come from outside; "
       "kappa contains G, which the law does not supply")

npass = sum(v["pass"] for kq, v in R.items() if isinstance(v, dict) and "pass" in v)
ntot = sum(1 for kq, v in R.items() if isinstance(v, dict) and "pass" in v)
out.append(f"\n{npass} of {ntot} pass")
print("\n".join(out))
with open("checks_output.txt", "w") as fh: fh.write("\n".join(out) + "\n")
with open("results.json", "w") as fh: json.dump(R, fh, indent=1, default=str)
