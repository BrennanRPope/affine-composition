"""DRAFT checks: are the sign of E and the sign of k one fact or two? (Nov 28, 2026)
Uses the one-equation page:  1 + k*A = exp(-k*E*t/hbar).
"""
import json
import numpy as np
import sympy as sp

R = {}; out = []
def report(name, ok, msg):
    R[name] = {"pass": bool(ok), "detail": msg}
    out.append(f"{name}: {'PASS' if ok else 'FAIL'}  {msg}")

a, b, k, E, t, hb = sp.symbols('a b k E t hbar', real=True)
law = lambda x, y, kk: x + y + kk*x*y

# S1 the law with -k is the law with k after flipping the sign of every step
s1a = sp.simplify(-law(-a, -b, k) - law(a, b, -k)) == 0
# steps are a = -E dt/hbar, so flipping steps = flipping E; the lift only sees the product k*E*t
lift = sp.exp(-k*E*t/hb)
s1b = all(sp.simplify(lift.subs({k: sk*k, E: se*E, t: st*t}, simultaneous=True) - lift) == 0
          for sk, se, st in [(-1, -1, 1), (-1, 1, -1), (1, -1, -1)])
report("S1", s1a and s1b, "-((-a) o_k (-b)) = a o_{-k} b exactly; the lift depends only on k*E*t, so flipping any two of the "
       "three signs (k, E, t) changes nothing: only the one sign of k*E*t has meaning")

# S2 imaginary-time chain on a spectrum bounded below: which sign combos fall into -1/k (pick a ground state)
n = np.arange(0, 40); Epos = n + 0.5           # harmonic oscillator levels, bounded below
rng = np.random.default_rng(3); c0 = rng.normal(size=n.size); c0 /= np.linalg.norm(c0)
def run(kk, spec, tau=8.0):
    with np.errstate(over="ignore"):
        g = np.exp(-kk*spec*tau)
    return g
cases = {}
for kk in (+1, -1):
    for sgn in (+1, -1):
        g = run(kk, sgn*Epos)
        with np.errstate(over="ignore", invalid="ignore"):
            cvec = c0*g
            fin = np.all(np.isfinite(cvec)) and np.max(np.abs(cvec)) < 1e3
            if fin:
                p = cvec/np.linalg.norm(cvec); overlap = abs(p[np.argmin(sgn*kk*Epos)])
            else:
                overlap = None
        cases[f"k={kk:+d},E{'>=0' if sgn > 0 else '<=0'}"] = {"settles": bool(fin), "max_gain": float(np.max(g)) if np.all(np.isfinite(g)) else "inf",
                                                              "overlap_with_lowest": overlap}
settle = {kq: v["settles"] for kq, v in cases.items()}
s2 = settle == {"k=+1,E>=0": True, "k=+1,E<=0": False, "k=-1,E>=0": False, "k=-1,E<=0": True}
R["S2_cases"] = cases
report("S2", s2, f"harmonic levels, tau = 8: settles for (k>0, E>=0) and (k<0, E<=0), blows up (gain {np.exp(39.5*8):.1e}) "
       "for the mixed pairs; the two settling cases are the same chain (S1)")

# S3 a spectrum unbounded on both sides: no sign of k settles
Eboth = np.concatenate([-(n + 0.5), n + 0.5])
both = [np.max(np.exp(-kk*Eboth*8.0)) for kk in (+1, -1)]
s3 = all(g > 1e100 for g in both)
report("S3", s3, f"levels running both ways (+-): max gain {both[0]:.1e} for k>0 and {both[1]:.1e} for k<0; no arrow either way. "
       "An arrow needs the levels bounded on one side; WHICH side then picks the sign of k*E")

# S4 horizon: x - ct = rho e^{-s kappa t/c} with s = sign(k*kappa). s>0 falls in forward (black hole), s<0 grows (white hole);
# flipping k is the same as flipping t (time reverse), as in bridges-study/horizon-inside H4, H6
rho, kap, cc, tt = sp.symbols('rho kappa c t', positive=True)
u = lambda s, tv: rho*sp.exp(-s*kap*tv/cc)
s4a = sp.limit(u(1, tt), tt, sp.oo) == 0 and sp.limit(u(-1, tt), tt, sp.oo) == sp.oo
s4b = sp.simplify(u(-1, tt) - u(1, -tt)) == 0
report("S4", s4a and s4b, "with s = sign(k*kappa): s>0 the light-ray coordinate falls to the horizon as t grows (things fall in: black "
       "hole), s<0 it runs away (white hole); s -> -s is exactly t -> -t")

# S5 the helix: a negative-energy helix is the positive one run backward (it winds the other way round the axis -1/k)
x = sp.symbols('x', real=True)
s5 = sp.simplify(sp.exp(-sp.I*(-E)*t/hb) - sp.exp(-sp.I*E*(-t)/hb)) == 0
ts = np.linspace(0, 1, 400)
wind_pos = np.unwrap(np.angle(np.exp(-1j*2*np.pi*ts)))[-1]
wind_neg = np.unwrap(np.angle(np.exp(+1j*2*np.pi*ts)))[-1]
s5 = s5 and np.isclose(wind_pos, -2*np.pi) and np.isclose(wind_neg, 2*np.pi)
report("S5", s5, "e^{-i(-E)t/hbar} = e^{-iE(-t)/hbar}: a negative-energy helix is a positive-energy helix run backward in time; "
       "it winds once the other way round the same axis (the Stueckelberg-Feynman reading of antiparticles)")

# S6 heat: the horizon's Boltzmann weights only add up to a finite total when k*E is bounded below
beta = 1.0
Z = {}
for kk in (+1, -1):
    terms = np.exp(-kk*Epos*beta)
    Z[kk] = float(np.sum(terms[:20])), float(np.sum(terms))
s6 = abs(Z[1][1] - 1/(2*np.sinh(0.5))) < 1e-12 and Z[-1][1] > 1e15
R["S6_Z"] = {str(kq): v for kq, v in Z.items()}
report("S6", s6, f"sum of e^(-k E beta) over oscillator levels: k>0 gives {Z[1][1]:.6f} = 1/(2 sinh(1/2)); k<0 grows without bound "
       f"({Z[-1][1]:.1e} at 40 levels): a temperature exists only for the settling sign")

npass = sum(v["pass"] for v in R.values() if isinstance(v, dict) and "pass" in v)
ntot = sum(1 for v in R.values() if isinstance(v, dict) and "pass" in v)
out.append(f"\n{npass} of {ntot} pass")
print("\n".join(out))
open("checks_output.txt", "w").write("\n".join(out) + "\n")
json.dump(R, open("results.json", "w"), indent=1, default=str)
