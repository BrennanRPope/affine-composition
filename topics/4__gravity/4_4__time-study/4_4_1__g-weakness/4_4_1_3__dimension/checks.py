"""DRAFT (Nov 29, 2026). Keep chasing the 0.019: could the dimension of spacetime near the Planck scale pin the strong coupling?
In d dimensions a gauge coupling carries units; its dimensionless version gets a linear term (d - 4)*alpha in its running,
the same shape as gravity's term in ../4_4_1_1__fix-coupling/ (2f <-> 4 - d). One loop, SM content. numpy + sympy, seconds."""
import json, numpy as np, sympy as sp
out = {}
def rec(name, ok, info=""):
    out[name] = {"pass": bool(ok), "info": info}; print(("PASS " if ok else "FAIL ") + name + " | " + info)
law = lambda a, b, k: a + b + k*a*b
MZ, mt, MPl = 91.1876, 172.57, 1.2209e19
inv_MZ = {"U(1)": 59.01, "SU(2)": 29.59, "SU(3)": 1/0.1180}
bsm = {"U(1)": -41/10, "SU(2)": 19/6, "SU(3)": 7.0}      # d(1/alpha)/dt = +b/(2pi); b > 0 antiscreening
def inv_at(g, M):
    if g == "SU(3)": return inv_MZ[g] + (23/3)/(2*np.pi)*np.log(mt/MZ) + bsm[g]/(2*np.pi)*np.log(M/mt)
    return inv_MZ[g] + bsm[g]/(2*np.pi)*np.log(M/MZ)
aPl = {g: 1/inv_at(g, MPl) for g in bsm}; out["alpha_Pl"] = aPl

# D1: dimension term = gravity's term. d alpha/dt = c*alpha - b alpha^2/(2pi) with c = d - 4 (dimension) or c = -2f (gravity).
# In u = 1/alpha: du/dt = -c u + b/(2pi). Steps compose by a ∘₁ b with lift 1 + A = e^(-c s): the one-equation form again.
u0, s1, s2, c, b = sp.symbols('u0 s1 s2 c b', real=True)
us = b/(2*sp.pi*c); flow = lambda u, s: us + (u - us)*sp.exp(-c*s)
A = lambda ub, s: (flow(ub, s) - ub)/(ub - us)
ok = sp.simplify(law(A(u0, s1), A(flow(u0, s1), s2), 1) - A(u0, s1 + s2)) == 0
rec("D1 a dimension other than 4 adds the same linear term as gravity (c = d − 4 plays −2f); steps still compose by a ∘₁ b with the one-equation lift",
    ok, "fixed point α* = 2πc/b, positive only if c and b have the same sign")

# D2: the one target any mechanism has to hit. alpha_s(MPl) = 0.019 is a fixed point only if c = b*alpha/(2pi) for SU(3).
target = {g: bsm[g]*aPl[g]/(2*np.pi) for g in bsm}; out["c_needed"] = target
rec("D2 mechanism-free target: the strong coupling sits at 0.019 only if something adds +0.021 α per e-fold to its running (a push of +2.1%)",
    abs(target["SU(3)"] - 0.0213) < 5e-4, f"c needed: U(1) {target['U(1)']:+.4f}, SU(2) {target['SU(2)']:+.4f}, SU(3) {target['SU(3)']:+.4f}")

# D3: what dimension would that be? d = 4 + c. Strong needs 4.021 (slightly MORE than 4); hypercharge needs 3.980 (slightly less).
d_need = {g: 4 + target[g] for g in bsm}; out["d_needed"] = d_need
rec("D3 as a dimension: the strong force would need spacetime at d = 4.021 near Planck; hypercharge would need 3.980",
    d_need["SU(3)"] > 4 > d_need["U(1)"], f"d: U(1) {d_need['U(1)']:.3f}, SU(2) {d_need['SU(2)']:.3f}, SU(3) {d_need['SU(3)']:.3f}")

# D4: what quantum gravity approaches actually find: the spectral dimension falls from 4 toward 2 at the Planck scale
# (CDT, Ambjorn-Jurkiewicz-Loll 2005; asymptotic safety, Lauscher-Reuter 2005; Horava 2009; Carlip's review 2017).
# Falling dimension (c < 0) has gravity's sign: it pins hypercharge only, and with d = 2 far too strongly.
c2 = 2 - 4; a_star_Y = 2*np.pi*c2/bsm["U(1)"]
rec("D4 the dimension found near Planck falls (toward 2), which has gravity's sign: it can pin hypercharge, never the strong force; full d = 2 would pin hypercharge at α ≈ 3, 100 times too strong",
    c2 < 0 and a_star_Y > 1, f"d = 2: hypercharge α* = {a_star_Y:.2f} vs {aPl['U(1)']:.3f} measured at Planck")

# D5: a smooth fall 4 -> 2 above M_Pl (one illustrative profile, a choice). Run DOWN from deep above Planck,
# from many starting strengths: an IR-attracting fixed point makes every start land on one Planck value (pinned);
# a force without one keeps its spread (free). Integrating up from today's values would just leave the fixed point.
from scipy.integrate import solve_ivp
def dim(t): return 2 + 2/(1 + np.exp((t - 6)/1.0))   # ~4 at Planck (t=0), ~2 twelve e-folds above
starts = {"U(1)": np.geomspace(1e-3, 10, 7), "SU(2)": np.geomspace(1e-8, 1e-7, 7), "SU(3)": np.geomspace(1e-8, 1e-7, 7)}
ts = np.linspace(12, 0, 601); runs = {}; land = {}
for g in bsm:
    runs[g] = []
    for a0 in starts[g]:
        sol = solve_ivp(lambda t, a: (dim(t) - 4)*a - bsm[g]*a*a/(2*np.pi), (12, 0), [a0], t_eval=ts, rtol=1e-9, atol=1e-14)
        runs[g].append(list(map(float, sol.y[0])))
    land[g] = [r[-1] for r in runs[g]]
spread = {g: max(v)/min(v) for g, v in land.items()}
out["runs_t"] = list(map(float, ts)); out["runs"] = runs; out["starts"] = {g: list(map(float, v)) for g, v in starts.items()}
out["landed"] = land; out["spread"] = spread; out["dim"] = [float(dim(t)) for t in ts]
rec("D5 with a smooth fall from 4 to 2 above Planck (illustrative), run down from many starts: every hypercharge start lands on one Planck value (pinned, and far too strong); weak and strong keep their spread (free)",
    spread["U(1)"] < 1.01 and spread["SU(3)"] > 5 and spread["SU(2)"] > 5,
    f"hypercharge starts 0.001 to 10 all land at {np.mean(land['U(1)']):.2f} (spread x{spread['U(1)']:.4f}); strong starts across x10 land across x{spread['SU(3)']:.1f}, weak x{spread['SU(2)']:.1f}")

# D6: the other side, d > 4 (extra dimensions opening up) does pin the strong force, but whole extra dimensions push far too hard.
extra = {n: 2*np.pi*n/bsm["SU(3)"] for n in [1, 2, 6, 7]}; out["alpha_star_extra"] = extra
rec("D6 a rising dimension (extra dimensions) has the right sign for the strong force, but one whole extra dimension pins it at 0.9, about 47 times too strong; it needs 0.021 of a dimension",
    extra[1] > 40*aPl["SU(3)"], ", ".join(f"n={n}: α* {v:.2f}" for n, v in extra.items()))

json.dump(out, open("results.json", "w"), indent=1, default=float)
n = sum(1 for v in out.values() if isinstance(v, dict) and "pass" in v); p = sum(v["pass"] for v in out.values() if isinstance(v, dict) and "pass" in v)
print(f"\n{p} of {n} pass")
