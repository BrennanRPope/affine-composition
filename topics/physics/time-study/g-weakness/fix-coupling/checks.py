"""DRAFT (Nov 28, 2026). Chasing the lead from ../ : can anything fix the strong coupling at the Planck scale (0.019)?
Known candidate: asymptotically safe gravity adds -f_g*g to every gauge beta function (same f_g for every gauge group;
f_g > 0, antiscreening, in the literature). One loop, SM content. numpy + sympy, seconds."""
import json, numpy as np, sympy as sp
out = {}
def rec(name, ok, info=""):
    out[name] = {"pass": bool(ok), "info": info}; print(("PASS " if ok else "FAIL ") + name + " | " + info)
law = lambda a, b, k: a + b + k*a*b
MZ, mt = 91.1876, 172.57
MPl, MPlr = 1.2209e19, 2.435e18
inv_MZ = {"U(1)": 59.01, "SU(2)": 29.59, "SU(3)": 1/0.1180}     # 1/alpha at MZ (GUT-normalised hypercharge), PDG
bsm = {"U(1)": -41/10, "SU(2)": 19/6, "SU(3)": 7.0}              # convention d(1/alpha)/dt = +b/(2pi); b > 0 is antiscreening
def inv_at(g, M):
    if g == "SU(3)": return inv_MZ[g] + (23/3)/(2*np.pi)*np.log(mt/MZ) + bsm[g]/(2*np.pi)*np.log(M/mt)
    return inv_MZ[g] + bsm[g]/(2*np.pi)*np.log(M/MZ)

# A1: with gravity on, u = 1/alpha obeys du/dt = 2 f u + b/(2pi). Relative steps A = (u_after - u_before)/(u_before - u*)
# compose by the law at k = 1, and 1 + A = exp(2 f s): the one-equation form. The -1/k point A = -1 is the fixed point u*,
# reached only after infinitely many e-folds. With f = 0 the lift is linear, 1 + A = 1 + (b/2pi) s / (u0 - u*) -> finite wall.
u0, s1, s2, f, b = sp.symbols('u0 s1 s2 f b', real=True)
ustar = -b/(4*sp.pi*f)
flow = lambda u, s: ustar + (u - ustar)*sp.exp(2*f*s)
A = lambda ub, s: (flow(ub, s) - ub)/(ub - ustar)
ok = sp.simplify(law(A(u0, s1), A(flow(u0, s1), s2), 1) - A(u0, s1 + s2)) == 0 and sp.simplify(1 + A(u0, s1) - sp.exp(2*f*s1)) == 0
rec("A1 with gravity's term, the coupling's steps still compose by a ∘₁ b, and the lift becomes 1 + A = e^(2f·s): the one-equation form; −1/k is now the fixed point, never reached in finite scale",
    ok, "f = 0 gives the linear lift and a finite wall (the strong force's Λ); f ≠ 0 gives the exponential lift")

# A2: a fixed point at positive coupling needs u* = -b/(4 pi f) > 0, i.e. sign(f) = -sign(b). With f > 0 (known sign):
# screening hypercharge (b < 0) settles; antiscreening SU(2), SU(3) run to zero and keep their Planck value free.
settles = {g: (-bsm[g]/(4*np.pi*0.01)) > 0 for g in bsm}
rec("A2 sign rule: a gauge coupling settles at a fixed value only if gravity's sign is opposite its own screening sign; with gravity's known sign only hypercharge settles",
    settles == {"U(1)": True, "SU(2)": False, "SU(3)": False}, f"settles at f>0: {settles}. Same shape as the sign test: only sign(k·E) matters, and only one pairing settles")

# A3: the f that puts each force's fixed point exactly at its measured Planck value: f = |b| alpha / (4 pi)
need = {}
for M, tag in [(MPl, "Planck mass"), (MPlr, "reduced Planck mass")]:
    need[tag] = {g: float(np.sign(-bsm[g])*abs(bsm[g])/(4*np.pi*inv_at(g, M))) for g in bsm}
out["f_needed"] = need; out["inv_alpha_MPl"] = {g: float(inv_at(g, MPl)) for g in bsm}
rec("A3 hypercharge sits at gravity's fixed point if f = +0.0098 (Planck mass) or +0.0095 (reduced): one number, gravity's strength, fixes hypercharge",
    abs(need["Planck mass"]["U(1)"] - 0.0098) < 2e-4, f"1/α at Planck: U(1) {inv_at('U(1)', MPl):.1f}, SU(2) {inv_at('SU(2)', MPl):.1f}, SU(3) {inv_at('SU(3)', MPl):.1f}")

# A4: near miss, flagged. The strong force would need |f| = 0.0106 to 0.0110, 8 to 16% off hypercharge's, and the opposite sign.
r1 = abs(need["Planck mass"]["SU(3)"]/need["Planck mass"]["U(1)"]); r2 = abs(need["reduced Planck mass"]["SU(3)"]/need["reduced Planck mass"]["U(1)"])
out["near_miss_ratio"] = [float(r1), float(r2)]
rec("A4 near miss: the strong force would need |f| 8–16% bigger than hypercharge's, and of the opposite sign; the gap moves with the scale chosen, so it's numerology, not evidence",
    1.05 < r1 < 1.12 and 1.12 < r2 < 1.2 and need["Planck mass"]["SU(3)"] < 0, f"ratio {r1:.3f} (Planck mass), {r2:.3f} (reduced); SU(2) needs {abs(need['Planck mass']['SU(2)']):.4f}, half")

# A5: so gravity leaves the strong coupling's Planck value as a free starting point (a 'relevant direction'), as the literature finds.
ts = np.linspace(0, 6, 61); fval = need["Planck mass"]["U(1)"]
runs = {}
for g in bsm:
    u = inv_at(g, MPl); us = -bsm[g]/(4*np.pi*fval)
    runs[g] = list(map(float, 1/(us + (u - us)*np.exp(2*fval*ts*10))))  # 10 e-folds per unit on the plot axis
out["runs_t"] = list(map(float, ts*10)); out["runs"] = runs
a_end = {g: runs[g][-1] for g in runs}
rec("A5 above Planck with that f: hypercharge stays at its value, SU(2) and SU(3) fall toward zero; so their Planck values are inputs, not outputs",
    abs(a_end["U(1)"]/runs["U(1)"][0] - 1) < 1e-9 and a_end["SU(3)"] < runs["SU(3)"][0] and a_end["SU(2)"] < runs["SU(2)"][0], "matches Eichhorn–Held: non-Abelian couplings stay free parameters")

# A6: the one remaining door: a tie between the chains (they meet at one scale). Then hypercharge's fixed value would fix alpha_s.
# In the Standard Model at one loop the three 1/alpha lines do not meet.
tt = np.linspace(np.log(MZ), np.log(MPl), 4000)
lines = {g: np.array([inv_at(g, np.exp(x)) for x in tt]) for g in bsm}
spread = np.max(np.vstack(list(lines.values())), axis=0) - np.min(np.vstack(list(lines.values())), axis=0)
i = int(np.argmin(spread)); out["min_spread"] = float(spread[i]); out["min_spread_GeV"] = float(np.exp(tt[i]))
out["lines_t"] = list(map(float, tt[::40])); out["lines"] = {g: list(map(float, v[::40])) for g, v in lines.items()}
rec("A6 the only door left is a tie between the chains: if they met, gravity's hypercharge value would fix 0.019. In the Standard Model they miss: closest spread 1/α ≈ 3.6 near 10^14 GeV",
    spread[i] > 3, f"min spread {spread[i]:.2f} at {np.exp(tt[i]):.1e} GeV (known: SM couplings don't unify; extra matter, e.g. supersymmetry, makes them meet)")

json.dump(out, open("results.json", "w"), indent=1, default=float)
n = sum(1 for v in out.values() if isinstance(v, dict) and "pass" in v); p = sum(v["pass"] for v in out.values() if isinstance(v, dict) and "pass" in v)
print(f"\n{p} of {n} pass")
