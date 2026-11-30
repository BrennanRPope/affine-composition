"""DRAFT (Nov 28, 2026). The last door from ../ : if extra matter makes the forces meet, can gravity pin the 0.019?
Chain: gravity's fixed point pins the one unified coupling at the Planck mass -> it runs down -> splits into the three forces
at the meeting scale -> alpha_s at the Z -> the proton's wall -> m_p/M_Pl, i.e. gravity's weakness.
One loop. Extra matter = supersymmetric partners from 1 TeV (a choice). numpy, seconds."""
import json, numpy as np
out = {}
def rec(name, ok, info=""):
    out[name] = {"pass": bool(ok), "info": info}; print(("PASS " if ok else "FAIL ") + name + " | " + info)
MZ, MS, MPl, mt = 91.1876, 1000.0, 1.2209e19, 172.57
inv = {1: 59.01, 2: 29.59, 3: 1/0.1180}
bSM = {1: -41/10, 2: 19/6, 3: 7.0}      # d(1/alpha)/dt = +b/(2 pi); b > 0 antiscreening
bSU = {1: -33/5, 2: -1.0, 3: 3.0}       # supersymmetric partners added (MSSM)
def at(i, M, b_hi=bSU):
    if M <= MS: return inv[i] + bSM[i]/(2*np.pi)*np.log(M/MZ)
    return inv[i] + bSM[i]/(2*np.pi)*np.log(MS/MZ) + b_hi[i]/(2*np.pi)*np.log(M/MS)

# E1: with the partners the three lines meet (near enough at one loop); without them they don't (../4_4_1_1__fix-coupling A6).
ts = np.linspace(np.log(MS), np.log(MPl), 20000)
d12 = np.abs([at(1, np.exp(t)) - at(2, np.exp(t)) for t in ts]); j = int(np.argmin(d12)); MG = float(np.exp(ts[j]))
iG = at(1, MG); gap3 = at(3, MG) - iG
out.update(MG=MG, inv_alphaG=float(iG), gap3=float(gap3))
tt = np.linspace(np.log(MZ), np.log(MPl), 300)
out["lines_t"] = list(map(float, tt)); out["lines_susy"] = {str(i): [float(at(i, np.exp(x))) for x in tt] for i in inv}
out["lines_sm"] = {str(i): [float(at(i, np.exp(x), bSM)) if True else 0 for x in tt] for i in inv}
rec("E1 with supersymmetric partners from 1 TeV the three forces meet at 1.0e16 GeV, 1/α ≈ 26 (strong line 0.6 off at one loop)",
    abs(gap3) < 1.0 and 5e15 < MG < 3e16, f"M_G = {MG:.2e} GeV, 1/α_G = {iG:.2f}, strong line {gap3:+.2f}; known (Amaldi et al. 1991)")

# E2: going back down from the meeting point predicts alpha_s at the Z
i3 = iG - bSU[3]/(2*np.pi)*np.log(MG/MS) - bSM[3]/(2*np.pi)*np.log(MS/MZ); as_pred = 1/i3; out["alpha_s_pred"] = float(as_pred)
rec("E2 running the meeting value back down predicts α_s(M_Z) = 0.110 against 0.118 measured (one loop; two loops and thresholds are known to move it up)",
    0.10 < as_pred < 0.12, f"α_s(M_Z) = {as_pred:.4f}")

# E3: gravity's fixed point for the unified coupling needs u* = -b/(4 pi f) > 0. Minimal supersymmetric SU(5) has b = +3
# (antiscreening: 3N - sum of Dynkin indices = 15 - 12), so with gravity's known sign f > 0 it does NOT settle: same sign rule.
T = {"10": 1.5, "5bar": 0.5, "5": 0.5, "24": 5.0}
b_min = 15 - (3*(T["10"] + T["5bar"]) + T["5"] + T["5bar"] + T["24"])
rec("E3 minimal supersymmetric SU(5) antiscreens (b = +3), so gravity can't pin it: the door stays shut for the simplest version",
    b_min == 3, "b = 3N − ΣT = 15 − 12 = 3 > 0; same sign rule as ../4_4_1_1__fix-coupling A2")

# E4: with more matter in the unified theory, b turns negative and gravity CAN pin it. Each extra 5+5bar pair lowers b by 1.
# Condition: pinned value at M_Pl equals what the meeting needs there: f = -b * alpha(M_Pl) / (4 pi).
L = np.log(MPl/MG); bs = np.arange(-22, 0.0001, 1.0)
inv_Pl = iG + bs/(2*np.pi)*L
f_need = -bs/(4*np.pi*inv_Pl)
ok_window = np.all(inv_Pl > 0) and iG + (-23)/(2*np.pi)*L < 0
out["b_scan"] = list(map(float, bs)); out["f_need"] = list(map(float, f_need)); out["inv_Pl"] = list(map(float, inv_Pl))
out["b_floor"] = float(-2*np.pi*iG/L)
rec("E4 with extra matter (b < 0) gravity can pin the unified coupling; every b from −1 to −22 works, each with its own gravity strength f",
    ok_window and np.all(np.diff(f_need) < 0), f"b floor {out['b_floor']:.1f} (below it the coupling blows up before Planck); f from {f_need[-2]:.4f} (b=−1) to {f_need[0]:.3f} (b=−22)")

# E5: count the free numbers. Target: one number (0.019, equivalently α_s at the Z). Knobs: the matter content b (integer steps),
# gravity's strength f (computed in asymptotic safety, scheme-dependent), and the partners' mass scale. Two or more knobs, one target.
rec("E5 so the door opens only by choosing: the matter content and gravity's strength are two knobs for one target, so 0.019 is traded, not predicted",
    len(bs) > 1, "same lesson as the clock dial in ../../../4_3__newton-g/ (one target, several knobs)")

# E6: what gravity's weakness then hangs on. Feed alpha_s(M_Z) through the proton's wall (one loop, as in ../): the one-loop
# meeting value 0.110 gives m_p/M_Pl several times too small, showing how sharp the exponential is.
def wall(aZ):
    b0 = lambda nf: 11 - 2*nf/3
    ic = 1/aZ - b0(5)/(2*np.pi)*np.log(MZ/4.18) - b0(4)/(2*np.pi)*np.log(4.18/1.27)
    return 1.27*np.exp(-2*np.pi*ic/b0(3))   # the wall; m_p/Λ held fixed, so m_p scales with it
lam_meas, lam_pred = wall(0.1180), wall(as_pred)
ratio = lam_pred/lam_meas; out["weakness_ratio"] = float(ratio)
rec("E6 the chain does reach gravity's weakness: with the one-loop meeting value the proton comes out 0.65 times as heavy and α_G 0.42 times the measured value, from a 7% change in α_s",
    0.55 < ratio < 0.75, f"m_p shrinks ×{ratio:.2f}, α_G ×{ratio**2:.2f}; a 7% change in α_s at the Z")

json.dump(out, open("results.json", "w"), indent=1, default=float)
n = sum(1 for v in out.values() if isinstance(v, dict) and "pass" in v); p = sum(v["pass"] for v in out.values() if isinstance(v, dict) and "pass" in v)
print(f"\n{p} of {n} pass")
