"""6.2.9.1 checks: is a dial setting as irreversible as what it drops? Reads runs_results.json (from runs.py);
two small live checks. Each check well under a second."""
import json, sys, time
import numpy as np
from arrow import compose, coherent_soft, shear_start, rel

R = json.load(open("runs_results.json"))
res = []


def check(name, ok, detail=""):
    res.append(ok)
    print(("PASS" if ok else "FAIL"), name, f" [{detail}]" if detail else "")


def get(flow, T, name, every=0.25):
    return next(r for r in R if r["flow"] == flow and r["T"] == T and r["name"] == name
                and r.get("every", 0.25) == every)


filters = [r for r in R if r["name"].split(":")[0] in ("hard", "soft", "cut") and r.get("every", 0.25) == 0.25]
stam = [r for r in R if r["name"] == "stam"]
exact = sorted([r for r in R if r["name"] == "exact" and r["flow"] == "turb"], key=lambda r: r["T"])
grow = {(r["flow"], r["T"]): r for r in R if r["name"] == "growth"}

t = time.time()
ratios = [r["back"] / r["D"] for r in filters]
Ds = [r["D"] for r in filters]
check("F1 every filter setting (hard, smooth, cut; two flows; T 2 to 16) comes back within its quadrature drop D "
      "to a factor under 2", min(ratios) > 0.45 and max(ratios) < 1.8,
      f"{len(filters)} cases, back/D from {min(ratios):.2f} to {max(ratios):.2f}, D from {min(Ds):.4f} to {max(Ds):.2f}")
fit = np.polyfit(np.log(Ds), np.log([r["back"] for r in filters]), 1)
check("F2 across all filter cases, back error grows like D to the first power", 0.85 < fit[0] < 1.15,
      f"log-log slope {fit[0]:.2f}")
SR = [r["back"] / r["S"] for r in filters]
cs = [r["cos"] for r in filters if r["flow"] == "turb"]
check("F3 consecutive drops point the same way (cos > 0.6 in turbulence) yet do not add as a plain sum: back is "
      "under half of the summed drops", min(cs) > 0.6 and max(SR) < 0.5,
      f"cos {min(cs):.2f} to {max(cs):.2f}; back / sum {min(SR):.2f} to {max(SR):.2f}")
st = [r["back"] / r["D"] for r in stam]
ss = [r["back"] / r["S"] for r in stam]
check("S1 bound: the graphics solver is the exception, 2.5x or more beyond its quadrature drop", min(st) >= 2.5,
      f"back/D {', '.join(f'{x:.2f}' for x in st)}")
check("S2 its losses add as a plain sum instead: back is 0.6 to 1.0 of the summed defects",
      0.6 <= min(ss) and max(ss) <= 1.0, f"back/sum {', '.join(f'{x:.2f}' for x in ss)}")
lam = [0.25, 0.5, 1, 2, 4]
sb = [get("shear", 4.0, f"soft:{l}")["back"] for l in lam]
sd = [get("shear", 4.0, f"soft:{l}")["D"] for l in lam]
check("D1 the smooth dial: back error and drop both rise steadily as the shrink threshold rises (no jumps)",
      all(np.diff(sb) > 0) and all(np.diff(sd) > 0) and max(np.diff(np.log(sb)) / np.log(2)) < 2.6,
      f"back {', '.join(f'{x:.4f}' for x in sb)}")
eb = [r["back"] for r in exact]
check("E1 the exact solver comes back within 1e-6 at short times and loses more as T grows (its own "
      "time steps are not exactly reversible, and the flow stretches that)", eb[0] < 1e-6 and all(np.diff(eb) > 0),
      f"T 2, 4, 8, 16: {', '.join(f'{x:.1e}' for x in eb)}")
g = [grow[("turb", T)]["all"][-1] for T in (2.0, 4.0, 8.0, 16.0)]
check("E2 the turbulent flow stretches small errors more and more: under 2x by T = 4, over 10x by T = 16",
      g[1] < 2 and g[3] > 10, f"growth {', '.join(f'{x:.2f}' for x in g)}")
over = []
for T in (8.0, 16.0):
    G = grow[("turb", T)]
    sig = np.polyfit(np.r_[0, G["taus"]], np.log(np.r_[1, G["all"]]), 1)[0]
    n = int(round(T / 0.25))
    tau = np.r_[np.arange(1, n + 1) * 0.25, T - np.arange(1, n + 1) * 0.25]
    for nm in ("hard:0.5", "cut:32", "cut:40"):
        r = get("turb", T, nm)
        pred = np.sqrt(np.sum((np.array(r["drops"]) * np.exp(sig * tau)) ** 2))
        over.append(pred / r["back"])
check("M1 miss kept: treating drops as small errors the flow then stretches overshoots 2x to 6x, where plain "
      "adding fits", min(over) > 2, f"overshoot {min(over):.1f} to {max(over):.1f}")
Dv, Sv, pv, bd = [], [], [], []
for f in ("shear", "turb"):
    for nm in ("hard:1", "cut:21"):
        rs = [get(f, 4.0, nm, e) for e in (0.125, 0.25, 0.5, 1.0)]
        D = [r["D"] for r in rs]; S = [r["S"] for r in rs]
        Dv.append(max(D) / min(D)); Sv.append(max(S) / min(S))
        bd += [r["back"] / r["D"] for r in rs]
        mean = [r["S"] / len(r["drops"]) for r in rs]
        pv.append(np.polyfit(np.log([0.125, 0.25, 0.5, 1.0]), np.log(mean), 1)[0])
check("I1 for the coherent split (keep-or-drop), the quadrature drop D hardly depends on how often it acts "
      "(interval 0.125 to 1), while the plain sum changes 3x", max(Dv[0], Dv[2]) < 1.25 and min(Sv[0], Sv[2]) > 2.5,
      f"D varies {Dv[0]:.2f}x, {Dv[2]:.2f}x; sum varies {Sv[0]:.1f}x, {Sv[2]:.1f}x (shear, turbulence)")
check("I2 its drops grow like the square root of the interval, as a spread does (variance in proportion to time); "
      "the spectral cut sits between a spread (1/2) and a drift (1)",
      all(0.4 < pv[i] < 0.55 for i in (0, 2)) and all(0.55 < pv[i] < 0.95 for i in (1, 3)),
      f"split {pv[0]:.2f}, {pv[2]:.2f}; cut {pv[1]:.2f}, {pv[3]:.2f}")
check("I3 back error stays within a factor of 2 of D at every interval", min(bd) > 0.45 and max(bd) < 2,
      f"back/D {min(bd):.2f} to {max(bd):.2f}")
m, d, k = 1.07, 0.03, (1.07 - 1) / 0.03
law = 0.0
for _ in range(10):
    law = law + d + k * law * d
al, _ = compose([d] * 10, m)
check("L1 the error map e -> m e + d is the law's element d on dial k = (m - 1)/d: ten steps agree",
      abs(al - law) < 1e-12 and abs(al - d * (m ** 10 - 1) / (m - 1)) < 1e-12, f"{al:.6f}")
w = shear_start(64)
f1, f2 = coherent_soft(1.0)(w), coherent_soft(1.01)(w)
check("L2 the smooth dial moves its output smoothly: a 1% turn of the threshold changes the field by under 0.1%",
      rel(f1, f2) < 1e-3, f"{rel(f1, f2):.1e}")
print(f"{sum(res)} of {len(res)} pass  ({time.time() - t:.2f} s)")
sys.exit(0 if all(res) else 1)
