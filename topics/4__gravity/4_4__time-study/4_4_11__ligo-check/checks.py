"""DRAFT. Do the chain's line ladders (D states per step) fit published LIGO-Virgo ringdown results?
Published input (Laghi, Carullo, Veitch, Del Pozzo, CQG 2021, arXiv:2011.03816, abstract): area-step constant
alpha = 15.6 +20.5 -13.3 combined over events to 1 Oct 2019; log odds (quantised vs GR) = 0.1 +- 0.6.
Interval level not stated in the abstract. Our link: each step's area is 4 ln D Planck areas (../4_4_14__states H3), so alpha = 4 ln D."""
import json, numpy as np
out = {}
def rec(name, ok, info=""):
    out[name] = {"pass": bool(ok), "info": info}; print(("PASS " if ok else "FAIL ") + name + " " + info)
a_med, a_lo, a_hi = 15.6, 15.6 - 13.3, 15.6 + 20.5
Ds = [2, 3, 4, 6]
alpha = {D: 4*np.log(D) for D in Ds}

# L1: the mapping alpha = 4 ln D, and the Schwarzschild line n alpha/(32 pi M) equals last round's n ln D/(8 pi M)
rec("L1 Bekenstein-Mukhanov's alpha is 4 ln D for the chain's count: D = 2 gives 2.77, D = 3 gives 4.39",
    all(abs(alpha[D]/(32*np.pi) - np.log(D)/(8*np.pi)) < 1e-15 for D in Ds), ", ".join(f"D={D}: {v:.2f}" for D, v in alpha.items()))

# L2: every small count sits inside the published range
inside = {D: a_lo <= alpha[D] <= a_hi for D in Ds}
rec("L2 D = 2, 3, 4 and 6 all sit inside the published range for alpha (2.3 to 36.1): the data allow every one",
    all(inside.values()), f"range {a_lo:.1f} to {a_hi:.1f}")

# L3: the counts the range allows, D = e^(alpha/4)
D_lo, D_med, D_hi = np.exp(a_lo/4), np.exp(a_med/4), np.exp(a_hi/4)
rec("L3 the published range allows any count from about 2 up to about 8,000 (middle value about 49)",
    1.5 < D_lo < 2.0 and 40 < D_med < 60 and 5e3 < D_hi < 1e4, f"D from {D_lo:.2f} to {D_hi:.0f}, middle {D_med:.0f}")
out["D_range"] = [D_lo, D_med, D_hi]

# L4: the data don't prefer area steps over plain GR, or the reverse
rec("L4 log odds 0.1 +- 0.6: the data neither favour nor rule out area steps compared with plain general relativity",
    abs(0.1) < 0.6, "odds within one error bar of zero")

# L5: rough scale to tell D = 2 from D = 3: alpha must be pinned to ~1.6; today's width is ~34. If the width shrinks like
# 1/sqrt(events), that's ~(34/1.6)^2 events of today's quality. Illustrative only, not a forecast.
width = a_hi - a_lo; gap = alpha[3] - alpha[2]
N_needed = (width/gap)**2
rec("L5 rough scale: telling 2 states from 3 needs alpha pinned ~20 times better, roughly 400+ events of today's quality (illustrative)",
    300 < N_needed < 600, f"width {width:.1f}, gap {gap:.2f}, events ~{N_needed:.0f}")
out["alpha"] = {str(D): v for D, v in alpha.items()}; out["published"] = [a_lo, a_med, a_hi]
print(f"{sum(1 for v in out.values() if isinstance(v, dict) and v.get('pass') is True)} of 5 pass")
json.dump(out, open("results.json", "w"), indent=1)
