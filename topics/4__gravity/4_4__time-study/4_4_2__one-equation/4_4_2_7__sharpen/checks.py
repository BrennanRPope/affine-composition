"""DRAFT. Checks for the sharpen round. Run: python3 checks.py"""
import json
import numpy as np
from model import *

res = {}
def check(name, ok, info):
    res[name] = {"pass": bool(ok), "info": info}
    print(("PASS " if ok else "FAIL ") + name + " | " + info)

# S1 reproduce kerr-lines: 251 Hz tone, m=2 ladder from ~187 Hz in ~11 Hz steps (D=2), spin 0.68, 68 Msun
T, Om, w = hats(0.68); M = 68 * MSUN_S
f220, f0, df = w / M / 2 / np.pi, 2 * Om / M / 2 / np.pi, T * np.log(2) / M / 2 / np.pi
check("S1 same ladder as kerr-lines: tone ~251 Hz, m=2 lines from ~187 Hz, ~11 Hz apart for D=2",
      abs(f220 - 251) < 2 and abs(f0 - 187) < 2 and abs(df - 11) < 0.5,
      f"tone {f220:.1f} Hz, first line {f0:.1f} Hz, spacing {df:.2f} Hz")

# S2 in GR the tone's place on the ladder depends on spin only (mass cancels)
a = N_measured(hats(0.7)[2] / (30 * MSUN_S) / (2 * np.pi), 30, 0.7, 2)
b = N_measured(hats(0.7)[2] / (300 * MSUN_S) / (2 * np.pi), 300, 0.7, 2)
check("S2 GR's tone sits at a place on the ladder fixed by spin alone (30 vs 300 Msun agree)",
      abs(a - b) < 1e-9 and abs(a - N_gr(0.7, 2)) < 1e-9, f"N = {a:.6f} and {b:.6f}")

# S3 today: GW150914's ringdown-only spin range spans several lines for every count
spans = {D: (float(N_gr(0.79, D)), float(N_gr(0.47, D))) for D in COUNTS}
check("S3 today GW150914's spin range (0.47 to 0.79) covers 1.5 to 4 line spacings, so it can't tell on-line from off-line",
      all(abs(h - l) > 1 for l, h in spans.values()),
      "; ".join(f"D={D}: {abs(h-l):.1f} spacings" for D, (l, h) in spans.items()))

# S4 how much louder: errors X times smaller so that sigma_N <= 0.125
X = {D: float(X_needed(D)) for D in COUNTS}
_, sf = sigma_N(1.0, 2)
check("S4 telling on-line from off-line needs a ringdown about 15 to 40 times cleaner than GW150914's (illustrative)",
      all(10 < X[D] < 50 for D in COUNTS) and X[2] > X[3] > X[4] > X[6],
      "; ".join(f"D={D}: x{X[D]:.0f}, ringdown SNR ~{RING_SNR*X[D]:.0f}" for D in COUNTS) + f"; today's tone spread {sf:.0f} Hz")

# S5 cross-check with ligo-check's stacking estimate (~20x tighter alpha to tell 2 from 3)
check("S5 same order as ligo-check's stacking route (about 20 times tighter)",
      10 < X[3] < 40, f"one loud event, D=3: x{X[3]:.0f}; ligo-check stacking: ~x20")

# S6 chance survival: a count survives a GR event by luck only if the tone lands within +-0.125 of a line
p = 2 * TOL
check("S6 each clean event leaves a wrong count alive by luck 1 time in 4; three events 1 in 64",
      abs(p - 0.25) < 1e-12 and abs(p**3 - 1/64) < 1e-12, f"one event {p:.2f}, three events {p**3:.4f}")

res["X_needed"] = X
res["ringdown_snr_needed"] = {D: RING_SNR * X[D] for D in COUNTS}
json.dump(res, open("results.json", "w"), indent=1)
print(f"{sum(v['pass'] for k, v in res.items() if isinstance(v, dict) and 'pass' in v)} of 6 pass")
