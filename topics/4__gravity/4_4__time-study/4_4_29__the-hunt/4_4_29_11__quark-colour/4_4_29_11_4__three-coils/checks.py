"""4.4.29.11.4 Three coils: can three quarks cancel?

Checks T0-T7. Run through tools/run_checks.py. Pure numpy, about three minutes.
Three equal coils (cost (lam/8)(|psi|^2 - 1)^2, lam = 1 for each) share one link turn on the flat grid that straight
strands along a grid axis reduce to (4.4.29.11.2); energies are per unit length of strand. A quark of colour r, g or b
winds one coil once; an antiquark winds it back. Nothing is held: strands move freely and the frozen edge of the box
(a disk of radius R) fixes each bunch's total winding, read back on a loop near the edge (tri.py).
"""
import json, math
import numpy as np, tri
from tri import R_, G_, B_, bar, tri3, config, zeros

results, passed = {}, []
def check(name, ok, detail):
    passed.append(bool(ok)); results[name] = {"pass": bool(ok), **detail}
    print(f"{'PASS' if ok else 'FAIL'} {name}  {json.dumps(detail)}")
row = lambda cs, d=3.0: [(c, (d * (i - (len(cs) - 1) / 2), 0.0)) for i, c in enumerate(cs)]
BUNCH = {"quark": [(R_, (0.0, 0.0))], "rgb": list(zip((R_, G_, B_), tri3(4.0))), "rrr": list(zip((R_, R_, R_), tri3(4.0))),
         "rg": row((R_, G_)), "r rbar": row((R_, bar(R_))), "r gbar": row((R_, bar(G_)))}
E = {(k, R): config(R, v, hold=False) for R in (12, 18) for k, v in BUNCH.items()}
L = math.log(18 / 12)
rate = {k: (E[(k, 18)][0] - E[(k, 12)][0]) / L for k in BUNCH}
kept = all(E[(k, R)][1] == tuple(map(sum, zip(*[n for n, _ in BUNCH[k]]))) for k in BUNCH for R in (12, 18))

check("T0 every bunch kept its total winding (read on a loop near the box's edge)", kept, {})
check("T1 a quark carries a third of a turn of the shared field, two quarks two thirds, one of each colour a whole turn",
      abs(E[("quark", 18)][2] - 1 / 3) < 0.01 and abs(E[("rg", 18)][2] - 2 / 3) < 0.01 and abs(E[("rgb", 18)][2] - 1) < 0.01,
      {k: round(E[(k, 18)][2], 4) for k in ("quark", "rg", "rgb")})
check("T2 a quark alone costs more in every bigger box, growing with the log of its size toward 2 pi/3 per unit log",
      1.6 < rate["quark"] < 2 * math.pi / 3, {"rate": round(rate["quark"], 4), "2pi/3": round(2 * math.pi / 3, 4)})
E27 = config(27, BUNCH["rgb"], hold=False)
r27 = (E27[0] - E[("rgb", 18)][0]) / math.log(27 / 18)
check("T3 one quark of each colour costs the same in a bigger box: the three cancel (boxes 18 and 27; in box 12 it is still settling)",
      abs(r27) < 0.1, {"R12": round(E[("rgb", 12)][0], 4), "R18": round(E[("rgb", 18)][0], 4), "R27": round(E27[0], 4), "rate 18-27": round(r27, 4)})
check("T4 two quarks of different colours grow like one antiquark (about a quark's rate): r + g acts as anti-b",
      0.85 < rate["rg"] / rate["quark"] < 1.15, {"ratio": round(rate["rg"] / rate["quark"], 3)})
E27q, E27r = config(27, BUNCH["quark"], hold=False), config(27, BUNCH["rrr"], hold=False)
q27, r27r = (E27q[0] - E[("quark", 18)][0]) / math.log(27 / 18), (E27r[0] - E[("rrr", 18)][0]) / math.log(27 / 18)
check("T5 three quarks of one colour don't cancel: from box 18 to 27 they grow over six times faster than one (nine is the far limit)",
      r27r > 6 * q27, {"ratio 18-27": round(r27r / q27, 3), "ratio 12-18 (reds still pressed on the edge)": round(rate["rrr"] / rate["quark"], 3)})
check("T6 a quark with its own antiquark cancels; with another colour's antiquark it doesn't (about three times a quark's rate)",
      E[("r rbar", 18)][0] < 0.3 and 2.4 < rate["r gbar"] / rate["quark"] < 3.3,
      {"r rbar R18": round(E[("r rbar", 18)][0], 4), "r gbar ratio": round(rate["r gbar"] / rate["quark"], 3)})
moves = {}
for k in ("rgb", "rrr"):
    G, psi, ph = config(14, BUNCH[k], 3000, hold=False, out=True)
    moves[k] = [z for a in range(3) for z in zeros(G, psi, a)]
spread = lambda pts: max(math.hypot(p[0] - q[0], p[1] - q[1]) for p in pts for q in pts)
check("T7 let go from 4 apart, red, green and blue pull together into one place; three reds push out past radius 8",
      len(moves["rgb"]) == 3 and spread(moves["rgb"]) < 1.0 and min(math.hypot(*p) for p in moves["rrr"]) > 8,
      {"rgb spread": round(spread(moves["rgb"]), 3), "rrr places": [[round(v, 1) for v in p] for p in moves["rrr"]]})
print(f"{sum(passed)} of {len(passed)} checks pass")
json.dump(results, open("results.json", "w"), indent=1)
