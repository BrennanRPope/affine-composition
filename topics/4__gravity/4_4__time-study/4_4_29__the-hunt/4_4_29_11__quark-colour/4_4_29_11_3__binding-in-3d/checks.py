"""4.4.29.11.3 Binding in 3D: what holds a held quark together?

Checks B1-B6. Run through tools/run_checks.py. Pure numpy, about two minutes.
Straight strands of the held crowd (4.4.29.10/11: two coils, lam 8 and 1/4, one shared link turn, cell h = 0.5) run
along a grid axis, the cheapest direction (4.4.29.11.2), so the 3D grid reduces exactly to a flat square grid of
columns and energies are per unit length of strand. Each strand is held at its cell and the four around it
(binding.py), so strands can't slide off or unwind; the windings are read back round each strand after relaxing.
The box is a disk of radius R with a frozen edge. scan.py has the full runs (more box sizes and distances).
"""
import json, math
import binding as B
from grain import Grid

results, passed = {}, []
def check(name, ok, detail):
    passed.append(bool(ok)); results[name] = {"pass": bool(ok), **detail}
    print(f"{'PASS' if ok else 'FAIL'} {name}  {json.dumps(detail)}")
odd, anti, full = (0, 1), (0, -1), (1, 1)
held = []
def E(R, strands):
    e, w = B.config(Grid("001", R), strands, B.STEPS)
    want = [n for n, _ in strands]; held.append(w == want); return e

lone_full = {R: E(R, [(full, (0.0, 0.0))]) for R in (12, 18)}
lone_odd = {R: E(R, [(odd, (0.0, 0.0))]) for R in (12, 18)}
three = {R: E(R, [(odd, (-1.5, 0.0)), (odd, (0.0, 0.0)), (odd, (1.5, 0.0))]) for R in (12, 18)}
qq = {(R, d): E(R, [(odd, (-d / 2, 0.0)), (anti, (d / 2, 0.0))]) for R, d in ((16, 3), (16, 6), (24, 6))}
pull = {d: E(24, [(full, (-1.0, 0.0)), (full, (1.0, 0.0)), (odd, (0.0, d))]) for d in (1, 4, 8, 12)}
fpull = {d: E(16, [(full, (-1.0, 0.0)), (full, (1.0, 0.0)), (full, (0.0, d))]) for d in (1, 4, 8)}
L = math.log(18 / 12)
s_odd = (lone_odd[18] - lone_odd[12]) / L; s_three = (three[18] - three[12]) / L

check("B0 every strand kept its windings while relaxing (none slid off or unwound)", all(held), {"runs": len(held)})
check("B1 a lone full strand costs a fixed amount: the same in a bigger box",
      abs(lone_full[18] - lone_full[12]) < 1e-3, {"R12": round(lone_full[12], 5), "R18": round(lone_full[18], 5)})
check("B2 a lone odd strand (a quark alone) costs more in every bigger box, growing with the log of its size, toward pi/2 per unit log",
      1.2 < s_odd < math.pi / 2, {"R12": round(lone_odd[12], 5), "R18": round(lone_odd[18], 5), "slope per log": round(s_odd, 4), "pi/2": round(math.pi / 2, 4)})
check("B3 three odd strands together grow much faster than one (toward 9 times): three quarks don't cancel",
      s_three > 6 * s_odd, {"slope per log": round(s_three, 4), "ratio to one": round(s_three / s_odd, 3)})
check("B4 a quark and an antiquark cost a fixed amount whatever the box, and more the further apart they are",
      abs(qq[(16, 6)] - qq[(24, 6)]) < 0.1 and qq[(16, 6)] > qq[(16, 3)] + 0.4,
      {"d6 R16": round(qq[(16, 6)], 4), "d6 R24": round(qq[(24, 6)], 4), "d3 R16": round(qq[(16, 3)], 4)})
check("B5 inside a held quark the odd strand is held only close in: its cost rises at first, then levels off (no string)",
      pull[4] - pull[1] > 0.4 and abs(pull[12] - pull[8]) < 0.1,
      {"E(4)-E(1)": round(pull[4] - pull[1], 4), "E(12)-E(8)": round(pull[12] - pull[8], 4)})
check("B6 a third full strand settles a few cells from the pair and can be pulled free at a small fixed cost",
      fpull[4] < fpull[1] and fpull[8] - fpull[4] < 0.3, {"E(1)": round(fpull[1], 4), "E(4)": round(fpull[4], 4), "E(8)": round(fpull[8], 4)})
print(f"{sum(passed)} of {len(passed)} checks pass")
json.dump(results, open("results.json", "w"), indent=1)
