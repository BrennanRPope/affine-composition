"""4.4.29.11.2 Colour in 3D: does the cell grain give the quark's odd strand three fixed places?

Checks K1-K5. Run through tools/run_checks.py. Pure numpy, about a minute.
Three straight strands of the held crowd (4.4.29.10/11: two coils, lam 8 and 1/4, shared link turn, cell h = 0.5):
two full strands (1, 1) with the odd strand (0, 1) between them, run along a grid axis (001), a face diagonal (110)
or a body diagonal (111) of a cubic grid of cells. With fields constant along the strands the 3D grid reduces exactly
to a flat grid of columns (grain.py). For each direction we relax the row starting at two angles: where the grid's
turn symmetry puts the row's best and worst orientations. scan.py has the full 12-angle scan and other cell sizes.
"""
import json
import grain

results, passed = {}, []
def check(name, ok, detail):
    passed.append(bool(ok)); results[name] = {"pass": bool(ok), **detail}
    print(f"{'PASS' if ok else 'FAIL'} {name}  {json.dumps(detail)}")

E = {}
for k, angs in (("001", (0.0, 45.0)), ("110", (0.0, 45.0)), ("111", (0.0, 30.0))):
    G = grain.Grid(k)
    for a in angs:
        r = grain.run(k, a, 4000, G)[0]; E[(k, a)] = r["energy"]; results[f"run {k}@{a}"] = {"energy": r["energy"], "end_angle": r["angle"]}
best = {"001": min(E[("001", 0.0)], E[("001", 45.0)]), "110": min(E[("110", 0.0)], E[("110", 45.0)]), "111": min(E[("111", 0.0)], E[("111", 30.0)])}
pin001 = E[("001", 0.0)] - E[("001", 45.0)]
pin111 = E[("111", 0.0)] - E[("111", 30.0)]

check("K1 strands are cheapest run along a grid axis (axis < face diagonal < body diagonal, per unit length)",
      best["001"] < best["110"] < best["111"], {k: round(v, 5) for k, v in best.items()})
check("K2 on the axis grid the row prefers 45 degrees to the axes: two orientations (45 and 135), not three",
      pin001 > 1e-3, {"E(0) - E(45)": round(pin001, 5)})
check("K3 on the body-diagonal grid the row's best orientations are 30, 90, 150 degrees: three",
      pin111 > 0, {"E(0) - E(30)": float(f"{pin111:.2e}")})
check("K4 but the diagonal grid's pin is under a hundredth of the axis grid's",
      pin111 < pin001 / 100, {"ratio": float(f"{pin111 / pin001:.2e}")})
check("K5 and running along the diagonal costs over a thousand times that pin, so the three places are never chosen",
      best["111"] - best["001"] > 1000 * pin111, {"extra cost per unit length": round(best["111"] - best["001"], 5), "pin": float(f"{pin111:.2e}")})
json.dump(results, open("results.json", "w"), indent=1)
print(f"{sum(passed)} of {len(passed)} checks pass")
