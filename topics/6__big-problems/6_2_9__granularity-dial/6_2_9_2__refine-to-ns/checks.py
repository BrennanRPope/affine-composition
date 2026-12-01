"""6.2.9.2 checks: does the graphics fluid close on Navier-Stokes smoothly as its grid gets finer? Reads
runs_results.json (from runs.py); one small live check. Each check well under a second."""
import json, sys, time
import numpy as np

t = time.time()
R = json.load(open("runs_results.json"))
G = np.array(R["grids"])
res = []


def check(name, ok, detail=""):
    res.append(bool(ok))
    print(("PASS" if ok else "FAIL"), name, f" [{detail}]" if detail else "")


def series(nu, T, key="gap"):
    return np.array([r[key] for r in R["gaps"] if r["nu"] == nu and r["T"] == T])


def slopes(y, grids):
    """Local convergence rate: how fast the gap falls as the grid spacing h = 2 pi / n shrinks (1 = halving h halves it)."""
    return np.diff(np.log(y)) / np.diff(np.log(np.asarray(grids, float)))


cases = [(nu, T) for nu in R["nus"] for T in R["times"]]
gaps = {c: series(*c) for c in cases}
sl = {c: -slopes(gaps[c], G) for c in cases}
check("G1 the gap to Navier-Stokes shrinks at every refinement, at both viscosities and all four times, from 17 to 47% "
      "at 32² (t >= 4) to 0.2 to 4% at 768²", all(np.all(np.diff(g) < 0) for g in gaps.values())
      and min(gaps[c][0] for c in cases if c[1] >= 4) > 0.17 and max(g[-1] for g in gaps.values()) < 0.042,
      f"at 768²: {min(g[-1] for g in gaps.values()):.3f} to {max(g[-1] for g in gaps.values()):.3f}")
jump = max(np.max(np.abs(np.diff(s))) for s in sl.values())
check("G2 no kink: the convergence rate changes by under 0.2 from one refinement to the next, everywhere", jump < 0.2,
      f"largest change {jump:.2f}")
first, last = [s[0] for s in sl.values()], [s[-1] for s in sl.values()]
check("G3 no floor: the rate climbs from 0.56 to 0.83 at the coarsest step to 0.84 to 0.98 at the finest, toward "
      "first order (each halving of h halves the gap)", 0.5 < min(first) and max(first) < 0.85
      and 0.83 < min(last) and max(last) < 1.0, f"coarsest {min(first):.2f} to {max(first):.2f}; finest "
      f"{min(last):.2f} to {max(last):.2f}")
k = R["k99"]
check("G4 the climb comes later where the smallest swirls are smaller: at t = 8 the thinner fluid (smallest swirl at "
      "wavenumber 28, not 16) is still at rate 0.84 on the finest step, the thicker one at 0.93",
      sl[(0.0005, 8.0)][-1] < sl[(0.002, 8.0)][-1] - 0.05 and k["0.0005"]["8.0"] > k["0.002"]["8.0"],
      f"rates {sl[(0.0005, 8.0)][-1]:.2f} and {sl[(0.002, 8.0)][-1]:.2f}; k99 {k['0.0005']['8.0']:.0f} and "
      f"{k['0.002']['8.0']:.0f}")
de = {c: 1 - series(*c, "energy") for c in cases}
es = [-slopes(de[c], G)[-1] for c in cases]
check("G5 the graphics fluid always loses energy, the loss shrinks at every refinement, and at the finest step it "
      "falls like h^0.87 to h^0.98: an added viscosity going to zero in proportion to h",
      all(np.all(d > 0) and np.all(np.diff(d) < 0) for d in de.values()) and 0.85 < min(es) and max(es) < 1.0,
      f"finest-step rates {min(es):.2f} to {max(es):.2f}")
b1 = np.array([r["back"] for r in R["back"] if r["T"] == 1.0])
b4 = np.array([r["back"] for r in R["back"] if r["T"] == 4.0])
s1, s4 = -slopes(b1, G[:-1]), -slopes(b4, G[:-1])
check("B1 out and back with no viscosity for t = 1 (before the sheets roll up): the miss shrinks smoothly to 0.3% at "
      "512², its rate climbing to about first order", np.all(np.diff(b1) < 0) and b1[-1] < 0.004 and s1[-1] > 0.9,
      f"{b1[0]:.3f} -> {b1[-1]:.4f}; rates {s1[0]:.2f} -> {s1[-1]:.2f}")
check("B2 out and back for t = 4 (after roll-up, with no viscosity to set a smallest swirl): still smooth and still "
      "shrinking at the last step, but slowly, rate 0.3 to 0.5, so 5% is left at 512²",
      np.all(np.diff(b4) < 0) and 0.25 < s4.min() and s4.max() < 0.55 and 0.04 < b4[-1] < 0.06,
      f"{b4[0]:.3f} -> {b4[-1]:.3f}; rates {s4.min():.2f} to {s4.max():.2f}")
from refine import resample
x = np.arange(64) * 2 * np.pi / 64
X, Y = np.meshgrid(x, x)
f = np.sin(3 * X) * np.cos(5 * Y) + 0.3 * np.cos(7 * X + 2 * Y)
y = np.arange(48) * 2 * np.pi / 48
X2, Y2 = np.meshgrid(y, y)
g = np.sin(3 * X2) * np.cos(5 * Y2) + 0.3 * np.cos(7 * X2 + 2 * Y2)
check("L1 live: reading the fine reference on a coarser grid is exact for a band-limited field",
      np.abs(resample(f, 48) - g).max() < 1e-12, f"{np.abs(resample(f, 48) - g).max():.1e}")
print(f"{sum(res)} of {len(res)} pass  ({time.time() - t:.2f} s)")
if __name__ == "__main__":
    sys.exit(0 if all(res) else 1)
