"""DRAFT checks: does the law force odds = |amplitude|^2 (the Born rule)? (Nov 28, 2026)
Try odds = |amplitude|^q for any power q and see which q the law's own pieces allow."""
import json
import numpy as np

R = {}; out = []
def report(name, ok, msg):
    R[name] = {"pass": bool(ok), "detail": msg}
    out.append(f"{name}: {'PASS' if ok else 'FAIL'}  {msg}")
rng = np.random.default_rng(11)
qs = [1.0, 1.5, 2.0, 3.0, 4.0]

# B1 sequences: the law multiplies lifts, so odds of independent steps multiply for EVERY q. Not enough to pick q.
L1, L2 = rng.normal(size=2) + 1j*rng.normal(size=2)
ok1 = all(np.isclose(abs(L1*L2)**q, abs(L1)**q*abs(L2)**q) for q in qs)
report("B1", ok1, "|L1 L2|^q = |L1|^q |L2|^q for every q: multiplying lifts in sequence doesn't choose the power")

# B2 one axis: real time only turns phases, so sum |a_i|^q stays the same for EVERY q. Still not enough.
a = rng.normal(size=4) + 1j*rng.normal(size=4)
ph = np.exp(-1j*rng.normal(size=4)*3.0)
ok2 = all(np.isclose(np.sum(abs(a)**q), np.sum(abs(ph*a)**q)) for q in qs)
report("B2", ok2, "one axis (phases only): total odds sum |a|^q are kept for every q, so one axis doesn't force the square")

# B3 two axes: the x turn mixes the readings (that, not the order, is what matters; see spin-i-tie/born-needs). Only q = 2 keeps total odds at 1
sx = np.array([[0, 1], [1, 0]], complex); sz = np.array([[1, 0], [0, -1]], complex)
def helix_step(th, ax):  # lift of a finite turn on one axis: cos + (-i) sin * flip  (= exp(-i th flip))
    return np.cos(th)*np.eye(2) - 1j*np.sin(th)*ax
drift = {}
for q in qs:
    worst = 0
    for _ in range(300):
        v = rng.normal(size=2) + 1j*rng.normal(size=2)
        v = v/np.sum(abs(v)**q)**(1/q)
        U = helix_step(rng.uniform(0, np.pi), sx) @ helix_step(rng.uniform(0, np.pi), sz)
        worst = max(worst, abs(np.sum(abs(U @ v)**q) - 1))
    drift[q] = worst
R["B3_worst_drift"] = {str(q): d for q, d in drift.items()}
ok3 = drift[2.0] < 1e-12 and all(drift[q] > 1e-2 for q in qs if q != 2.0)
report("B3", ok3, "two axes: after x-then-z helix turns, total odds stay 1 only for q = 2 (drift "
       + ", ".join(f"q={q:g}: {d:.1e}" for q, d in drift.items()) + ")")

# B4 the half turn: across a horizon the pair amplitude is the HALF-loop lift e^{-E beta/2}; the near side must be
# thermal, odds = FULL-loop lift e^{-E beta} (Boltzmann). That fixes q*(1/2) = 1, so q = 2
Es = np.array([0.5, 1.0, 2.0, 3.0]); beta = 1.3
amp = np.exp(-Es*beta/2)
fits = {q: np.max(abs(np.log(amp**q) - np.log(np.exp(-Es*beta)))) for q in qs}
ok4 = fits[2.0] < 1e-12 and all(fits[q] > 0.1 for q in qs if q != 2.0)
report("B4", ok4, "horizon: half-loop amplitude to the power q equals the full-loop Boltzmann weight only for q = 2 (log misfit "
       + ", ".join(f"q={q:g}: {f:.2f}" for q, f in fits.items()) + ")")

# B5 only q = 2 keeps interference to pairs (Sorkin): other powers give a three-path term
I3 = {}
for q in qs:
    worst = 0
    for _ in range(200):
        v = [rng.normal() + 1j*rng.normal() for _ in range(3)]
        P = lambda idx: abs(sum(v[i] for i in idx))**q
        t3 = P([0, 1, 2]) - P([0, 1]) - P([1, 2]) - P([0, 2]) + P([0]) + P([1]) + P([2])
        worst = max(worst, abs(t3))
    I3[q] = worst
R["B5_three_path"] = {str(q): d for q, d in I3.items()}
ok5 = I3[2.0] < 1e-12 and all(I3[q] > 1e-2 for q in qs if q not in (2.0,))
report("B5", ok5, "three-path term is zero only for q = 2 ("
       + ", ".join(f"q={q:g}: {d:.1e}" for q, d in I3.items()) + "); q = 1 and q = 3, 4 all break the pairs-only rule experiments see")

npass = sum(v["pass"] for v in R.values() if isinstance(v, dict) and "pass" in v)
ntot = sum(1 for v in R.values() if isinstance(v, dict) and "pass" in v)
out.append(f"\n{npass} of {ntot} pass")
print("\n".join(out))
open("checks_output.txt", "w").write("\n".join(out) + "\n")
json.dump(R, open("results.json", "w"), indent=1, default=str)
