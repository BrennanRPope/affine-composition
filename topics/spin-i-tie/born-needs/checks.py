# DRAFT checks: what does the Born square (odds = |amp|^q with q = 2) actually need?
# Round 20 of spin-i-tie. numpy only. Run: python3 -I checks.py > checks_output.txt
import json, numpy as np
rng = np.random.default_rng(20)
qs = [1.0, 1.5, 2.0, 3.0, 4.0]
R = {}; passed = 0; total = 0
def report(name, ok, msg):
    global passed, total
    total += 1; passed += bool(ok)
    print(f"{name}: {'PASS' if ok else 'FAIL'}  {msg}")
X = np.array([[0, 1], [1, 0]], complex); Z = np.array([[1, 0], [0, -1]], complex); I2 = np.eye(2)

def worst_drift(make_U, q, n=400, real=False):
    w = 0.0
    for _ in range(n):
        v = rng.normal(size=2) + (0 if real else 1j*rng.normal(size=2))
        v = v/np.sum(abs(v)**q)**(1/q)
        w = max(w, abs(np.sum(abs(make_U() @ v)**q) - 1))
    return w

def only_q2(d):
    return d[2.0] < 1e-12 and all(d[q] > 1e-2 for q in qs if q != 2.0)

# N1 one axis that doesn't mix the readings (Z alone, phases only): every q is kept (baseline, as born B2)
d1 = {q: worst_drift(lambda: np.cos(t := rng.uniform(0, np.pi))*I2 - 1j*np.sin(t)*Z, q) for q in qs}
R["N1_diag_axis"] = {str(q): v for q, v in d1.items()}
report("N1", all(v < 1e-12 for v in d1.values()), "one axis that only turns phases keeps every q (max drift "
       f"{max(d1.values()):.1e})")

# N2 the law's own complex step on ONE flip, (1-x) I + x X with x = (1 - e^{it})/2 (round 14, k = -2).
# One axis, no second flip, no order question: only q = 2 is kept.
def law_step():
    t = rng.uniform(0, 2*np.pi); x = (1 - np.exp(1j*t))/2
    return (1 - x)*I2 + x*X
d2 = {q: worst_drift(law_step, q) for q in qs}
R["N2_law_one_flip"] = {str(q): v for q, v in d2.items()}
report("N2", only_q2(d2), "the law's single complex XOR step already forces q = 2 (drift "
       + ", ".join(f"q={q:g}: {v:.1e}" for q, v in d2.items()) + ")")

# N3 two axes at any tilt, not only 90 deg. Turns about Z then about n = cos(a) Z + sin(a) X.
tilts = np.radians([10, 30, 60, 90])
d3 = {}
for a in tilts:
    N = np.cos(a)*Z + np.sin(a)*X
    def U(N=N):
        s, t = rng.uniform(0, np.pi, 2)
        return (np.cos(s)*I2 - 1j*np.sin(s)*N) @ (np.cos(t)*I2 - 1j*np.sin(t)*Z)
    d3[f"{np.degrees(a):.0f}"] = {q: worst_drift(U, q) for q in qs}
R["N3_tilted_pairs"] = {k: {str(q): v for q, v in dd.items()} for k, dd in d3.items()}
anticomm = {k: float(np.linalg.norm(Z @ (np.cos(np.radians(float(k)))*Z + np.sin(np.radians(float(k)))*X)
            + (np.cos(np.radians(float(k)))*Z + np.sin(np.radians(float(k)))*X) @ Z)) for k in d3}
R["N3_anticommutator_norm"] = anticomm
report("N3", all(only_q2(dd) for dd in d3.values()) and all(anticomm[k] > 0.1 for k in ["10", "30", "60"]),
       "pairs at 10, 30, 60 deg (which don't anticommute) force q = 2 just as 90 deg does")

# N4 no i at all: real rotations [[c, -s], [s, c]] on real amplitudes force q = 2 too
def real_rot():
    p = rng.uniform(0, 2*np.pi); return np.array([[np.cos(p), -np.sin(p)], [np.sin(p), np.cos(p)]], complex)
d4 = {q: worst_drift(real_rot, q, real=True) for q in qs}
R["N4_real_rotation"] = {str(q): v for q, v in d4.items()}
report("N4", only_q2(d4), "real rotations with no i force q = 2 as well (drift "
       + ", ".join(f"q={q:g}: {v:.1e}" for q, v in d4.items()) + ")")

# N5 for q != 2 the only turns that keep total odds are 'no mix' and 'full swap' (Aaronson 2004).
# Real rotation by phi on a fixed grid of states: drift is zero only at phi = 0, 90, 180 deg.
phis = np.radians(np.arange(0, 181, 1))
grid = [np.array([np.cos(b), np.sin(b)]) for b in np.linspace(0, np.pi, 37)]
curve = {}
for q in [1.0, 3.0, 4.0]:
    c = []
    for p in phis:
        Rm = np.array([[np.cos(p), -np.sin(p)], [np.sin(p), np.cos(p)]])
        c.append(max(abs(np.sum(abs(Rm @ (g/np.sum(abs(g)**q)**(1/q)))**q) - 1) for g in grid))
    curve[str(q)] = c
zeros = {k: [int(np.degrees(phis[i]).round()) for i, v in enumerate(c) if v < 1e-9] for k, c in curve.items()}
R["N5_zero_angles_deg"] = zeros; R["N5_curve_deg"] = list(np.degrees(phis).round().astype(int).tolist()); R["N5_curve"] = curve
report("N5", all(z == [0, 90, 180] for z in zeros.values()),
       f"for q = 1, 3, 4 the only kept turns are none, a full swap, or back (zero drift at {zeros['1.0']} deg)")

print(f"\n{passed} of {total} pass")
R["passed"] = passed; R["total"] = total
json.dump(R, open("results.json", "w"), indent=1)
