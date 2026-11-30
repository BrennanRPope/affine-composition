# DRAFT checks, round 21 of spin-i-tie: does the law's own step pick the odds power?
# Step on one flip: M(x) = (1 - x) I + x X. Real x in [0, 1] is the law composing coins (k = -2 XOR);
# complex x = (e^{it} - 1)/k is round 14's complex step. numpy only. Run: python3 -I checks.py > checks_output.txt
import json, numpy as np
rng = np.random.default_rng(21)
R = {}; passed = 0; total = 0
def report(name, ok, msg):
    global passed, total
    total += 1; passed += bool(ok)
    print(f"{name}: {'PASS' if ok else 'FAIL'}  {msg}")
I2 = np.eye(2); X = np.array([[0, 1], [1, 0]], complex)
M = lambda x: (1 - x)*I2 + x*X
def unit(q, kind):
    v = rng.uniform(0, 1, 2) if kind == "prob" else rng.normal(size=2) + 1j*rng.normal(size=2)
    return v/np.sum(abs(v)**q)**(1/q)
def drift(xs, q, kind, n=300):
    w = 0.0
    for _ in range(n):
        x = xs(); v = unit(q, kind)
        w = max(w, abs(np.sum(abs(M(x) @ v)**q) - 1))
    return w
qs = [1.0, 1.5, 2.0, 3.0, 4.0]

# S1 real coin step (law at k = -2 composing a coin with a flip of chance x): on probability vectors only q = 1 is kept
d1 = {q: drift(lambda: rng.uniform(0, 1), q, "prob") for q in qs}
R["S1_real_step_prob"] = {str(q): v for q, v in d1.items()}
report("S1", d1[1.0] < 1e-12 and all(d1[q] > 1e-2 for q in qs if q != 1.0),
       "real coin step keeps plain odds (q = 1) and nothing else (drift " + ", ".join(f"q={q:g}: {v:.1e}" for q, v in d1.items()) + ")")

# S2 complex step at k = -2 on complex amplitudes: only q = 2 is kept (round 20, N2)
cstep = lambda k: (lambda: (np.exp(1j*rng.uniform(0, 2*np.pi)) - 1)/k)
d2 = {q: drift(cstep(-2.0), q, "amp") for q in qs}
R["S2_complex_step_amp"] = {str(q): v for q, v in d2.items()}
report("S2", d2[2.0] < 1e-12 and all(d2[q] > 1e-2 for q in qs if q != 2.0),
       "complex step at k = -2 keeps the square (q = 2) and nothing else")

# S3 map over dial k and power q for the complex step: a total is kept only at (k = -2, q = 2)
ks = np.round(np.concatenate([np.linspace(-4, -0.5, 15), np.linspace(0.5, 2, 4)]), 3)
qg = np.round(np.linspace(0.5, 4, 15), 3)
grid = np.array([[drift(cstep(k), q, "amp", n=150) for q in qg] for k in ks])
R["S3_k"] = ks.tolist(); R["S3_q"] = qg.tolist(); R["S3_drift"] = grid.tolist()
i, j = np.unravel_index(np.argmin(grid), grid.shape)
others = np.delete(grid.ravel(), np.ravel_multi_index((i, j), grid.shape))
report("S3", np.isclose(ks[i], -2) and np.isclose(qg[j], 2) and grid[i, j] < 1e-12 and others.min() > 1e-3,
       f"over {grid.size} (k, q) cells only (k = {ks[i]:g}, q = {qg[j]:g}) keeps total odds; next best drifts {others.min():.1e}")

# S4 at q = 2 the drift vs k is zero only at k = -2: the dial and the Born power pin each other
kk = np.linspace(-4, -0.5, 141)
d4 = [drift(cstep(k), 2.0, "amp", n=80) for k in kk]
R["S4_k"] = kk.tolist(); R["S4_drift_q2"] = d4
zero_k = [float(k) for k, d in zip(kk, d4) if d < 1e-12]
report("S4", zero_k == [-2.0], f"with q = 2 the step keeps total odds only at k = {zero_k}")

# S5 bend the step from real to complex: x_s(t) = 1/2 - (cos t + i s sin t)/2. s = 0 is the coin diameter,
# s = 1 the complex circle. Only the two ends keep a total: s = 0 keeps q = 1, s = 1 keeps q = 2.
ss = np.linspace(0, 1, 41)
bend = lambda s: (lambda: 0.5 - (np.cos(t := rng.uniform(0, 2*np.pi)) + 1j*s*np.sin(t))/2)
q1 = [drift(bend(s), 1.0, "prob", n=200) for s in ss]
q2 = [drift(bend(s), 2.0, "amp", n=200) for s in ss]
R["S5_s"] = ss.tolist(); R["S5_q1_prob"] = q1; R["S5_q2_amp"] = q2
kept1 = [float(s) for s, d in zip(ss, q1) if d < 1e-12]; kept2 = [float(s) for s, d in zip(ss, q2) if d < 1e-12]
report("S5", kept1 == [0.0] and kept2 == [1.0],
       f"bending the step: plain odds kept only at s = {kept1}, the square only at s = {kept2}; nothing in between")

print(f"\n{passed} of {total} pass")
R["passed"] = passed; R["total"] = total
json.dump(R, open("results.json", "w"), indent=1)
