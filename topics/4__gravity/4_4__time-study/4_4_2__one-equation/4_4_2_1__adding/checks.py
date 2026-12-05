"""DRAFT checks: does the law force amplitudes to add? (Nov 28, 2026)
The law's lift is 1 + k*a: 'nothing happens' plus 'the step happens'. Composing lifts expands into a sum over which
steps happened (a sum over histories), with a product along each one."""
import json, itertools, math
import numpy as np
import sympy as sp

R = {}; out = []
def report(name, ok, msg):
    R[name] = {"pass": bool(ok), "detail": msg}
    out.append(f"{name}: {'PASS' if ok else 'FAIL'}  {msg}")

# P1 composing lifts = adding over every subset of steps, multiplying inside each subset
k = sp.symbols('k'); a = sp.symbols('a1:5')
prod = sp.expand(sp.prod([1 + k*ai for ai in a]))
subs = sum(sp.prod([k*a[i] for i in S]) for r in range(5) for S in itertools.combinations(range(4), r))
law = lambda x, y: x + y + k*x*y
c3 = sp.expand(law(law(a[0], a[1]), a[2]))
c3_sub = sp.expand(sum(k**(len(S)-1)*sp.prod([a[i] for i in S]) for r in range(1, 4) for S in itertools.combinations(range(3), r)))
report("P1", sp.simplify(prod - subs) == 0 and sp.simplify(c3 - c3_sub) == 0,
       "(1+ka1)...(1+ka4) = sum over all 16 subsets of the product of k*a inside; a o b o c = sum over the 7 non-empty subsets "
       "of k^(n-1) x product. The law already adds alternatives and multiplies along each")

# P2 one axis, real time: N steps of -i E dt. Sum over 2^N histories grouped by number of kicks = the Dyson series
E, t, N = 1.0, 3.0, 14
dt = t/N; kick = -1j*E*dt
total = 0; mags = 0
for n in range(N+1):
    grp = math.comb(N, n)*kick**n
    total += grp; mags += abs(grp)
lift = (1 + kick)**N
dyson = sum((-1j*E*t)**n/math.factorial(n) for n in range(40))
ok2 = abs(total - lift) < 1e-12 and abs(dyson - np.exp(-1j*E*t)) < 1e-12 and mags > 5*abs(total)
R["P2"] = {**R.get("P2", {}), "sum_of_sizes": mags, "size_of_sum": abs(total)}
report("P2", ok2, f"one axis, k = i: the 2^{N} = {2**N} histories add to the composed lift exactly; their sizes add to {mags:.1f} but "
       f"the sum has size {abs(total):.3f}: they cancel (interference). As steps shrink this is the Dyson series sum (-iEt)^n/n! = e^(-iEt)")

# P3 two axes: kicks alternate between the x and z flips. Histories with the same number of kicks now differ by ORDER
sx = np.array([[0, 1], [1, 0]], complex); sz = np.array([[1, 0], [0, -1]], complex); I2 = np.eye(2)
N3 = 12; dt3 = 0.25
kicks = [-1j*dt3*(sx if j % 2 == 0 else sz) for j in range(N3)]
lift3 = I2.copy()
for K in kicks: lift3 = (I2 + K) @ lift3
hist_sum = np.zeros((2, 2), complex); within_loss = []
groups = {}
for mask in range(2**N3):
    M = I2.copy()
    for j in range(N3):
        if mask >> j & 1: M = kicks[j] @ M
    hist_sum += M
    n = bin(mask).count("1"); groups.setdefault(n, []).append(M)
for n, Ms in groups.items():
    if n >= 2:
        s_ = np.linalg.norm(sum(Ms)); m_ = sum(np.linalg.norm(Mi) for Mi in Ms)
        within_loss.append(1 - s_/m_)
# same for one axis: within a group every history is identical, so no loss
one = [np.linalg.norm(sum([np.linalg.matrix_power(-1j*dt3*sx, n)]*math.comb(N3, n))) /
       (math.comb(N3, n)*np.linalg.norm(np.linalg.matrix_power(-1j*dt3*sx, n))) for n in range(2, N3+1)]
ok3 = np.allclose(hist_sum, lift3, atol=1e-12) and max(within_loss) > 0.3 and np.allclose(one, 1)
R["P3_within_group_cancel_max"] = float(max(within_loss))
report("P3", ok3, f"two axes: the 4096 time-ordered histories still add to the composed lift exactly; histories with the same number "
       f"of kicks now cancel each other, by up to {100*max(within_loss):.0f}%, because they use different axes in different orders (one axis: 0%). "
       "The two-axis helix adds interference between orderings")

# P4 adding at the amplitude level, then squaring, gives interference between PAIRS only (Sorkin order 2: quantum)
rng = np.random.default_rng(5)
I3s = []
for _ in range(200):
    v = [rng.normal(size=2) + 1j*rng.normal(size=2) for _ in range(3)]
    P = lambda idx: np.linalg.norm(sum(v[i] for i in idx))**2
    I3 = P([0, 1, 2]) - P([0, 1]) - P([1, 2]) - P([0, 2]) + P([0]) + P([1]) + P([2])
    I2 = P([0, 1]) - P([0]) - P([1])
    I3s.append((abs(I3), abs(I2)))
I3max = max(x[0] for x in I3s); I2typ = np.median([x[1] for x in I3s])
# the law used directly on odds (k = 0.5) has a three-path term k^2 abc
kk = 0.5; pa, pb, pc = 0.2, 0.3, 0.1
mu = lambda ps: (np.prod([1 + kk*p for p in ps]) - 1)/kk
I3law = mu([pa, pb, pc]) - mu([pa, pb]) - mu([pb, pc]) - mu([pa, pc]) + pa + pb + pc
ok4 = I3max < 1e-12 and I2typ > 0.1 and abs(I3law - kk**2*pa*pb*pc) < 1e-15
report("P4", ok4, f"adding lifts then squaring: three-path term {I3max:.0e} (pair term typically {I2typ:.2f}), exactly quantum's "
       f"pairs-only rule. The law used on odds instead has three-path term k^2 abc = {I3law:.4f} (as in spin-i-tie/interference-law)")

# P5 order not known: averaging the two orders of the two-axis law gives plain adding exactly when the flips anticommute
A = sp.Matrix([[0, 1], [1, 0]]); B = sp.Matrix([[1, 0], [0, -1]])
lawM = lambda X, Y: X + Y + k*X*Y
avg = sp.simplify((lawM(A, B) + lawM(B, A))/2 - (A + B))
th = sp.symbols('theta', real=True)
Bth = sp.cos(th)*A + sp.sin(th)*B
avg_th = sp.simplify(((lawM(A, Bth) + lawM(Bth, A))/2 - (A + Bth)))
ok5 = avg == sp.zeros(2) and sp.simplify(avg_th - k*sp.cos(th)*sp.eye(2)) == sp.zeros(2)
report("P5", ok5, "averaging A o B and B o A gives A + B + k cos(angle): plain adding exactly at 90 deg, where the flips anticommute "
       "(matches spin-i-tie/matrix-operation R3)")

npass = sum(v["pass"] for v in R.values() if isinstance(v, dict) and "pass" in v)
ntot = sum(1 for v in R.values() if isinstance(v, dict) and "pass" in v)
out.append(f"\n{npass} of {ntot} pass")
print("\n".join(out))
open("checks_output.txt", "w").write("\n".join(out) + "\n")
json.dump(R, open("results.json", "w"), indent=1, default=str)
