"""DRAFT checks: does order-averaging say when histories stop adding? (Nov 28, 2026)
Each history can leave a record in its surroundings. Two histories interfere in proportion to the overlap of their records.
The overlap of many records multiplies, which is the law at k = -1; full decoherence is the law's -1/k point."""
import json, itertools, math
import numpy as np
import sympy as sp

R = {}; out = []
def report(name, ok, msg, **extra):
    R[name] = {"pass": bool(ok), "detail": msg, **extra}
    out.append(f"{name}: {'PASS' if ok else 'FAIL'}  {msg}")

def env_state(g):
    """two record states e1, e2 with <e1|e2> = g (complex, |g| <= 1)"""
    e1 = np.array([1, 0], complex)
    e2 = np.array([g, np.sqrt(max(0.0, 1 - abs(g)**2))], complex)
    return e1, e2

# D1 two paths, record overlap g: odds = |a|^2 + |b|^2 + 2 Re(a b* g). g = 1 amplitudes add, g = 0 odds add
a, b = 0.6*np.exp(0.3j), 0.5*np.exp(-1.1j)
ok1 = True; vis = []
for g in [1, 0.7*np.exp(0.4j), 0.3, 0]:
    e1, e2 = env_state(g)
    psi = np.kron([1, 0], a*e1) + np.kron([1, 0], b*e2)   # both paths end at the same screen point; record differs
    odds = np.linalg.norm(psi)**2
    ok1 &= abs(odds - (abs(a)**2 + abs(b)**2 + 2*np.real(a*np.conj(b)*np.conj(g)))) < 1e-12
amp_add = abs(a + b)**2; odds_add = abs(a)**2 + abs(b)**2
e1, e2 = env_state(1); ok1 &= abs(np.linalg.norm(a*e1 + b*e2)**2 - amp_add) < 1e-12
e1, e2 = env_state(0); ok1 &= abs(np.linalg.norm(a*e1 + b*e2)**2 - odds_add) < 1e-12
report("D1", ok1, "two paths whose records overlap by g: odds = |a|^2 + |b|^2 + 2 Re(a b* g). At g = 1 (no record) amplitudes add; "
       "at g = 0 (perfect record) odds add, the law at k = 0. The fringe visibility is |g|")

# D2 the overlap of many records multiplies: g = prod(1 - x_j) = 1 + k*(x1 o x2 o ...) at k = -1.
# Full decoherence (g = 0) is A = 1 = -1/k, and it is absorbing: (-1/k) o x = -1/k
k = sp.symbols('k'); xs = sp.symbols('x1:5')
law = lambda p, q: p + q + k*p*q
A = xs[0]
for x in xs[1:]: A = law(A, x)
lift = sp.expand((1 + k*A).subs(k, -1)); prodg = sp.expand(sp.prod([1 - x for x in xs]))
y = sp.symbols('y')
absorb = sp.simplify(law(-1/k, y) + 1/k)
one_perfect = sp.simplify((1 + k*A).subs(k, -1).subs(xs[2], 1))
ok2 = sp.simplify(lift - prodg) == 0 and absorb == 0 and one_perfect == 0
report("D2", ok2, "overlap of four records = (1-x1)(1-x2)(1-x3)(1-x4) = 1 + k*(x1 o x2 o x3 o x4) at k = -1, x_j = overlap lost to "
       "record j. Full decoherence g = 0 is the law's -1/k point; one perfect record (x = 1, a step onto -1/k) erases the "
       "interference by itself, and no later step brings it back: (-1/k) o y = -1/k. Same erasing as the arrow of time")

# D3 many weak records: g = cos(eps)^N -> exp(-N eps^2 / 2). The record's lift decays like the master equation with a real exponent
rows = []
ok3 = True
for N in [10, 100, 1000, 10000]:
    eps = 0.5/np.sqrt(N)  # fixed total N*eps^2 = 0.25
    gN = np.cos(eps)**N
    Alaw = 0.0
    for _ in range(N): Alaw = Alaw + (1 - np.cos(eps)) - Alaw*(1 - np.cos(eps))   # law at k = -1
    rows.append((N, gN, 1 - Alaw, np.exp(-N*eps**2/2)))
    ok3 &= abs(gN - (1 - Alaw)) < 1e-12
ok3 &= abs(rows[-1][1] - rows[-1][3]) < 1e-5 and abs(rows[0][1] - rows[0][3]) > abs(rows[-1][1] - rows[-1][3])
# never exactly zero after finitely many weak records
ok3 &= all(r[1] > 0 for r in rows)
report("D3", ok3, "many weak records (N of them, each eps = 0.5/sqrt(N)): g = cos(eps)^N, built by the law at k = -1, tends to "
       f"exp(-N eps^2/2) = {np.exp(-0.125):.4f} (N = 10000: {rows[-1][1]:.6f}). This is 1 + kA = exp(-Gamma t), the master "
       "equation's form with a real exponent: decoherence runs on the non-turning side, approaching -1/k without reaching it",
       table=[list(map(float, r)) for r in rows])

# D4 the two orders of two anticommuting flips (P5 of ../4_4_2_1__adding): order not recorded -> they cancel; order recorded -> they don't
sx = np.array([[0, 1], [1, 0]], complex); sz = np.array([[1, 0], [0, -1]], complex)
psi0 = np.array([1, 0], complex)
AB, BA = sx @ sz @ psi0, sz @ sx @ psi0
d4 = []
for g in np.linspace(0, 1, 6):
    e1, e2 = env_state(g)
    state = (np.kron(AB, e1) + np.kron(BA, e2))/2
    d4.append((float(g), float(np.linalg.norm(state)**2)))
ok4 = all(abs(p - (1 - g)/2) < 1e-12 for g, p in d4)
report("D4", ok4, "both flips happen, order unknown. If no record of the order exists (g = 1) the two orders cancel completely "
       "(odds 0: P5's averaging, AB + BA = 0 at 90 deg). If the order is recorded (g = 0) the odds are 1/2, the plain average of "
       "the two orders' odds. In between, odds = (1 - g)/2. So order-averaging cancels only while the order is unrecorded",
       table=d4)

# D5 N steps on two axes (as ../4_4_2_1__adding P3), each step's kick recorded with overlap g: interference between histories fades as g^d
sx_, sz_ = sx, sz; I2 = np.eye(2)
N5 = 8; dt5 = 0.25
kicks = [-1j*dt5*(sx_ if j % 2 == 0 else sz_) for j in range(N5)]
vecs = []
for mask in range(2**N5):
    M = I2.copy()
    for j in range(N5):
        if mask >> j & 1: M = kicks[j] @ M
    vecs.append(M @ psi0)
V = np.array(vecs)                       # 256 x 2
# odds of one outcome (finding the system back in |0>); summed over all outcomes the cross terms cancel, since the lift is
# proportional to a rotation
c0 = V[:, 0]
G = np.outer(c0.conj(), c0)              # <h'|0><0|h>
masks = np.arange(2**N5)
ham = np.array([[bin(i ^ j).count("1") for j in masks] for i in masks])
diag = np.real(np.trace(G))
Gall = V.conj() @ V.T; tot_all = np.real(np.sum(Gall)); diag_all = np.real(np.trace(Gall))
fr = []
for g in [1, 0.75, 0.5, 0.25, 0.1, 0]:
    tot = np.real(np.sum(G*(g**ham if g > 0 else (ham == 0))))
    fr.append((g, float((tot - diag)/diag)))
mono = all(abs(fr[i][1]) >= abs(fr[i+1][1]) - 1e-12 for i in range(len(fr)-1))
ok5 = abs(fr[-1][1]) < 1e-12 and abs(fr[0][1]) > 0.1 and mono and abs(tot_all - diag_all) < 1e-12
report("D5", ok5, f"8 steps on two axes, 256 histories; each step leaves a record with overlap g, so two histories interfere with "
       f"weight g^(number of steps where they differ). Interference share of the odds: g = 1: {fr[0][1]:+.3f}, g = 0.5: {fr[2][1]:+.3f}, "
       f"g = 0: {fr[-1][1]:+.0e} (odds of ending back in |0>). With full records the odds of the histories just add. "
       "Summed over every outcome the cross terms cancel at any g, so records move odds between outcomes but leave the total unchanged", table=fr)

npass = sum(v["pass"] for v in R.values()); ntot = len(R)
out.append(f"\n{npass} of {ntot} pass")
print("\n".join(out))
open("checks_output.txt", "w").write("\n".join(out) + "\n")
json.dump(R, open("results.json", "w"), indent=1, default=str)
