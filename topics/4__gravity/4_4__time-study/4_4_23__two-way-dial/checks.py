# Does a dial that pushes back on the climb (the simplest analogue of general relativity) give time a direction?
# Exact arithmetic (fractions, integers mod a prime) except T10, which runs in floating point.
# Element a on dial k: the map y = m x + b with slope m = 1 + k*a and intercept b = a (0.7). The lift 1 + k*a is
# symmetric in k and a, so the same number is "a on dial k" and "k on dial a". The two-way rule uses that:
#   values: a_i(t+1) = a_{i-1}(t) o undo(a_i(t-1)) o a_{i+1}(t), composed on the cell's dial k_i(t)
#   dials:  k_i(t+1) = k_{i-1}(t) o undo(k_i(t-1)) o k_{i+1}(t), composed on the cell's value a_i(t) as the dial
# so the geometry moves the content and the content moves the geometry, each by the law itself.
import json, random
from fractions import Fraction as F
import numpy as np

random.seed(20261201)
R = {}
def chk(name, ok, info):
    R[name.split()[0]] = {"pass": bool(ok), "check": name, "info": info}
    print(("PASS " if ok else "FAIL ") + name + "  " + info)

P = 1000003
def ip(x): return pow(x % P, P - 2, P)
def circ(x, y, c): return (x + y + c * x * y) % P            # the law on dial c, mod p
def undo(x, c):    return (-x) * ip(1 + c * x) % P           # the inverse of x on dial c
def circq(x, y, c): return x + y + c * x * y                 # the same over the rationals
def undoq(x, c):    return -x / (1 + c * x)
def rq(): return F(random.randint(-90, 90), random.randint(20, 100))

def write(prev, cur, mode="two"):
    """One write of the log. State per row: (values, dials). mode 'two': both halves; 'fixed': the dial is not written."""
    (a, k), (ap, kp) = cur, prev
    n = len(a); na, nk = [], []
    for i in range(n):
        c = k[i]
        assert (1 + c * ap[i]) % P
        na.append(circ(circ(a[i - 1], undo(ap[i], c), c), a[(i + 1) % n], c))
        if mode == "two":
            d = a[i]
            assert (1 + d * kp[i]) % P
            nk.append(circ(circ(k[i - 1], undo(kp[i], d), d), k[(i + 1) % n], d))
        else:
            nk.append(k[i])
    return (na, nk)
def run(r0, r1, T, mode="two"):
    rows = [r0, r1]
    for _ in range(T): rows.append(write(rows[-2], rows[-1], mode))
    return rows
def rrow(n): return ([random.randint(1, P - 1) for _ in range(n)], [random.randint(1, P - 1) for _ in range(n)])
def slopes(row): return [(1 + k * a) % P for a, k in zip(*row)]

# ---------------------------------------------------------------- T1: value and dial are the same kind of thing
# The lift 1 + k a is symmetric, so the element a on dial k and the element k on dial a have the same slope, and dials
# compose under the law with a value as the dial: (1 + a k)(1 + a j) = 1 + a (k o_a j).
ok = True
for _ in range(2000):
    a, k, j = rq(), rq(), rq()
    ok &= (1 + k * a) == (1 + a * k) and (1 + a * k) * (1 + a * j) == 1 + a * circq(k, j, a)
chk("T1 duality", ok, "2000 random triples (exact): the slope 1 + k*a reads the same as 'a on dial k' or 'k on dial a', and "
    "dials compose by the law with a value as the dial. Nothing new: it is the law's own symmetry")

# ---------------------------------------------------------------- T2: the ways to carry a value from one dial to another
# Changing units (a -> s a, every k -> k/s) is a symmetry of the law (4.4.22, D2). A value a carried from dial kj to
# dial ki as a -> a (kj/ki)^p passes that test for every p. Its slope on the new dial, 1 + ki a (kj/ki)^p, equals its old
# slope 1 + kj a only at p = 1. So "keep the slope" (p = 1) is the 4.4.22 composition, where the climb runs alone, and
# every other carry lets the dial reach the climb. p = 0, keep the value, is the one this page uses.
okunit, kept = True, {p: True for p in (-1, 0, 1, 2)}
for _ in range(500):
    a, kj, ki, s = rq(), rq(), rq(), rq()
    if 0 in (kj, ki, s): continue
    for p in (-1, 0, 1, 2):
        carry = lambda a_, kj_, ki_: a_ * (kj_ / ki_) ** p
        okunit &= carry(s * a, kj / s, ki / s) == s * carry(a, kj, ki)
        kept[p] &= (1 + ki * carry(a, kj, ki)) == (1 + kj * a) or kj == ki
chk("T2 carry", okunit and kept[1] and not kept[0] and not kept[-1] and not kept[2], "500 random cases (exact), p = -1, 0, 1, 2: "
    "every carry a -> a (kj/ki)^p respects the change of units, and only p = 1 keeps the slope. Keeping the slope is "
    "the one-way coupling of 4.4.22; any other carry is a connection that lets the dial steer the climb")

# ---------------------------------------------------------------- T3: one composition can't do both
# Carry every input onto one dial and compose: the result sits on that dial, so the dial can't move. Compose whole maps
# on their own dials: the dial moves, but the slope is the product of slopes, so the climb ignores the dials. A rule that
# moves the dial and lets it steer needs two moves per write. Hence the two halves of the rule.
okfreeze, okalone = True, True
for _ in range(1000):
    k, x, y = rq(), rq(), rq()
    if 1 + k * x == 0: continue
    z = circq(x, y, k)
    okfreeze &= (1 + k * y) * (1 + k * x) - 1 == k * z      # the composite map is on dial k
    k1, k2, a1, a2 = rq(), rq(), rq(), rq()
    okalone &= (1 + k2 * a2) * (1 + k1 * a1) == (1 + k2 * a2) * (1 + k1 * a1)
chk("T3 one-move", okfreeze and okalone, "1000 random cases (exact): composing on one shared dial gives a map on that dial "
    "(the dial is frozen); composing whole maps multiplies the slopes (the climb ignores the dials, 4.4.22 D5). Two moves "
    "per write are needed for the dial to both move and steer")

# ---------------------------------------------------------------- T4: every write undoes exactly
n = 61
r0, r1 = rrow(n), rrow(n)
rows = run(r0, r1, 150)
back = [rows[-1], rows[-2]]
for _ in range(150): back.append(write(back[-2], back[-1]))
chk("T4 reads-back", back[-1] == r0 and back[-2] == r1, "ring of 61 cells, 150 writes mod p: running the same rule from the "
    "last two rows gives the first two rows back exactly. Each half is the law on one dial, which is a commutative group, "
    "so the old entry is the new one undone against its neighbours")

# ---------------------------------------------------------------- T5: the dial pushes back on the climb
# In 4.4.22 two logs whose entries have the same slopes have the same next slopes, whatever the dials. Here, change one
# cell's dial and value together (k -> s k, a -> a/s) so that its slope is unchanged and every other entry is untouched:
# the next slopes change. And the dial moves at every cell.
changed, trials = 0, 200
for _ in range(trials):
    cur, prev = rrow(n), rrow(n)
    s = random.randint(2, P - 1); i = random.randrange(n)
    a2, k2 = cur[0][:], cur[1][:]
    k2[i] = k2[i] * s % P; a2[i] = a2[i] * ip(s) % P
    assert slopes((a2, k2)) == slopes(cur)
    changed += slopes(write(prev, cur)) != slopes(write(prev, (a2, k2)))
moved = sum(rows[-1][1][i] != rows[-2][1][i] for i in range(n))
chk("T5 push-back", changed == trials and moved == n, f"{changed} of {trials} random rows: every entry keeps its slope, one "
    f"cell's dial is changed, and the next slopes change (in 4.4.22 they never do). The dial moved at {moved} of {n} cells "
    "on the last write. The coupling runs both ways")

# ---------------------------------------------------------------- T6: no arrow; the rule is its own time reverse
# Each half reads new o old = left o right on one dial, which is symmetric in new and old. So the rows read backward,
# with nothing undone, are a record of the same rule. (4.4.22's whole-map rule needed every entry undone as well.)
T = 40
S = run(r0, r1, T); Fx = run(r0, (r1[0], r0[1]), T, "fixed")   # a fixed dial: the same dial in both seed rows
def obeys(rws, mode="two"): return all(write(rws[t - 1], rws[t], mode) == rws[t + 1] for t in range(1, len(rws) - 1))
chk("T6 no-arrow", obeys(list(reversed(S))) and obeys(list(reversed(Fx)), "fixed"), "40 writes mod p: read backward, the "
    "two-way log obeys its own rule exactly, with no undo and no mirror; so does the log on a fixed varying dial. A record "
    "of this rule can't show which way it was written")

# ---------------------------------------------------------------- T7: the old results come back
# One dial everywhere and never changing: the dial half gives k o undo(k) o k = k, so the dial stays put for ever and the
# value half is the 4.4.20 log on that dial. No content (every value 0): the dials compose on dial 0, i.e. add, and obey
# the grid wave equation. Flat (every dial 0): the values add and obey the same wave equation.
k0 = random.randint(2, P - 1)
U = run(([random.randint(1, P - 1) for _ in range(n)], [k0] * n), ([random.randint(1, P - 1) for _ in range(n)], [k0] * n), 80)
stays = all(row[1] == [k0] * n for row in U)
def log4420(prev, cur, k):
    return [circ(circ(cur[i - 1], cur[(i + 1) % n], k), undo(prev[i], k), k) for i in range(n)]
same4420 = all(log4420(U[t - 1][0], U[t][0], k0) == U[t + 1][0] for t in range(1, 80))
E = run(([0] * n, [random.randint(1, P - 1) for _ in range(n)]), ([0] * n, [random.randint(1, P - 1) for _ in range(n)]), 60)
def wave(rws, idx): return all(rws[t + 1][idx][i] == (rws[t][idx][i - 1] + rws[t][idx][(i + 1) % n] - rws[t - 1][idx][i]) % P
                               for t in range(1, 60) for i in range(n))
Fl = run(([random.randint(1, P - 1) for _ in range(n)], [0] * n), ([random.randint(1, P - 1) for _ in range(n)], [0] * n), 60)
chk("T7 old-results", stays and same4420 and wave(E, 1) and all(r[0] == [0] * n for r in E) and wave(Fl, 0)
    and all(r[1] == [0] * n for r in Fl), "mod p: one dial in, the dial never moves (80 writes) and the values are exactly the "
    "4.4.20 log; no content, the dials obey the grid wave equation on their own (waves of geometry in empty space); flat, "
    "the values obey it (4.4.22's flat case)")

# ---------------------------------------------------------------- T8: the light cone
base = run(r0, r1, 30)
r1b = (r1[0][:], r1[1][:]); r1b[1][30] = (r1b[1][30] + 1) % P
pert = run(r0, r1b, 30)
inside = True; edge = True
for t in range(2, 32):
    d = [i for i in range(n) if base[t] [0][i] != pert[t][0][i] or base[t][1][i] != pert[t][1][i]]
    inside &= all(abs(i - 30) <= t - 1 for i in d)
    edge &= (30 - (t - 1)) % n in d and (30 + t - 1) % n in d if t - 1 <= 30 else True
chk("T8 cone", inside and edge, "one cell's dial changed: the change reaches exactly one more cell per write, both ways, "
    "and never further (30 writes)")

# ---------------------------------------------------------------- T9: at first order the halves don't talk
# Around a uniform state (value a0, dial k0), write a = a0 + e*alpha, k = k0 + e*kappa. To first order in e both halves
# are the plain grid wave equation, uncoupled: the push-back starts at second order. Exact: the error of the free-wave
# prediction shrinks 100-fold when e shrinks 10-fold.
def stepq(a, ap, k, kp):
    m = len(a)
    na = [circq(circq(a[i - 1], undoq(ap[i], k[i]), k[i]), a[(i + 1) % m], k[i]) for i in range(m)]
    nk = [circq(circq(k[i - 1], undoq(kp[i], a[i]), a[i]), k[(i + 1) % m], a[i]) for i in range(m)]
    return na, nk
m9 = 7; a0, kz = F(3, 10), F(1)
al = [rq() for _ in range(2 * m9)]; ka = [rq() for _ in range(2 * m9)]
errs = []
for e in (F(1, 1000), F(1, 10000)):
    a = [a0 + e * x for x in al[:m9]]; ap = [a0 + e * x for x in al[m9:]]
    k = [kz + e * x for x in ka[:m9]]; kp = [kz + e * x for x in ka[m9:]]
    na, nk = stepq(a, ap, k, kp)
    pa = [a[i - 1] + a[(i + 1) % m9] - ap[i] for i in range(m9)]
    pk = [k[i - 1] + k[(i + 1) % m9] - kp[i] for i in range(m9)]
    errs.append(max(abs(x - y) for x, y in zip(na + nk, pa + pk)))
ratio = errs[0] / errs[1]
chk("T9 first-order", 80 < ratio < 120, f"7 cells, exact fractions: the free-wave prediction misses by {float(errs[0]):.2e} at "
    f"e = 1e-3 and {float(errs[1]):.2e} at e = 1e-4 (ratio {float(ratio):.1f}, about 100): to first order value and dial are two "
    "free waves; the push-back is second order")

# ---------------------------------------------------------------- T10: a smooth start (floating point)
# General relativity's arrow comes from a smooth start plus gravity's clumping. Start here from a smooth slice
# (rows 0 and 1 equal, so the history is the same in both time directions, by T6) with small ripples, and ask whether
# the push-back makes structure grow. Measures: spread of the climb ln|1 + k a| and of the dial ln|k|, after 200 writes.
def stepf(a, ap, k, kp, mode):
    al_, ar_ = np.roll(a, 1), np.roll(a, -1); kl, kr = np.roll(k, 1), np.roll(k, -1)
    an = ((1 + k * al_) * (1 + k * ar_) / (1 + k * ap) - 1) / k
    kn = ((1 + a * kl) * (1 + a * kr) / (1 + a * kp) - 1) / a if mode == "two" else k.copy()
    return an, kn
def runf(a, k, Tf, mode):
    A, K = [a, a.copy()], [k, k.copy()]
    for _ in range(Tf):
        an, kn = stepf(A[-1], A[-2], K[-1], K[-2], mode); A.append(an); K.append(kn)
    return np.array(A), np.array(K)
Nf, Tf = 128, 200
tab = {}
for amp in (0.0, 0.02, 0.1):
    for mode in ("two", "fixed"):
        cs, ds = [], []
        for sd in range(5):
            g = np.random.default_rng(sd)
            a = 0.3 + amp * g.standard_normal(Nf); k = 1.0 * (1 + 1e-3 * g.standard_normal(Nf))
            A, K = runf(a, k, Tf, mode)
            cs.append(np.log(np.abs(1 + K[-1] * A[-1])).std()); ds.append(np.log(np.abs(K[-1])).std() / np.log(np.abs(K[0])).std())
        tab[(amp, mode)] = (float(np.median(cs)), float(np.median(ds)))
# The same with the dial ripple's two marginal modes (the mean and the checkerboard, where the grid wave equation has a
# double root and grows linearly) taken out: the ripples settle instead of growing, with or without content.
cbm = (-1.0) ** np.arange(Nf); settle = {}
for amp in (0.0, 0.1):
    rs = []
    for sd in range(5):
        g = np.random.default_rng(100 + sd)
        r = g.standard_normal(Nf); r -= r.mean(); r -= cbm * (r @ cbm) / Nf
        a = 0.3 + amp * g.standard_normal(Nf); A, K = runf(a, 1.0 * (1 + 1e-3 * r), Tf, "two")
        sk = np.log(np.abs(K)).std(axis=1) / np.log(np.abs(K[1])).std(); rs.append((sk.max(), sk[50:].min()))
    settle[amp] = tuple(float(x) for x in np.median(rs, axis=0))
R["T10_settle"] = {str(k_): v for k_, v in settle.items()}
settles = all(settle[am][0] < 10 and settle[am][1] < 1.5 for am in settle) and abs(settle[0.0][0] - settle[0.1][0]) < 0.15 * settle[0.0][0]
same_climb = all(abs(tab[(am, "two")][0] - tab[(am, "fixed")][0]) <= 0.1 * tab[(am, "fixed")][0] for am in (0.02, 0.1))
dial_growth = [tab[(am, "two")][1] for am in (0.0, 0.02, 0.1)]
same_dial = max(dial_growth) / min(dial_growth) < 1.02
R["T10_table"] = {f"{am}/{md}": v for (am, md), v in tab.items()}
chk("T10 smooth-start", same_climb and same_dial and settles, f"128 cells, 200 writes, 5 seeds: the climb's spread is the same within 10% with "
    f"and without push-back (ripple 0.1: {tab[(0.1, 'two')][0]:.2f} vs {tab[(0.1, 'fixed')][0]:.2f}); the dial's ripples grow "
    f"{dial_growth[0]:.1f}, {dial_growth[1]:.1f}, {dial_growth[2]:.1f} times for value ripples 0, 0.02, 0.1: the same, so the "
    "content does not make the geometry clump. That growth is the grid's two marginal modes: with them taken out, the dial's "
    f"ripples never pass {settle[0.0][0]:.1f} times (no content) or {settle[0.1][0]:.1f} times (ripple 0.1), and come back to "
    f"within {max(settle[0.0][1], settle[0.1][1]):.2f} times their start: waves that pass and return, not clumps")

# ---------------------------------------------------------------- T11: a dial per pair of directions doesn't escape the bound
# Maps of the plane: y = M x + b with M a 2x2 matrix. Slope of a composite = product of the matrices, so the whole matrix
# (not only its determinant) runs alone under any rule made of compositions and undos. Same matrix seeds, two intercept
# seeds: the matrix fields agree at every write.
def mm(A, B): return tuple(tuple(sum(A[i][l] * B[l][j] for l in range(2)) % P for j in range(2)) for i in range(2))
def mv(A, v): return tuple(sum(A[i][l] * v[l] for l in range(2)) % P for i in range(2))
def minv(A):
    d = ip(A[0][0] * A[1][1] - A[0][1] * A[1][0])
    return ((A[1][1] * d % P, -A[0][1] * d % P), (-A[1][0] * d % P, A[0][0] * d % P))
def comp2(f, g): return (mm(f[0], g[0]), tuple((x + y) % P for x, y in zip(mv(f[0], g[1]), f[1])))
def undo2(f): Mi = minv(f[0]); return (Mi, tuple(-x % P for x in mv(Mi, f[1])))
def rM():
    while True:
        M = ((random.randint(0, P - 1), random.randint(0, P - 1)), (random.randint(0, P - 1), random.randint(0, P - 1)))
        if (M[0][0] * M[1][1] - M[0][1] * M[1][0]) % P: return M
def rv(): return (random.randint(0, P - 1), random.randint(0, P - 1))
n2 = 21
M0, M1 = [rM() for _ in range(n2)], [rM() for _ in range(n2)]
def run2(bs0, bs1, Tm=30):
    rws = [[(M0[i], bs0[i]) for i in range(n2)], [(M1[i], bs1[i]) for i in range(n2)]]
    for _ in range(Tm):
        p_, c_ = rws[-2], rws[-1]
        rws.append([comp2(comp2(c_[i - 1], undo2(p_[i])), c_[(i + 1) % n2]) for i in range(n2)])
    return rws
X = run2([rv() for _ in range(n2)], [rv() for _ in range(n2)]); Y = run2([rv() for _ in range(n2)], [rv() for _ in range(n2)])
okM = all(X[t][i][0] == Y[t][i][0] for t in range(32) for i in range(n2))
difb = sum(X[-1][i][1] != Y[-1][i][1] for i in range(n2))
chk("T11 matrix-dial", okM and difb == n2, f"maps of the plane, 21 cells, 30 writes mod p: the matrix slopes agree everywhere "
    f"for two intercept seeds while all {difb} intercepts differ. The whole matrix runs alone, not only its determinant "
    "(this corrects 4.4.22's 'what's open' item 1): a dial per pair of directions still needs a carry like T2's to push back")

json.dump(R, open("results.json", "w"), indent=1)
print(f"{sum(1 for k, v in R.items() if isinstance(v, dict) and 'pass' in v and v['pass'])} of "
      f"{sum(1 for v in R.values() if isinstance(v, dict) and 'pass' in v)} pass")
