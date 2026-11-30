# Is the universe an append-only log? The parts of the hypothesis the law itself can check.
# Exact arithmetic (fractions) throughout, so "nothing is lost" is tested exactly, not to rounding.
# Element a on dial k is the map y = m x + b with slope m = 1 + k*a and intercept b = a.
import json, math, random
from fractions import Fraction as F

random.seed(20261130)
R = {}
def chk(name, ok, info):
    R[name] = {"pass": bool(ok), "info": info}
    print(("PASS " if ok else "FAIL ") + name + "  " + info)

def step(a, k, x):            # one law step: y = (1 + k a) x + a
    return (1 + k * a) * x + a
def comp(a, b, k):            # the law: a o_k b = a + b + k a b
    return a + b + k * a * b
def inv(a, k):                # the undo element: a o_k inv(a) = 0
    return -a / (1 + k * a)
def rnd_elem(k):              # a random rational element away from the wall a = -1/k
    while True:
        a = F(random.randint(-900, 900), random.randint(200, 1000))
        if 1 + k * a != 0 and abs(1 + k * a) > F(1, 10):
            return a

# L1: a log of law steps loses nothing. Write 300 steps forward, undo them, and the start comes back exactly.
ok1, worst = True, None
for k in (F(0), F(1), F(-1), F(3, 7)):
    log = [rnd_elem(k) for _ in range(300)]
    x0 = F(random.randint(-50, 50), 17)
    x = x0
    for a in log:
        x = step(a, k, x)
    for a in reversed(log):
        x = step(inv(a, k), k, x)
    ok1 &= (x == x0)
chk("L1 a chain of 300 law steps, then their undo elements in reverse, returns the start exactly on dials k = 0, 1, -1, 3/7",
    ok1, "exact equality in fractions on all four dials")

# L2: folding the log into one element (a snapshot) gives the same state, wherever the fold is made.
k = F(1, 2)
log = [rnd_elem(k) for _ in range(60)]
x0 = F(3, 11)
x = x0
for a in log:
    x = step(a, k, x)
snap = F(0)
for a in log:
    snap = comp(a, snap, k)
cut_ok = True
for cut in (0, 17, 30, 59, 60):
    s1 = F(0)
    for a in log[:cut]:
        s1 = comp(a, s1, k)
    s2 = F(0)
    for a in log[cut:]:
        s2 = comp(a, s2, k)
    cut_ok &= (step(comp(s2, s1, k), k, x0) == x)
chk("L2 folding the whole log into one element (a snapshot) gives the same final state as replaying it, and a fold made at any point agrees",
    step(snap, k, x0) == x and cut_ok, "snapshot state = replayed state, folds at 0, 17, 30, 59, 60 agree")

# L3: the snapshot keeps the state but drops the path. Different logs fold to the same element.
k = F(1, 2)
a, b = F(1, 3), F(2, 5)
s = comp(a, b, k)
a2 = F(-1, 4)
b2 = (s - a2) / (1 + k * a2)        # solve a2 o b2 = s
reordered = comp(b, a, k)            # the 1-D law is commutative, so order is dropped too
chk("L3 a snapshot keeps the state but not the path: the logs [1/3, 2/5], [-1/4, b2] and the reordered [2/5, 1/3] fold to the same element",
    comp(a2, b2, k) == s and reordered == s and (a2, b2) != (a, b),
    f"all three fold to {s}; b2 = {b2}")

# L4: one carrier never scatters. A chain of law steps sends an interval to an interval and keeps (or flips) the order of
# every point inside it, so a blob stays one blob; its spread changes by the factor |M| and nothing more.
k = F(2, 3)
pts = sorted(F(random.randint(0, 10**6), 10**6) for _ in range(200))
log = [rnd_elem(k) for _ in range(40)]
M = F(1)
ys = pts[:]
for a in log:
    ys = [step(a, k, y) for y in ys]
    M *= (1 + k * a)
kept = ys == sorted(ys) or ys == sorted(ys, reverse=True)
width_ok = abs(ys[-1] - ys[0]) == abs(M) * (pts[-1] - pts[0])
chk("L4 one carrier never scatters: 40 law steps keep the order of 200 points in a blob (or flip it) and scale its width by exactly |M|",
    kept and width_ok, f"order kept, width x |M| exactly; log|M| = {math.log(abs(float(M))):.3f} (the whole entropy change)")

# The scattering demo: many carriers, each with its own law step, on a closed loop (a box of length 1).
# k = 0 here: each carrier's step is a shift by its own a_i (a velocity). Velocities come in +/- pairs from the same start,
# so the picture at time -t is exactly the picture at time +t.
N_START, BINS = 200, 20
starts = [F(random.randint(0, 999), 100000) for _ in range(N_START)]       # all inside [0, 0.01): one bin
# Steps with a large prime denominator: rational steps with a small denominator come back together (a Poincare recurrence;
# with denominator 1000, all 400 carriers line up on tenths at t = 100), which is itself a sign that nothing was erased.
vels = [F(random.randint(1, 999982), 999983) for _ in range(N_START)]
car = [(x, v) for x, v in zip(starts, vels)] + [(x, -v) for x, v in zip(starts, vels)]
def where(t):
    return [(x + t * v) % 1 for x, v in car]
def coarse(ps, bins=BINS):
    c = [0] * bins
    for p in ps:
        c[int(p * bins)] += 1
    n = len(ps)
    return -sum(q / n * math.log(q / n) for q in c if q)
S = {t: coarse(where(t)) for t in (0, 1, 2, 5, 10, 20, 50, 100)}
Smax = math.log(BINS)

# L5: entropy is the scattering itself. Coarse entropy climbs from 0 to near its maximum while every carrier stays distinct
# and the fine record (the exact list of positions and steps) is a bijection of the start.
t = 100
ps = where(t)
distinct = len(set(ps)) == len(ps)
chk("L5 entropy is the scattering: coarse entropy of 400 carriers rises from 0 to near its maximum ln 20, while all 400 stay distinct (nothing merges, nothing is erased)",
    S[0] == 0 and S[100] > 0.95 * Smax and distinct,
    f"S(0) = {abs(S[0]):.3f}, S(10) = {S[10]:.3f}, S(100) = {S[100]:.3f}, max {Smax:.3f}")

# L6: the record is all still there. Undo every step exactly and the clump comes back, so the coarse entropy drops to 0 again.
back = [((p - t * v) % 1) for p, (x, v) in zip(ps, car)]
chk("L6 the log is kept: undoing every carrier's step exactly at t = 100 returns all 400 to their exact starts, and the coarse entropy back to 0",
    back == [x for x, v in car] and coarse(back) == 0, "exact return (Loschmidt / spin-echo reversal)")

# L7: no arrow from the steps. The configuration at -t equals the one at +t, so entropy rises away from the clumped moment
# in both directions of time. The arrow needs the clumped start as an extra input (as on page 4.4.2.6).
sym = all(sorted(where(t)) == sorted(where(-t)) for t in (1, 7, 33, 100))
chk("L7 the steps carry no arrow: the configuration at time -t is exactly the one at +t, so entropy grows away from the clumped moment both ways",
    sym, "t = 1, 7, 33, 100: identical sets of positions")

# L8: reading back needs the index. Undo with each step known to only d decimal digits: the echo fails once t passes about
# (clump width)/(rounding error), so each extra digit of the record buys about ten times more time.
def echo_fidelity(t, d):
    hit = 0
    for x, v in car:
        p = (x + t * v) % 1
        vr = F(round(v * 10**d), 10**d)
        q = (p - t * vr) % 1
        err = min(abs(q - x), 1 - abs(q - x))
        hit += err < F(1, 100)
    return hit / len(car)
lose = {}
for d in (2, 3, 4):
    tt = 1
    while echo_fidelity(tt, d) > 0.5 and tt < 10**6:
        tt = max(tt + 1, int(tt * 1.1))
    lose[d] = tt
ratios = [lose[3] / lose[2], lose[4] / lose[3]]
chk("L8 reading back needs the full index: with steps rounded to d digits the echo is lost after a time that grows about tenfold per digit",
    all(6 <= r <= 16 for r in ratios) and echo_fidelity(1, 2) == 1,
    f"echo lost (fidelity < 1/2) near t = {lose[2]}, {lose[3]}, {lose[4]} for d = 2, 3, 4; ratios {ratios[0]:.1f}, {ratios[1]:.1f}")

# L9: an index for a slice reads that slice back. Knowing the exact steps of a quarter of the carriers undoes that quarter
# alone: its coarse entropy returns to 0 while the rest stay scattered.
t = 100
ps = where(t)
sl = list(range(0, len(car), 4))
slice_back = [((ps[i] - t * car[i][1]) % 1) for i in sl]
rest = [ps[i] for i in range(len(car)) if i % 4]
chk("L9 an index for a slice reads that slice back: undoing the known steps of 100 carriers returns their clump (entropy 0) while the other 300 stay scattered",
    coarse(slice_back) == 0 and coarse(rest) > 0.9 * Smax, f"slice S = {abs(coarse(slice_back)):.3f}, rest S = {coarse(rest):.3f}")

# L10: a view is a law element. In the view y = x - v t (the k = 0 element -v t), carriers that share the step v sit still,
# so a scattered crowd shows an ordered group as soon as the view matches that group's step.
grp_v = F(377, 1000)
grp = [(F(random.randint(0, 999), 100000), grp_v) for _ in range(50)]
crowd = car + grp
def coarse_view(t, view_shift):
    return coarse([((x + t * v) + view_shift) % 1 for x, v in grp])
lab = coarse([((x + t * v)) % 1 for x, v in crowd])
in_view = coarse_view(100, -100 * grp_v)
chk("L10 a view is a law element: in the view y = x - v t (the k = 0 element -v t) the 50 carriers sharing step v read as one clump (entropy 0) inside a crowd at near-maximum entropy",
    in_view == 0 and lab > 0.9 * Smax, f"crowd S in the lab view = {lab:.3f}; the group in its own view S = {abs(in_view):.3f}")

# ---------------- Many event streams: regular ones and chaotic ones (L11 to L15) ----------------
# The law one level up: matrices. Element A on dial k is the move v -> (I + kA) v; composing elements is
# A o B = A + B + k A B, which is the matrix product (I + kA)(I + kB) = I + k(A o B).
# Two streams on the torus (the unit square with its edges glued), both law elements at k = 1:
#   shear  S = I + A_s, A_s = [[0,1],[0,0]]: (x, y) -> (x + y, y), a regular stream
#   cat    C = I + A_c, A_c = [[1,1],[1,0]]: (x, y) -> (2x + y, x + y), Arnold's cat map, a chaotic stream
def mmul(P, Q):
    return [[P[0][0]*Q[0][0] + P[0][1]*Q[1][0], P[0][0]*Q[0][1] + P[0][1]*Q[1][1]],
            [P[1][0]*Q[0][0] + P[1][1]*Q[1][0], P[1][0]*Q[0][1] + P[1][1]*Q[1][1]]]
def madd(P, Q): return [[P[i][j] + Q[i][j] for j in range(2)] for i in range(2)]
I2 = [[1, 0], [0, 1]]
def mcomp(A, B, k):  # the law on matrices
    AB = mmul(A, B)
    return [[A[i][j] + B[i][j] + k * AB[i][j] for j in range(2)] for i in range(2)]
A_s, A_c = [[0, 1], [0, 0]], [[1, 1], [1, 0]]
S_, C_ = madd(I2, A_s), madd(I2, A_c)
C_inv = [[1, -1], [-1, 2]]
def act(M, v): return ((M[0][0]*v[0] + M[0][1]*v[1]) % 1, (M[1][0]*v[0] + M[1][1]*v[1]) % 1)
def tdist(u, v):
    return max(min(abs(u[i] - v[i]) % 1, 1 - abs(u[i] - v[i]) % 1) for i in range(2))

# L11: both streams are law elements, undoable on the torus (determinant 1, integer entries), so they keep the log.
okc = True
rng_pts = [(F(random.randint(0, 2**60), 2**60), F(random.randint(0, 2**60), 2**60)) for _ in range(20)]
for v0 in rng_pts:
    v = v0
    for _ in range(50): v = act(C_, v)
    for _ in range(50): v = act(C_inv, v)
    okc &= (v == v0)
law_ok = all(madd(I2, mcomp(X, Y, 1)) == mmul(madd(I2, X), madd(I2, Y)) for X in (A_s, A_c) for Y in (A_s, A_c))
chk("L11 the shear and Arnold's cat map are law elements at k = 1 on matrices (I + A), compose by the law, have determinant 1 and undo exactly on the torus",
    law_ok and okc and mmul(C_, C_inv) == I2, "matrix law = matrix product; 20 points x 50 cat steps forward and back return exactly")

# Replay cost: start a reader with the true start known to d binary digits, and find when their replay first leaves the
# true stream's coarse cell (distance > 1/20). Exact arithmetic; the true start has 200 random binary digits.
def trunc(v, d): return tuple(F(math.floor(c * 2**d), 2**d) for c in v)
def lose_cat(v0, d, M):
    u, w, t = v0, trunc(v0, d), 0
    while tdist(u, w) <= F(1, 20):
        u, w, t = act(M, u), act(M, w), t + 1
    return t
def lose_shear(v0, d):  # the shear's t-step snapshot is [[1, t], [0, 1]], so jump straight to time t
    u0, w0 = v0, trunc(v0, d)
    def off(t):
        St = [[1, t], [0, 1]]
        return tdist(act(St, u0), act(St, w0)) > F(1, 20)
    lo, hi = 0, 1
    while not off(hi): lo, hi = hi, hi * 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if off(mid): hi = mid
        else: lo = mid
    return hi
starts = [(F(random.randint(0, 2**200), 2**200), F(random.randint(0, 2**200), 2**200)) for _ in range(12)]
ds = list(range(8, 41, 4))
cat_t = [sum(lose_cat(v, d, C_) for v in starts) / len(starts) for d in ds]
cat_back = [sum(lose_cat(v, d, C_inv) for v in starts) / len(starts) for d in ds]
shear_t = [sum(lose_shear(v, d) for v in starts) / len(starts) for d in ds]
def slope(xs, ys):
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
lam = math.log((3 + math.sqrt(5)) / 2)              # the cat map's Lyapunov exponent = its Kolmogorov-Sinai entropy (Pesin)
bits_per_step = 1 / slope(ds, cat_t)                 # digits of the start the reader needs per step replayed
shear_doubling = slope(ds, [math.log2(t) for t in shear_t])

# L12: a chaotic stream costs a fixed number of start digits per step replayed, and that rate is its KS entropy.
chk("L12 replaying a chaotic stream (the cat map) costs a fixed number of start digits per step, its Kolmogorov-Sinai entropy: about 1.39 bits per step",
    abs(bits_per_step - lam / math.log(2)) < 0.15,
    f"measured {bits_per_step:.2f} bits per step; KS entropy ln(phi^2)/ln 2 = {lam / math.log(2):.3f}")

# L13: a regular stream costs only about one extra digit each time the replay length doubles.
chk("L13 replaying a regular stream (the shear) costs one more start digit each time the replay length doubles: digits grow like log2 t, not like t",
    abs(shear_doubling - 1) < 0.1, f"log2 of the replay length grows {shear_doubling:.2f} per digit; lengths {int(shear_t[0])} to {int(shear_t[-1])} for d = 8 to 40")

# L14: the snapshot always exists (associativity), but for the chaotic stream it is as big as the replay it saves.
def mpow(M, t):  # square and multiply, counting law compositions
    R_, P, n = I2, M, 0
    while t:
        if t & 1: R_, n = mmul(R_, P), n + 1
        t >>= 1
        if t: P, n = mmul(P, P), n + 1
    return R_, n
T = 1000
Ct, nc = mpow(C_, T); St, ns = mpow(S_, T)
cbits = max(abs(e) for row in Ct for e in row).bit_length()
sbits = max(abs(e) for row in St for e in row).bit_length()
chk("L14 1000 steps fold into one snapshot in about 15 law compositions for either stream, but the cat map's snapshot needs about 1.39 bits per step folded while the shear's needs about log2 1000",
    nc <= 2 * math.log2(T) + 2 and ns <= 2 * math.log2(T) + 2 and abs(cbits / T - lam / math.log(2)) < 0.01 and sbits == T.bit_length() and St == [[1, T], [0, 1]],
    f"compositions {nc} and {ns}; snapshot entries {cbits} bits (cat) vs {sbits} bits (shear)")

# L15: no arrow from depth on its own either: replaying the chaotic stream backward costs exactly what forward does.
chk("L15 replay cost is the same toward the past as toward the future (the cat map's undo is chaotic at the same rate), so depth too grows away from a simple start in both directions",
    abs(1 / slope(ds, cat_back) - bits_per_step) < 0.15,
    f"backward {1 / slope(ds, cat_back):.2f} bits per step vs forward {bits_per_step:.2f}")

DEPTH = {"d": ds, "cat_lose_t": cat_t, "cat_back_lose_t": cat_back, "shear_lose_t": shear_t,
         "cat_bits_per_step": bits_per_step, "KS_bits": lam / math.log(2), "snapshot_bits_T1000": {"cat": cbits, "shear": sbits}}

out = {"depth": DEPTH, "coarse_entropy": {str(t): S[t] for t in S}, "S_max": Smax, "echo_lost_at": lose,
       "checks": R}
json.dump(out, open("results.json", "w"), indent=1, default=str)
npass = sum(v["pass"] for v in R.values())
print(f"{npass} of {len(R)} pass")
