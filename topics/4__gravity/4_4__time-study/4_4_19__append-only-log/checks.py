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

out = {"coarse_entropy": {str(t): S[t] for t in S}, "S_max": Smax, "echo_lost_at": lose,
       "checks": R}
json.dump(out, open("results.json", "w"), indent=1, default=str)
npass = sum(v["pass"] for v in R.values())
print(f"{npass} of {len(R)} pass")
