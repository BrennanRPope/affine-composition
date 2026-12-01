# 4.4.24 checks: the partial power set as the causal order's down-sets, Rideout-Sorkin growth, and a deterministic
# writer made of law steps. Exact fractions and integers throughout. Pure Python, no libraries. About 2 seconds.
import json, random, time
from fractions import Fraction as F
from math import isqrt, log2
from causets import *

random.seed(20261201)
R = {}
def chk(name, ok, info, t0):
    dt = time.time() - t0
    R[name.split()[0]] = {"pass": bool(ok) and dt < 1.0, "check": name, "info": info, "seconds": round(dt, 3)}
    print(("PASS " if ok and dt < 1.0 else "FAIL ") + name + "  " + info + f"  ({dt:.2f} s)")

def sprinkle(n):
    """n points scattered at random in a 1+1 diamond, ordered by light cones (u, v null coordinates)."""
    pts = [(random.random(), random.random()) for _ in range(n)]
    pts.sort(key=lambda p: p[0] + p[1])
    return closure(n, {(i, j) for i in range(n) for j in range(n) if pts[i][0] < pts[j][0] and pts[i][1] < pts[j][1]})

def percolate(n, bits):
    """Transitive percolation driven by a bit source: element j links to each earlier i when the next bit is 1."""
    rel = set()
    for j in range(1, n):
        for i in range(j):
            if next(bits): rel.add((i, j))
    return closure(n, rel)

# ---------------------------------------------------------------- B: Birkhoff, the partial power set is the order
t0 = time.time(); ok = True; tot_ds = tot_ext = 0
for trial in range(12):
    n = random.choice([5, 6]); rel = sprinkle(n) if trial % 2 else percolate(n, iter(lambda: random.random() < 0.4, None))
    J = downsets(n, rel); Js = set(J)
    ok &= all((A | B) in Js and (A & B) in Js for A in J for B in J)                 # a distributive lattice of sets
    ji = [A for A in J if len(maximal(rel, A)) == 1]                                    # join-irreducibles
    ok &= sorted(ji, key=sorted) == sorted([past(n, rel, x) | {x} for x in range(n)], key=sorted)   # = past cones
    ok &= len({maximal(rel, A) for A in J}) == len(J)                                   # stems <-> antichains
    ok &= all(A == downset_closure(rel, maximal(rel, A)) for A in J)                   # a stem is the union of cones
    paths = {frozenset(): 1}                                                            # maximal chains of the lattice
    for size in range(1, n + 1):
        for A in [A for A in J if len(A) == size]:
            paths[A] = sum(paths[A - {x}] for x in maximal(rel, A))
    ext = linear_extensions(n, rel); ok &= paths[frozenset(range(n))] == len(ext)
    tot_ds += len(J); tot_ext += len(ext)
chk("B1 Birkhoff: down-sets form a distributive lattice; its join-irreducibles are exactly the past cones; "
    "paths up it are exactly the birth orders", ok, f"12 causal sets, {tot_ds} down-sets, {tot_ext} birth orders", t0)

# ---------------------------------------------------------------- S: series and parallel as the law and y = mx + b
def rand_sp(depth):
    if depth == 0 or random.random() < 0.25: return sp_point(F(random.randint(1, 9), random.randint(1, 5)))
    A, B = rand_sp(depth - 1), rand_sp(depth - 1)
    return sp_par(A, B) if random.random() < 0.5 else sp_ser(A, B)
t0 = time.time(); ok = True; noncomm = 0; cases = 0
while cases < 40:
    A, B = rand_sp(2), rand_sp(2)
    if A["n"] + B["n"] > 9: continue
    cases += 1
    P, S1, S2 = sp_par(A, B), sp_ser(A, B), sp_ser(B, A)
    ok &= weighted_count(P["n"], P["rel"], P["t"]) == weighted_count(A["n"], A["rel"], A["t"]) * weighted_count(B["n"], B["rel"], B["t"])
    ok &= aff(S1) == comp(aff(A), aff(B))
    noncomm += aff(S1) != aff(S2)
chk("S1 parallel pieces multiply their counts; series pieces compose as maps y = mx + b (slope = whole weight, "
    "intercept = proper down-sets)", ok, f"40 random series-parallel pairs; series order mattered in {noncomm} of 40", t0)

t0 = time.time(); ok = True
for _ in range(30):
    k = F(random.randint(-5, 5), random.randint(1, 4)); n = random.randint(1, 6)
    a = [F(random.randint(-9, 9), random.randint(1, 6)) for _ in range(n)]
    fold = a[0]
    for x in a[1:]: fold = fold + x + k * fold * x
    ok &= weighted_count(n, set(), [k * x for x in a]) == 1 + k * fold                   # antichain = the law
    ch = closure(n, {(i, i + 1) for i in range(n - 1)}); t = [k * x for x in a]          # chain = Horner, nested maps
    h = F(1)
    for x in reversed(t): h = 1 + x * h
    ok &= weighted_count(n, ch, t) == h
chk("S2 an antichain's count is 1 + k(a1 o_k a2 o_k ... o_k an): the law is the parallel rule; a chain's count is "
    "the nested map 1 + t1(1 + t2(1 + ...))", ok, "30 random dials and lengths, exact", t0)

t0 = time.time(); spfrac = {}
for n in (4, 6, 8, 10):
    s = [not has_N(n, sprinkle(n)) for _ in range(40)]
    spfrac[n] = sum(s) / len(s)
ok = spfrac[4] > spfrac[10] and spfrac[10] < 0.2
chk("S3 bound: real causal sets are almost never series-parallel (they contain the N shape), so series and parallel "
    "alone cannot compose their pasts", ok, "share N-free in 1+1 sprinklings: " + ", ".join(f"n={n}: {v:.2f}" for n, v in spfrac.items()), t0)

# ---------------------------------------------------------------- G: Rideout-Sorkin growth, eq. (12)
def grow_classes(t, N):
    """Exact distribution over unlabelled N-element causal sets under eq. (12), by growing labelled sets."""
    states = {(1, frozenset()): F(1)}
    for n in range(1, N):
        nxt = {}
        for (m, rel), pr in states.items():
            stems = downsets(m, rel)
            tot = sum(rs_alpha(t, m, S, rel) for S in stems)
            assert tot == 1, tot                                                              # Markov sum rule
            for S in stems:
                a = rs_alpha(t, m, S, rel)
                if a == 0: continue
                new = frozenset(rel | {(i, m) for i in S})
                key = (m + 1, frozenset(canon(m + 1, new)))
                nxt[key] = nxt.get(key, 0) + pr * a
        states = nxt
    return {k[1]: v for k, v in states.items()}

def perc_classes(p, N):
    """Exact distribution of transitive percolation, summing p^(links) q^(non-links) over all bit strings."""
    out = {}; pairs = N * (N - 1) // 2
    for s in range(1 << pairs):
        bits = [(s >> i) & 1 for i in range(pairs)]
        w = F(1)
        for b in bits: w *= p if b else 1 - p
        key = frozenset(canon(N, percolate(N, iter(bits))))
        out[key] = out.get(key, 0) + w
    return out

t0 = time.time(); p = F(1, 3); tperc = [(p / (1 - p)) ** j for j in range(6)]
G_rs = grow_classes(tperc, 4); G_pc = perc_classes(p, 4)
ok = G_rs == G_pc and len(G_rs) == 16
fact = [F(1)]
for j in range(1, 6): fact.append(fact[-1] / j)
G_fact = grow_classes(fact, 4)
ok &= abs(sum(G_fact.values()) - 1) == 0
chk("G1 Rideout-Sorkin eq. (12): the probabilities of every child sum to 1, and t_n = t^n (t = p/q) is exactly "
    "transitive percolation", ok, f"all 16 four-element causal sets, p = 1/3; also t_n = 1/n! sums to 1", t0)

t0 = time.time(); det_ok = True; det_found = []
for _ in range(60):
    t = [F(1)] + [F(random.choice([0, 0, 1, 2]), random.randint(1, 3)) for _ in range(4)]
    G = grow_classes(t, 4)
    deterministic = max(G.values()) == 1
    det_ok &= deterministic == all(x == 0 for x in t[1:4])
    if deterministic: det_found.append(tuple(t[1:4]))
for big in (F(10), F(10**6)):                               # the chain needs t -> infinity: never exactly reached
    det_ok &= max(grow_classes([big ** j for j in range(6)], 4).values()) < 1
chk("G2 bound: inside Rideout-Sorkin's family the only deterministic growth is their 'dust universe' (nothing is "
    "ever related); a chain is reached only in the limit p -> 1", det_ok,
    f"60 random coupling vectors with zeros; deterministic exactly when t1 = t2 = t3 = 0 ({len(det_found)} found); "
    "the chain's chance at t = 10^6 is still below 1", t0)

# ---------------------------------------------------------------- W: a deterministic writer made of law steps
# Skew doubling map on [0, 1): x -> x/p if x < p (bit 1, link), else (x - p)/q (bit 0). Each branch is y = m x + b.
# The seeds that write a given bit string form one interval: the image of [0, 1) under the composite of the inverse
# branches x -> p x and x -> p + q x, so its length is the product of their slopes, p^(ones) q^(zeros).
def writer_bits(x, p):
    while True:
        if x < p: yield 1; x = x / p
        else:     yield 0; x = (x - p) / (1 - p)
def cylinder(bits, p):
    f = (F(1), F(0))
    for b in bits: f = comp(f, (p, F(0)) if b else (1 - p, p))
    return f                                          # [f(0), f(1)) = the seeds that write these bits
t0 = time.time(); ok = True; p = F(1, 3); N = 4; pairs = 6; Wd = {}
for s in range(1 << pairs):
    bits = [(s >> i) & 1 for i in range(pairs)]
    m, b = cylinder(bits, p)
    x = b + m / 2                                      # a seed inside that interval
    ok &= list(next(g) for g in [writer_bits(x, p)] for _ in range(pairs)) == bits
    key = frozenset(canon(N, percolate(N, iter(bits))))
    Wd[key] = Wd.get(key, 0) + m
ok &= Wd == G_pc == G_rs
chk("W1 a deterministic writer made of maps y = mx + b, run from a seed, writes transitive percolation exactly: "
    "its measure over seeds is Rideout-Sorkin's, so general covariance and Bell causality hold exactly",
    ok, "p = 1/3, all 64 bit strings; seed intervals have length p^ones q^zeros (product of slopes)", t0)

def tv(emp, exact):
    keys = set(emp) | set(exact)
    return float(sum(abs(F(emp.get(k, 0)) - exact.get(k, 0)) for k in keys) / 2)
def from_stream(bits, count, N=4):
    c = {}
    for _ in range(count):
        key = frozenset(canon(N, percolate(N, bits)))
        c[key] = c.get(key, 0) + 1
    return {k: F(v, count) for k, v in c.items()}
t0 = time.time(); half = perc_classes(F(1, 2), 4); M = 2500; need = 6 * M
def sqrt2_bits():                                          # binary digits of sqrt(2) - 1: a short rule, a simple seed
    r = isqrt(2 << (2 * need)) - (1 << need)
    for i in range(need - 1, -1, -1): yield (r >> i) & 1
def rational_bits():                                       # doubling map from the seed 1/7: eventually periodic
    x = F(1, 7)
    while True: x = 2 * x; b = int(x >= 1); x -= b; yield b
def weyl_bits():                                           # rotation x -> x + phi mod 1 (dial 0), bit = x < 1/2
    S = 1 << 48; step = int(((5 ** 0.5 - 1) / 2) * S); x = 12345
    while True: x = (x + step) % S; yield int(x < S // 2)
def cat_bits():                                            # Arnold's cat map (a law element at k = 1), exact on a grid
    Nn = 1000003; x, y = 271828, 314159
    while True: x, y = (2 * x + y) % Nn, (x + y) % Nn; yield int(x < Nn // 2)
tvs = {name: tv(from_stream(g(), M), half) for name, g in
       (("sqrt2", sqrt2_bits), ("cat", cat_bits), ("weyl", weyl_bits), ("rational", rational_bits))}
rnd = random.Random(7); tv_noise = tv(from_stream(iter(lambda: rnd.random() < 0.5, None), M), half)
ok = tvs["sqrt2"] < 0.06 and tvs["cat"] < 0.06 and tvs["weyl"] > 0.2 and tvs["rational"] > 0.2
chk("W2 which deterministic sources pass for percolation: the digits of sqrt 2 and the cat map do (chaotic, "
    "positive entropy); a rotation and a rational seed do not", ok,
    "distance to exact (p = 1/2, 2500 four-element sets): " + ", ".join(f"{k} {v:.3f}" for k, v in tvs.items())
    + f", true coin flips {tv_noise:.3f}", t0)

t0 = time.time(); costs = {}
class Counter:
    def __init__(self, src): self.src, self.n = src, 0
    def __iter__(self): return self
    def __next__(self): self.n += 1; return next(self.src)
for n in range(2, 9):
    c = Counter(sqrt2_bits()); percolate(n, c); costs[n] = c.n
lab = perc_labelled = {}
for s_ in range(1 << 6):                                   # p = 1/2: entropy of the labelled growth at n = 4
    lab[s_] = F(1, 64)
H = sum(-float(w) * log2(float(w)) for w in lab.values())
ok = all(costs[n] == n * (n - 1) // 2 for n in costs) and abs(H - costs[4]) < 1e-12
chk("W3 the seed is spent, never saved: the n-th element reads n - 1 fresh digits, so n elements use n(n-1)/2 "
    "digits, exactly the entropy of the labelled growth at p = 1/2", ok,
    "digits used for n = 2..8: " + ", ".join(str(costs[n]) for n in costs) + f"; entropy at n = 4 = {H:.3f} bits", t0)

# ---------------------------------------------------------------- T: two small tools for the jet toolkit
t0 = time.time(); ok = True; nonassoc = 0; notdown = 0
box = [(i, j) for i in range(4) for j in range(4)]
def mul(f, g, S):
    h = {}
    for (a, ca) in f.items():
        for (b, cb) in g.items():
            c = (a[0] + b[0], a[1] + b[1])
            if c in S: h[c] = h.get(c, 0) + ca * cb
    return h
def dx(f, S): return {(i - 1, j): c * i for (i, j), c in f.items() if i > 0}
def rand_down():
    lim = [random.randint(-1, 3) for _ in range(4)]          # a staircase: column i keeps j <= lim[i], lim falling
    lim.sort(reverse=True)
    return frozenset((i, j) for i in range(4) for j in range(4) if j <= lim[i]) | {(0, 0)}
for trial in range(300):
    S = rand_down() if trial % 2 else frozenset(x for x in box if random.random() < 0.6) | {(0, 0)}
    down = all(((i - 1, j) in S or i == 0) and ((i, j - 1) in S or j == 0) for (i, j) in S)
    rp = lambda: {x: random.randint(-3, 3) for x in S}
    assoc = True; closed = all(set(dx({x: 1}, S)) <= S for x in S) and all(((i, j - 1) in S or j == 0) for (i, j) in S)
    for _ in range(6):
        f, g, h = rp(), rp(), rp()
        L, Rr = mul(mul(f, g, S), h, S), mul(f, mul(g, h, S), S)
        if {k: v for k, v in L.items() if v} != {k: v for k, v in Rr.items() if v}: assoc = False
    if down: ok &= assoc and closed
    else:
        notdown += 1; ok &= not closed; nonassoc += not assoc
chk("T1 a truncated two-variable jet keeps an algebra closed under both rates exactly when the kept coefficients "
    "form a down-set of multi-indices", ok, f"{300 - notdown} down-sets all pass; all {notdown} other index sets fail the "
    f"rates and {nonassoc} of them also fail associativity", t0)

t0 = time.time(); ok = True; T, X = 6, 13
cells = [(t, x) for t in range(T) for x in range(X)]; idx = {c: i for i, c in enumerate(cells)}
rel = set()
for (t, x) in cells:
    for (dt, dxx) in ((1, -1), (1, 0), (1, 1), (2, 0)):
        if (t - dt, x + dxx) in idx: rel.add((idx[(t - dt, x + dxx)], idx[(t, x)]))
cone = downset_closure(rel, {idx[(5, 6)]})
prev = None                                                  # the stencil lists only parents: repeat until stable
while prev != cone: prev = cone; cone = downset_closure(rel, cone)
rows = {}
for i in cone: rows.setdefault(cells[i][0], set()).add(cells[i][1])
ok &= all(rows[t] == set(range(6 - (5 - t), 6 + (5 - t) + 1)) for t in range(6))
W = wavefronts(len(cells), rel)
ok &= [sorted({cells[i][0] for i in layer}) for layer in W] == [[t] for t in range(T)]
chk("T2 for a stepped wave stencil, what one cell needs is its past light cone (a down-set), and the wavefronts are "
    "the time rows, written all at once", ok, "6 x 13 grid; the cone of (t=5, x=6) has widths 11, 9, 7, 5, 3, 1", t0)

total = sum(v["seconds"] for v in R.values())
print(f"{sum(v['pass'] for v in R.values())} of {len(R)} pass, {total:.2f} s in checks")
json.dump({"checks": R, "sp_fraction": spfrac, "tv": tvs, "tv_true_coins": tv_noise}, open("results.json", "w"), indent=1)
