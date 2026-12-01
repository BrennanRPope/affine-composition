# Looking for the log's writer by its signatures (4.4.26).
# Each check tests one trace that a writer of the append-only log (4.4.19 to 4.4.21) would leave, against the law
# a o_k b = a + b + k*a*b (element a on dial k is the map y = m x + b with m = 1 + k*a, b = a) and known physics.
# Exact arithmetic (fractions, integers mod a prime) except S3, S7 and S8, which are labelled floating-point checks.
import json, random, math, itertools
from fractions import Fraction as F
import numpy as np

random.seed(20261201)
rng = np.random.default_rng(20261201)
R = {}
def chk(name, ok, info, **nums):
    R[name.split()[0]] = {"pass": bool(ok), "check": name, "info": info, **nums}
    print(("PASS " if ok else "FAIL ") + name + "  " + info)

P = 1000003
def ip(x, p=P): return pow(x % p, p - 2, p)
def circ(x, y, k, p=P): return (x + y + k * x * y) % p
def undo(x, k, p=P): return (-x) * ip(1 + k * x, p) % p

# ------------------------------------------------------------------ S1: a top write speed, the same for everyone
# The self-writing log of 4.4.20: L_i(t+1) = L_{i-1}(t) o undo(L_i(t-1)) o L_{i+1}(t). Change one cell and the change
# spreads exactly one cell per write, both ways, never further (C28). On the speed rung, c o v = c for every v
# (velocity addition (u+v)/(1+uv/c^2) is the law on dial -1/c^2 after the usual change of units), so the top speed
# is the same in every frame (4.4.20 H9).
def write_row(prev, cur, k):
    n = len(cur)
    return [circ(circ(cur[i - 1], undo(prev[i], k), k), cur[(i + 1) % n], k) for i in range(n)]
n, T, k = 81, 30, 7
r0 = [random.randint(1, 10**5) for _ in range(n)]; r1 = [random.randint(1, 10**5) for _ in range(n)]
s1 = list(r1); s1[40] = (s1[40] + 12345) % P
A, B = [r0, r1], [r0, s1]
for _ in range(T):
    A.append(write_row(A[-2], A[-1], k)); B.append(write_row(B[-2], B[-1], k))
cone_ok = True
for t in range(1, T + 2):
    diff = [i for i in range(n) if A[t][i] != B[t][i]]
    reach = t - 1
    if not diff or min(diff) != 40 - reach or max(diff) != 40 + reach: cone_ok = False
c = F(1); vs = [F(random.randint(-99, 99), 100) for _ in range(50)]
same_c = all((c + v) / (1 + c * v / c**2) == c for v in vs)
chk("S1 write-speed", cone_ok and same_c,
    f"one changed cell reaches exactly t cells each way after t writes (t = 1..{T + 1}, mod p, dial {k}); c o v = c for 50 exact v: "
    "the writer's top speed shows as a light cone and is the same in every frame (C28, 4.4.20 H9). The law fixes that a top speed exists, not its value")

# ------------------------------------------------------------------ S2: a fixed write order, showing as an arrow
# The law alone gives none (C27). A write that looks back unevenly does (C29): read a Fibonacci-memory record backward
# with alternate signs and it obeys its own rule again; a Narayana-memory record read backward obeys its rule under
# none of the four sign patterns.
def rec(rule, seed, T):
    x = list(seed)
    for _ in range(T): x.append(rule(x))
    return x
fib = rec(lambda x: x[-1] + x[-2], [2, 7], 30)
nar = rec(lambda x: x[-1] + x[-3], [2, 7, 1], 30)
def obeys(seq, lags, signs):
    s = [sg * v for sg, v in zip(signs, seq)]
    return all(s[t] == s[t - 1] + s[t - lags] for t in range(lags, len(s)))
fb, nb = fib[::-1], nar[::-1]
pats = {"++": [1] * len(fb), "+-": [(-1) ** t for t in range(len(fb))]}
fib_back = any(obeys(fb, 2, pats[q]) for q in pats)
pats_n = [[s1_ * ((-1) ** t if alt else 1) for t in range(len(nb))] for s1_ in (1, -1) for alt in (0, 1)]
nar_back = any(obeys(nb, 3, q) for q in pats_n)
chk("S2 write-order", fib_back and not nar_back,
    "Fibonacci-memory record read backward obeys its rule (alternate signs); Narayana-memory record obeys its rule under none of 4 sign patterns. "
    "A write order shows only if the write rule looks back unevenly, which the law does not choose (C27, C29)")

# ------------------------------------------------------------------ S3: a cell count tied to volume (and a frame)
# Count cells in a long thin box of fixed spacetime area, boosted to rapidity eta, at many positions. A regular grid of
# cells gives counts that scatter far past sqrt(area) once boosted (it shows its frame); randomly placed cells (a
# Poisson sprinkle, as in causal sets) give area +- sqrt(area) in every frame. Floating point. Reproduces 4.4.25 in miniature.
def box_counts(points, eta, area=400.0, aspect=200.0, trials=300):
    w = math.sqrt(area / aspect); L = w * aspect            # box along u = t + x is L*e^eta long, along v = t - x is w*e^-eta
    out = []
    for _ in range(trials):
        u0, v0 = rng.uniform(0, 50), rng.uniform(0, 50)
        Lu, Lv = L * math.exp(eta) / math.sqrt(2) / 10, w * math.exp(-eta) / math.sqrt(2) * 10
        uu, vv = points
        out.append(np.sum((uu > u0) & (uu < u0 + Lu) & (vv > v0) & (vv < v0 + Lv)))
    return np.array(out), Lu * Lv
side = 400
g = np.arange(-side, side) + 0.5
tt, xx = np.meshgrid(g, g); grid = ((tt + xx).ravel(), (tt - xx).ravel())
Np = rng.poisson(len(grid[0])); pt = rng.uniform(-side, side, (2, Np)); pois = (pt[0] + pt[1], pt[0] - pt[1])
res = {}
for eta in (0.0, 2.0, 3.0):
    cg, ar = box_counts(grid, eta); cp, _ = box_counts(pois, eta)
    exp_ = 2 * ar / 4 * 2   # density in (u, v) coordinates: one cell per unit (t, x) area = 1/2 per unit (u, v) area
    res[eta] = (cg.mean(), cg.std(), cp.mean(), cp.std(), ar / 2)
scat_grid = res[3.0][1] / res[3.0][0]; scat_pois = res[3.0][3] / res[3.0][2]
mean_ok = all(abs(res[e][2] / res[e][4] - 1) < 0.05 for e in res)
chk("S3 count-volume", mean_ok and scat_grid > 0.5 and scat_pois < 0.15,
    f"random cells: mean count / area = {res[0.0][2]/res[0.0][4]:.3f}, {res[2.0][2]/res[2.0][4]:.3f}, {res[3.0][2]/res[3.0][4]:.3f} at rapidity 0, 2, 3, scatter {scat_pois:.1%} at 3; "
    f"regular grid scatter {res[0.0][1]/res[0.0][0]:.1%}, {res[2.0][1]/res[2.0][0]:.1%}, {scat_grid:.1%}. Count = volume shows only if the cells are random (causal sets; 4.4.25, C52, C53)",
    scatter_grid=float(scat_grid), scatter_random=float(scat_pois))

# ------------------------------------------------------------------ S4: a record that can't be erased
# On a ring of 3 cells mod 7, the state is two rows. A write next_i = (cur_{i-1} o cur_{i+1}) o undo(prev_i) loses a
# record only if it composes with the wall (1 + k a = 0): prev_i at the wall has no undo, and a neighbour pair composing
# to the wall swallows whatever undo(prev_i) was. Exhaustively: off those states the write (row t-1, row t) ->
# (row t, row t+1) is one-to-one, and the same rule run backward undoes it; on them, records merge. That is the law's
# version of Liouville's theorem / unitarity: the writer never loses a record except at the wall.
p5, k5 = 7, 2
wall5 = (-ip(k5, p5)) % p5                                     # 1 + k*w = 0
def wr(prev, cur):
    return tuple(circ(circ(cur[i - 1], undo(prev[i], k5, p5), k5, p5), cur[(i + 1) % 3], k5, p5) for i in range(3))
def hits_wall(prev, cur):
    return wall5 in prev or any(circ(cur[i - 1], cur[(i + 1) % 3], k5, p5) == wall5 for i in range(3))
dom, img, back_ok, wall_states, wall_img = 0, set(), True, 0, set()
for st in itertools.product(range(p5), repeat=6):
    prev, cur = st[:3], st[3:]
    if wall5 in prev: wall_states += 1; continue
    nxt = wr(prev, cur)
    if hits_wall(prev, cur):
        wall_states += 1; wall_img.add((cur, nxt)); continue
    dom += 1; img.add((cur, nxt))
    if wr(nxt, cur) != prev: back_ok = False
merged = len(wall_img) < (wall_states - sum(1 for st in itertools.product(range(p5), repeat=6) if wall5 in st[:3]))
chk("S4 kept-record", len(img) == dom and back_ok and merged,
    f"ring of 3 cells mod 7, dial {k5}: all {dom} states that never meet the wall go to {dom} different states (one-to-one), and the rule run backward returns "
    f"the row before; the {wall_states} states that meet the wall merge records. Nothing written is ever erased except at the wall (C27, C28; Liouville, unitarity)",
    states=dom, wall_states=wall_states)

# ------------------------------------------------------------------ S5: a write order that would show in the record
# Sprinkle 150 events in a causal diamond. Give each a seed value; the value written at an event is its seed composed with
# the values of the events just below it (its links), in the order those were written. Write in 40 random birth orders
# (each a linear extension of the causal order). Scalar law: every order gives the same field, exactly (the law commutes:
# birth order is gauge, as in Rideout and Sorkin's growth models). Matrix law (2x2 maps, same formula, matrix product):
# the field depends on the birth order. The writer's sequence is hidden exactly where the writes commute.
def sprinkle(N):
    u = rng.uniform(0, 1, N); v = rng.uniform(0, 1, N)
    below = [[j for j in range(N) if u[j] < u[i] and v[j] < v[i]] for i in range(N)]
    links = [[j for j in below[i] if not any(j in below[m] for m in below[i])] for i in range(N)]
    return below, links
N = 150
below, links = sprinkle(N)
def birth_order():
    left = set(range(N)); order = []
    while left:
        ready = [i for i in left if all(j not in left for j in below[i])]
        i = random.choice(ready); order.append(i); left.remove(i)
    return order
seeds = [random.randint(1, P - 1) for _ in range(N)]
mseeds = [[[random.randint(0, 6) for _ in range(2)] for _ in range(2)] for _ in range(N)]
def mmul(a, b): return [[sum(a[i][l] * b[l][j] for l in range(2)) % P for j in range(2)] for i in range(2)]
def madd(a, b): return [[(a[i][j] + b[i][j]) % P for j in range(2)] for i in range(2)]
def mcirc(a, b, kk=3): return madd(madd(a, b), [[kk * x % P for x in row] for row in mmul(a, b)])
scal, matr = set(), set()
for _ in range(40):
    order = birth_order(); pos = {e: t for t, e in enumerate(order)}
    val, mval = {}, {}
    for e in order:
        x, X = seeds[e], mseeds[e]
        for j in sorted(links[e], key=lambda j: pos[j]):     # parents composed in the order they were written
            x = circ(x, val[j], 5); X = mcirc(X, mval[j])
        val[e], mval[e] = x, X
    scal.add(tuple(val[i] for i in range(N))); matr.add(tuple(tuple(map(tuple, mval[i])) for i in range(N)))
chk("S5 order-hidden", len(scal) == 1 and len(matr) > 30,
    f"150 sprinkled events, 40 random birth orders: scalar law gives {len(scal)} field (identical), matrix law gives {len(matr)} different fields. "
    "The writer's order is invisible wherever the writes commute (Rideout and Sorkin's discrete general covariance); a non-commuting write shows it",
    scalar_fields=len(scal), matrix_fields=len(matr))

# ------------------------------------------------------------------ S6: a cost per write (Landauer heat)
# Landauer: erasing one bit costs at least kT ln 2 of heat; a write that loses nothing costs nothing in principle
# (Bennett). Exhaustively mod 101, for every dial k != 0 and every element w: the map a -> a o w is one-to-one unless w is
# the wall -1/k, where all 101 inputs land on one output (log2 101 = 6.66 bits erased). So a writer using the law pays
# heat at the wall and nowhere else.
p, ok6, walls = 101, True, 0
for kk in range(1, p):
    for w in range(p):
        im = {circ(a, w, kk, p) for a in range(p)}
        iswall = (1 + kk * w) % p == 0
        if iswall: walls += 1; ok6 &= (im == {w})
        else: ok6 &= (len(im) == p)
chk("S6 cost", ok6 and walls == p - 1,
    f"mod 101, all 100 dials x 101 elements: composing with w is one-to-one except at the wall (found {walls} walls, one per dial), where 101 inputs merge to 1, "
    f"erasing {math.log2(p):.2f} bits. Landauer heat lands only at the wall")

# ------------------------------------------------------------------ S7: randomness that is deterministic underneath
# (a) A writer that writes locally (each outcome fixed by the setting and what lies in its past cone, writes spreading at
# most one cell per write) is a local deterministic model: all 16 strategies give CHSH = +-2, so mixtures stay within 2
# (Bell 1964; CHSH 1969). Quantum odds reach 2 sqrt 2.
loc = {a0 * b0 + a0 * b1 + a1 * b0 - a1 * b1 for a0, a1, b0, b1 in itertools.product((1, -1), repeat=4)}
# (b) A writer allowed one write outside its cone per run (one bit from A's cell to B's) reproduces the singlet exactly:
# Toner and Bacon 2003. Shared random unit vectors l1, l2; A = -sgn(a.l1); bit c = sgn(a.l1) sgn(a.l2);
# B = sgn(b.(l1 + c l2)). Floating point, 400 000 runs.
M = 400_000
def unit(n):
    x = rng.normal(size=(n, 3)); return x / np.linalg.norm(x, axis=1, keepdims=True)
l1, l2 = unit(M), unit(M)
def tb(a, b, first="A"):
    if first == "A":
        sa1, sa2 = np.sign(l1 @ a), np.sign(l2 @ a); bit = sa1 * sa2
        return -sa1, np.sign((l1 + bit[:, None] * l2) @ b)
    sb1, sb2 = np.sign(l1 @ b), np.sign(l2 @ b); bit = sb1 * sb2      # B written first, bit sent to A
    return np.sign((l1 + bit[:, None] * l2) @ a), -sb1
def ang(th): return np.array([math.cos(th), math.sin(th), 0.0])
thetas = np.linspace(0, math.pi, 7)
E = [float(np.mean(np.prod(tb(ang(0), ang(t)), axis=0))) for t in thetas]
err = max(abs(e + math.cos(t)) for e, t in zip(E, thetas))
a0, a1, b0, b1 = ang(0), ang(math.pi / 2), ang(math.pi / 4), ang(-math.pi / 4)
def corr(a, b, f="A"): x, y = tb(a, b, f); return float(np.mean(x * y))
S = corr(a0, b0) + corr(a0, b1) + corr(a1, b0) - corr(a1, b1)
margB = [float(np.mean(tb(a, b0)[1] > 0)) for a in (a0, a1, ang(1.0))]
# order reversal: joint (A, B) statistics with B written first
jA = np.histogram2d(*tb(a0, b0, "A"), bins=2)[0] / M; jB = np.histogram2d(*tb(a0, b0, "B"), bins=2)[0] / M
chk("S7 hidden-randomness", loc == {2, -2} and err < 0.01 and abs(abs(S) - 2 * math.sqrt(2)) < 0.02
    and max(abs(m - 0.5) for m in margB) < 0.005 and np.abs(jA - jB).max() < 0.005,
    f"local deterministic writer: CHSH in {sorted(loc)} for all 16 strategies; writer with one bit outside the cone: E = -cos within {err:.4f}, "
    f"|CHSH| = {abs(S):.3f} (2 sqrt 2 = 2.828); B's odds {', '.join(f'{m:.3f}' for m in margB)} whatever A's setting (no signal); writing B first instead of A "
    f"changes the joint odds by at most {np.abs(jA - jB).max():.4f}. A deterministic writer can give quantum odds only by writing outside its cone, and then its write order can't be seen",
    E=E, CHSH=abs(S), marginals_B=margB)

# ------------------------------------------------------------------ S8: a tick, showing as a speed that depends on the wavelength
# In 1+1, the self-writing log at one cell per tick has no dispersion at all: omega = q exactly (4.4.25). On a square grid
# in 2+1 (leapfrog, the largest stable step 1/sqrt2 tick per cell), cos(w) = 1 + (1/2)(cos qx + cos qy - 2). Waves
# slow down by a fraction alpha (q * cell)^2, with alpha depending on direction. For a cell at the Planck length, a
# 31 GeV photon (Fermi GRB 090510) is slowed by about alpha (E/E_Pl)^2: far below what that burst bounds.
lam = 1 / math.sqrt(2)
def vphase(q, th):
    qx, qy = q * math.cos(th), q * math.sin(th)
    w = math.acos(1 + lam**2 * (math.cos(qx) + math.cos(qy) - 2))
    return w / (lam * q)                                    # in cells per cell-time at light speed 1
qs = 1e-2
alpha_axis = (1 - vphase(qs, 0)) / qs**2; alpha_diag = (1 - vphase(qs, math.pi / 4)) / qs**2
oneplusone = max(abs(math.acos(math.cos(q)) - q) for q in np.linspace(0.01, 3.0, 50))   # 1+1, Courant 1: cos w = cos q
E_ph, E_pl = 31.0, 1.22e19
dv = max(alpha_axis, alpha_diag) * (E_ph / E_pl) ** 2
D = 7.3e9 * 3.156e7                                         # light travel time, s (z = 0.9, about 7.3 Gyr; rough)
delay = dv * D
chk("S8 tick", oneplusone < 1e-12 and abs(alpha_diag) < 1e-6 and abs(alpha_axis - 1 / 48) < 1e-4 and delay < 1e-10,
    f"1+1: no wave sees the tick (largest error {oneplusone:.1e}); 2+1 grid: waves slow by {alpha_axis:.4f} (q·cell)^2 along an axis (1/48) and not at all on the diagonal (the grid's exact direction at this step), so the grid shows its axes. "
    f"Planck cells, 31 GeV photon over ~7.3 Gyr: delay ~{delay:.0e} s, against bounds of order 1 s. A tick would show only as a direction-dependent, squared slow-down: "
    "not seen, and not yet testable",
    alpha_axis=alpha_axis, alpha_diag=alpha_diag, delay_s=delay)

npass = sum(v["pass"] for v in R.values())
print(f"{npass} of {len(R)} pass")
json.dump(R, open("results.json", "w"), indent=1, default=float)
