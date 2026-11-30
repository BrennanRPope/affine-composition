# Does the law force the time helix to grow one way? And is the light cone the log's write speed?
# Exact arithmetic (fractions, Gaussian rationals, integers mod a prime) wherever the claim is exact.
# Element a on dial k is the map y = m x + b with slope m = 1 + k*a and intercept b = a; its lift is m.
import json, math, cmath, random
from fractions import Fraction as F

random.seed(20261130)
R = {}
def chk(name, ok, info):
    R[name.split()[0]] = {"pass": bool(ok), "check": name, "info": info}
    print(("PASS " if ok else "FAIL ") + name + "  " + info)

def comp(a, b, k): return a + b + k * a * b          # the law a o_k b
def inv(a, k):     return -a / (1 + k * a)            # undo element
def rq(lo=-900, hi=900, dlo=200, dhi=1000): return F(random.randint(lo, hi), random.randint(dlo, dhi))

# Gaussian rationals as pairs (re, im) of Fractions
def gmul(x, y): return (x[0]*y[0] - x[1]*y[1], x[0]*y[1] + x[1]*y[0])
def gadd(x, y): return (x[0] + y[0], x[1] + y[1])
def gscale(c, x): return (c * x[0], c * x[1])
def gnorm(x): return x[0]*x[0] + x[1]*x[1]           # |x|^2, exact
def ginv(x): n = gnorm(x); return (x[0] / n, -x[1] / n)
def grnd(): return (rq(), rq())

# ---------------------------------------------------------------- Question 1: one-way growth?
# H1: the law cannot tell forward from back. On one dial, undoing is a symmetry of the law itself:
# inv(a o b) = inv(a) o inv(b). On matrices (order matters) reversing a log and undoing each entry
# gives a log whose fold is the inverse of the original fold.
ok_s = True
for k in (F(1), F(-1), F(3, 7)):
    for _ in range(300):
        a, b = rq(), rq()
        if 1 + k*a == 0 or 1 + k*b == 0: continue
        ok_s &= inv(comp(a, b, k), k) == comp(inv(a, k), inv(b, k), k)
def mmul(A, B): return [[sum(A[i][t]*B[t][j] for t in range(2)) for j in range(2)] for i in range(2)]
def madd(A, B): return [[A[i][j] + B[i][j] for j in range(2)] for i in range(2)]
def mlaw(A, B, k): return madd(madd(A, B), [[k*x for x in row] for row in mmul(A, B)])
def minv_law(A, k):   # element whose lift is the inverse lift: (I + kA)^-1 = I + k A'
    L = [[1 + k*A[0][0], k*A[0][1]], [k*A[1][0], 1 + k*A[1][1]]]
    d = L[0][0]*L[1][1] - L[0][1]*L[1][0]
    Li = [[L[1][1]/d, -L[0][1]/d], [-L[1][0]/d, L[0][0]/d]]
    return [[(Li[i][j] - (1 if i == j else 0)) / k for j in range(2)] for i in range(2)]
k = F(1)
log = [[[rq(-9, 9, 5, 9) for _ in range(2)] for _ in range(2)] for _ in range(12)]
def fold(seq, k):
    acc = [[F(0), F(0)], [F(0), F(0)]]
    for A in seq: acc = mlaw(acc, A, k)
    return acc
fwd = fold(log, k)
rev = fold([minv_law(A, k) for A in reversed(log)], k)
ok_m = mlaw(fwd, rev, k) == [[0, 0], [0, 0]] and mlaw(rev, fwd, k) == [[0, 0], [0, 0]]
chk("H1 undoing is a symmetry of the law: inv(a o b) = inv(a) o inv(b) on dials 1, -1, 3/7; on matrices the reversed, undone log folds to the inverse of the forward fold",
    ok_s and ok_m, "900 exact scalar pairs; a 12-step 2x2 log at k = 1 and its reversal compose to the identity both ways")

# H2: the polar view about the wall turns every law step into a move on a cylinder. The map z -> m z + a
# satisfies (m z + a) + 1/k = m (z + 1/k): it scales and turns about the wall's point -1/k. In w = log(z + 1/k)
# it is the shift by log m = ln|m| + i arg m: climb ln|m| along the axis, turn arg m around it.
k = F(2)
ok = True
for _ in range(200):
    a, z = grnd(), grnd()
    m = (1 + k*a[0], k*a[1])
    lhs = gadd(gadd(gmul(m, z), a), (1/k, F(0)))
    rhs = gmul(m, gadd(z, (1/k, F(0))))
    ok &= lhs == rhs
    b = grnd(); mb = (1 + k*b[0], k*b[1])
    ok &= gnorm(gmul(m, mb)) == gnorm(m) * gnorm(mb)          # climbs add (exact, as |m|^2)
c = complex(1.03, 0.25)                                         # one element, repeated: a helix
w = [n * cmath.log(c) for n in range(1, 60)]
uw = [cmath.phase(c**n) for n in range(1, 60)]                  # turn read from the snapshot
ratio = [wi.imag / wi.real for wi in w]
ok &= max(ratio) - min(ratio) < 1e-12
chk("H2 in the polar view about the wall each law step is a climb ln|m| plus a turn arg m on a cylinder: (m z + a) + 1/k = m (z + 1/k) exactly, climbs add, and one repeated element traces a helix (equal turn per equal climb)",
    ok, "200 exact Gaussian-rational cases on dial 2; turn/climb ratio constant to 1e-12 over 59 steps")
R["H2"]["helix_turn_per_climb"] = ratio[0]

# H3: turning alone can never carry an arrow. The circle of turns closes up: q - 1 forward turns of 1/q of a
# circle equal one backward turn exactly; an irrational turn comes back near any backward step; and no
# half-plane rule that uses the angle survives composition on the cylinder.
i_ = (F(0), F(1))
ok_a = gmul(gmul(i_, i_), i_) == ginv(i_)
ok_b = all(abs((cmath.exp(2j*math.pi/q))**(q-1) - cmath.exp(-2j*math.pi/q)) < 1e-12 for q in (5, 7, 12))
th = 2*math.pi*(math.sqrt(5)-1)/2
back = (-th) % (2*math.pi)
nrec = next(n for n in range(1, 5000) if abs(((n*th) % (2*math.pi)) - back) < 0.01)
ok_c = nrec < 5000
ok_d = True
for deg in range(5, 360, 5):
    al = math.radians(deg)
    if abs(math.sin(al)) < 1e-9: continue
    # rule: cos(al)*climb + sin(al)*turn >= 0, turn taken in (-pi, pi]
    s = 1 if math.sin(al) > 0 else -1
    t = s * 0.9 * math.pi            # allowed: sin(al)*t > 0 with climb 0
    t2 = ((2*t + math.pi) % (2*math.pi)) - math.pi
    ok_d &= (math.sin(al)*t >= 0) and (math.sin(al)*t2 < 0)
chk("H3 turning alone carries no arrow: 3 quarter turns = 1 backward quarter turn exactly; (q-1) forward = 1 backward for q = 5, 7, 12; an irrational turn comes within 0.01 of a backward step; every half-plane rule that uses the angle breaks under composition",
    ok_a and ok_b and ok_c and ok_d, f"golden-ratio turn returns near one backward step after {nrec} forward steps; 70 angle rules all broken by two 0.9-pi turns")
R["H3"]["irrational_return_steps"] = nrec

# H4: the climb can carry an arrow, but the law does not choose it. S = {|m| >= 1} (steps that never climb
# down) is closed under the law; inside S the steps that can be undone without leaving S are exactly the pure
# turns |m| = 1; undoing maps S onto its mirror {|m| <= 1}. So "turning is the reversible part, climbing the
# one-way part" holds exactly, given one extra bit: which half.
ok = True; units = 0
for _ in range(3000):
    x, y = grnd(), grnd()
    if gnorm(x) == 0 or gnorm(y) == 0: continue
    if gnorm(x) >= 1 and gnorm(y) >= 1: ok &= gnorm(gmul(x, y)) >= 1
    ok &= (gnorm(x) >= 1) == (gnorm(ginv(x)) <= 1)
    if gnorm(x) >= 1 and gnorm(ginv(x)) >= 1:
        ok &= gnorm(x) == 1; units += 1
for (p, q) in ((3, 4), (5, 12), (8, 15), (7, 24)):          # exact unit turns from Pythagorean triples
    u = (F(p*p - q*q, p*p + q*q), F(2*p*q, p*p + q*q))
    ok &= gnorm(u) == 1 and gnorm(ginv(u)) == 1
chk("H4 the climb can carry an arrow but the law picks no side: S = {|m| >= 1} is closed under the law, its reversible part is exactly the pure turns |m| = 1, and undoing swaps S with its mirror {|m| <= 1}",
    ok, "3000 exact Gaussian-rational pairs; exact unit turns from Pythagorean triples are the only elements of S whose undo stays in S")

# H5: the wall gives no arrow. Steps toward the wall never reach it (it is infinitely many steps away, like
# infinity on the other side); the sign of k is only an orientation (a -> -a turns dial k into dial -k);
# and undoing swaps the wall's end of the cylinder with the far end.
k = F(1); c_ = F(-1, 3)                                          # lift 2/3: a step toward the wall
a = F(0); ok = True
for n in range(1, 201):
    a = comp(a, c_, k); ok &= a != -1/k and a > -1/k
for _ in range(300):
    kk = rq(); x, y = rq(), rq()
    ok &= comp(-x, -y, -kk) == -comp(x, y, kk)
gap_toward = abs(math.log(float(1 + k*c_))); gap_away = abs(math.log(float(1 + k*inv(c_, k))))
ok &= abs(gap_toward - gap_away) < 1e-15
chk("H5 the wall gives no arrow: 200 steps toward it never reach it, a step toward and its undo climb the same distance |ln m|, and a -> -a maps dial k to dial -k exactly (the side the wall sits on is a choice of orientation)",
    ok, f"a_200 = -1 + (2/3)^200 exactly; climb per step {gap_toward:.6f} both ways; 300 random dials")

# H6: what keeps the coil count. A snapshot of turns (the complex lift) forgets whole coils; the 2x2 spin lift
# of 0.4.4 keeps the count mod 2; a shear block (a law element at k = 1 on matrices) keeps the whole count.
# Rotation block + shear block is the screw, the helix as one affine map y = M x + b.
def cm(A, B): return [[gadd(gmul(A[i][0], B[0][j]), gmul(A[i][1], B[1][j])) for j in range(2)] for i in range(2)]
Z, ONE = (F(0), F(0)), (F(1), F(0))
half_c = (F(-1), F(0))                                           # complex lift of a half turn
half_su2 = [[(F(0), F(-1)), Z], [Z, (F(0), F(1))]]             # exp(-i pi sigma_z / 2) = -i sigma_z
half_shear = [[ONE, (F(1, 2), F(0))], [Z, ONE]]                # climb 1/2 coil per half turn
def pw(M, n, mul, one):
    r = one
    for _ in range(n): r = mul(r, M)
    return r
I2 = [[ONE, Z], [Z, ONE]]
snap = [pw(half_c, n, gmul, ONE) for n in (0, 2, 4)]
spin = [pw(half_su2, n, cm, I2) for n in (0, 2, 4)]
shr = [pw(half_shear, n, cm, I2) for n in (0, 2, 4)]
ok = snap[0] == snap[1] == snap[2]
ok &= spin[0] == spin[2] and spin[1] == [[(F(-1), F(0)), Z], [Z, (F(-1), F(0))]]
ok &= [s[0][1][0] for s in shr] == [0, 1, 2]
chk("H6 the snapshot of turns forgets whole coils, the spin lift keeps the count mod 2, and a shear block keeps every coil: 0, 1, 2 coils give lifts 1, 1, 1; I, -I, I; and climbs 0, 1, 2",
    ok, "exact Gaussian-integer matrices; the screw (turn block + shear block) is the helix as one map y = Mx + b")

# H7: the climb is the one-carrier entropy change of 4.4.19. A law step scales every area by |m|^2, so a blob's
# entropy moves by 2 ln|m|, twice the climb. Restricting to S is the same as saying no single step shrinks a blob.
k = F(1); ok = True
for _ in range(300):
    a = grnd(); m = (1 + k*a[0], k*a[1])
    P = [grnd() for _ in range(3)]
    Q = [gadd(gmul(m, p), a) for p in P]
    def area2(T): return (T[1][0]-T[0][0])*(T[2][1]-T[0][1]) - (T[2][0]-T[0][0])*(T[1][1]-T[0][1])
    ok &= area2(Q) == gnorm(m) * area2(P)
chk("H7 the climb is the single carrier's entropy change: every law step on the complex dial scales areas by exactly |m|^2, so a blob's entropy moves by 2 ln|m|; 'only climb up' is the same as 'no step shrinks a blob'",
    ok, "300 exact triangles; links the helix's climb to 4.4.19's log|M| bound")

# H8: the cone of causal order on the s = +1 rung. Split-complex lifts in null coordinates p = U + V, q = U - V
# multiply separately. The quarter {p >= 1, q >= 1} is closed, only the identity in it can be undone, and undoing
# swaps it with {p <= 1, q <= 1}: a future cone and a past cone, with nothing to say which is which.
ok = True
for _ in range(2000):
    p1, q1, p2, q2 = (F(random.randint(1, 400), random.randint(1, 400)) for _ in range(4))
    if p1 >= 1 and q1 >= 1 and p2 >= 1 and q2 >= 1: ok &= p1*p2 >= 1 and q1*q2 >= 1
    if p1 >= 1 and q1 >= 1 and 1/p1 >= 1 and 1/q1 >= 1: ok &= p1 == 1 and q1 == 1
    ok &= (p1 >= 1 and q1 >= 1) == (1/p1 <= 1 and 1/q1 <= 1)
chk("H8 on the s = +1 rung the law's null lines bound a cone of order: {p >= 1, q >= 1} is closed under the law, only the identity in it can be undone, and undoing swaps it with the past cone {p <= 1, q <= 1}",
    ok, "2000 exact random lifts; the law gives a two-nappe cone and no rule for which nappe is the future")

# ---------------------------------------------------------------- Question 2: c as the log's write speed?
# H9: velocities compose on the s rung by (v1 + v2)/(1 + s v1 v2) (0.4.4 D4). With s = 1/c^2: below c stays below c,
# c composed with anything is c (the same for every observer), and the value of c is a choice of units:
# v -> (2/3) v carries the s = 1/9 law (c = 3) onto the s = 1/4 law (c = 2) exactly.
def vadd(v1, v2, s): return (v1 + v2) / (1 + s*v1*v2)
s = F(1, 9); cc = F(3); ok = True
for _ in range(2000):
    v1 = F(random.randint(-2999, 2999), 1000); v2 = F(random.randint(-2999, 2999), 1000)
    ok &= abs(vadd(v1, v2, s)) < cc
    ok &= vadd(cc, v1, s) == cc and vadd(-cc, v1, s) == -cc
    lam = F(2, 3)
    ok &= lam * vadd(v1, v2, s) == vadd(lam*v1, lam*v2, F(1, 4))
chk("H9 the law fixes that light's speed is the same for every observer but not its value: on the s = 1/c^2 rung speeds below c compose to below c, c o v = c for every v, and rescaling v carries c = 3 onto c = 2 exactly",
    ok, "2000 exact pairs; the value of c is a unit choice, as the rung's dial rescales to its sign")

# A log that writes itself: a ring of cells, each tick appends one row. A cell's new entry is the law
# composition of its two neighbours' latest entries, composed with the undo of its own entry one row back:
#   L_i(t+1) = L_{i-1}(t) * L_{i+1}(t) * L_i(t-1)^-1   (lifts multiply, integers mod a prime: exact).
P = 1000003; N = 241; T = 110
def run(r0, r1, steps, mass=0):
    rows = [r0[:], r1[:]]
    for _ in range(steps):
        a, b = rows[-2], rows[-1]
        nxt = []
        for i in range(N):
            v = b[(i-1) % N] * b[(i+1) % N] % P * pow(a[i], P-2, P) % P
            if mass: v = v * pow(b[i], P-1-mass, P) % P        # extra law power: a mass term
            nxt.append(v)
        rows.append(nxt)
    return rows
r0 = [random.randint(1, P-1) for _ in range(N)]; r1 = [random.randint(1, P-1) for _ in range(N)]

# H10: the write rule is reversible (the log can be read back from any two rows), and a change spreads exactly
# one cell per tick: never faster, and the edge of the cone is always reached, toward the future and the past.
A = run(r0, r1, T)
B_rows = run(A[-1], A[-2], T)                                     # the same rule, the two last rows swapped
ok_rev = B_rows[-1] == r0 and B_rows[-2] == r1
r1p = r1[:]; mid = N // 2; r1p[mid] = r1p[mid] * 2 % P
Bp = run(r0, r1p, T)
ok_cone = True
for t in range(1, T + 2):
    diff = [i for i in range(N) if A[t][i] != Bp[t][i]]
    w = t - 1
    ok_cone &= all(abs(i - mid) <= w for i in diff) and (mid - w) in diff and (mid + w) in diff
# backward: change a cell in the last row and read the log back
Cb = run(A[-1], [x if j != mid else x * 2 % P for j, x in enumerate(A[-2])], T)
ok_back = True
for t in range(1, T + 2):
    diff = [i for i in range(N) if B_rows[t][i] != Cb[t][i]]
    ok_back &= all(abs(i - mid) <= t - 1 for i in diff) and (mid + t - 1) in diff
chk("H10 a log that writes one row per tick by the law, with its own undo, can be read back exactly from any two rows, and a change spreads exactly one cell per tick, filling the cone's edges, toward the future and toward the past",
    ok_rev and ok_cone and ok_back, f"ring of {N}, {T} ticks, mod {P}; swapping the last two rows and writing on returns rows 0 and 1 exactly")

# H11: that write rule is the wave equation. In log-lift it reads l(t+1) + l(t-1) = l_{i-1}(t) + l_{i+1}(t), the
# 1+1 wave equation at Courant number 1, whose solutions are exactly F(i - t) G(i + t): two signals running at the
# write speed, one each way, like the s = +1 rung's two null channels (H8). Checked both ways, exactly.
Fv = [random.randint(1, P-1) for _ in range(N)]; Gv = [random.randint(1, P-1) for _ in range(N)]
def fg(i, t): return Fv[(i - t) % N] * Gv[(i + t) % N] % P
rows = run([fg(i, 0) for i in range(N)], [fg(i, 1) for i in range(N)], T)
ok = all(rows[t][i] == fg(i, t) for t in range(T + 2) for i in range(N))
# and every square of four cells on null lines balances: L(i,t) L(i,t+2) = L(i-1,t+1) L(i+1,t+1)
ok &= all(A[t][i] * A[t+2][i] % P == A[t+1][(i-1) % N] * A[t+1][(i+1) % N] % P for t in range(T) for i in range(N))
chk("H11 the reversible write rule is the wave equation at Courant number 1: every product F(i-t)G(i+t) solves it exactly, and every null square of its solutions balances, so all content runs along the cone at exactly the write speed",
    ok, "two signals, one each way, at one cell per tick; nothing slower and nothing faster")

# H12: what is inside the cone. Without mass, a one-cell change leaves a flat plateau inside the cone (its ratio to
# the unchanged log is the same on every cell it reaches): two steps riding the edges at the write speed, as
# d'Alembert's solution says. With a mass term (one more law power of the cell's own entry) the front still moves
# at exactly one cell per tick and the rule stays reversible, but the plateau breaks up and null squares stop
# balancing: content now also travels inside the cone, slower than the write speed.
def ratios(X, Y, t): return {Y[t][i] * pow(X[t][i], P-2, P) % P for i in range(N) if X[t][i] != Y[t][i]}
plateau = all(ratios(A, Bp, t) == {2} for t in range(2, T + 2))
M0 = run(r0, r1, T, mass=1); M1 = run(r0, r1p, T, mass=1)
ok_front = True
for t in range(1, T + 2):
    diff = [i for i in range(N) if M0[t][i] != M1[t][i]]
    ok_front &= all(abs(i - mid) <= t - 1 for i in diff) and (mid + t - 1) in diff and (mid - t + 1) in diff
bad = sum(M0[t][i] * M0[t+2][i] % P != M0[t+1][(i-1) % N] * M0[t+1][(i+1) % N] % P for t in range(T) for i in range(N))
nrat = len(ratios(M0, M1, 60))
ok_back_m = run(M0[-1], M0[-2], T, mass=1)[-1] == r0
chk("H12 inside the cone: without mass a one-cell change leaves a flat plateau (ratio 2 on every cell it reaches) carried by its two edges; with a mass term the rule stays reversible and the front still moves exactly one cell per tick, but the plateau breaks up: the write speed is a limit, not the only speed",
    plateau and ok_front and bad > 0 and nrat > 10 and ok_back_m, f"massless: one ratio on every tick; massive: {nrat} different ratios at t = 60, null squares unbalanced {bad} of {T*N}")
R["H12"]["massive_distinct_ratios_t60"] = nrat

n_pass = sum(v["pass"] for v in R.values())
print(f"{n_pass} of {len(R)} pass")
json.dump(R, open("results.json", "w"), indent=1, default=str)
