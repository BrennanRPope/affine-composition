"""Checks for page 4.4.30: does the append-only log follow from the axioms?

Axiom 5 (flagged) writes each cell's next entry from its last two:
    next = cur + mu*(cur - prev) + pull(cur)
Here the pull is the sync of axiom 3 on a ring of clocks, kappa * sum sin(theta_j - theta_i)
over the two neighbours (and a straight-line pull for the exact checks). About 2 s.
"""
from fractions import Fraction as Fr
import math
import random
import numpy as np

results = []


def check(name, ok, detail):
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'} {name}: {detail}")


N, KAPPA = 32, 0.3


def pull(c):
    return KAPPA * (np.sin(np.roll(c, 1) - c) + np.sin(np.roll(c, -1) - c))


def write(mu, prev, cur):
    return cur + mu * (cur - prev) + pull(cur)


def read_back(mu, cur, nxt):
    return cur + (cur - nxt + pull(cur)) / mu


def run(mu, prev, cur, n):
    for _ in range(n):
        prev, cur = cur, write(mu, prev, cur)
    return prev, cur


def run_back(mu, cur, nxt, n):
    for _ in range(n):
        cur, nxt = read_back(mu, cur, nxt), cur
    return cur, nxt


rng = np.random.default_rng(20261203)
# a calm start (clocks close to agreeing) and a scrambled one (random turns)
p0 = rng.normal(0, 0.1, N)
c0 = p0 + rng.normal(0, 0.02, N)
q0 = rng.uniform(-math.pi, math.pi, N)
d0 = q0 + rng.normal(0, 0.05, N)

# A1: no loss (mu = 1, Verlet): 1000 steps forward and 1000 back give the start to rounding
a, b = run(1.0, p0, c0, 1000)
pb, cb = run_back(1.0, a, b, 1000)
err1 = max(abs(pb - p0).max(), abs(cb - c0).max())
check("A1 lossless write reads back", err1 < 1e-8, f"mu = 1, 32 clocks, 1000 steps there and back, worst error {err1:.1e}")

# A2: exact arithmetic, lossy dial mu = 9/10, straight-line sync pull: the start comes back exactly
mu = Fr(9, 10)
k = Fr(3, 10)
random.seed(4430)
P = [Fr(random.randint(-50, 50), 7) for _ in range(12)]
C = [Fr(random.randint(-50, 50), 7) for _ in range(12)]


def lin_pull(c):
    n = len(c)
    return [k * (c[i - 1] + c[(i + 1) % n] - 2 * c[i]) for i in range(n)]


def wr(prev, cur):
    f = lin_pull(cur)
    return [cur[i] + mu * (cur[i] - prev[i]) + f[i] for i in range(len(cur))]


def rb(cur, nxt):
    f = lin_pull(cur)
    return [cur[i] + (cur[i] - nxt[i] + f[i]) / mu for i in range(len(cur))]


x, y = P, C
for _ in range(40):
    x, y = y, wr(x, y)
for _ in range(40):
    x, y = rb(x, y), x
check("A2 lossy write reads back exactly", x == P and y == C,
      "mu = 9/10, 12 cells, exact fractions, 40 steps there and back: the start returns exactly")

# A3: the wall: mu = 0 forgets the entry before (two different pasts, same next)
n0 = write(0.0, p0, c0)
n1 = write(0.0, p0 + 1.0, c0)
check("A3 mu = 0 erases", np.array_equal(n0, n1), "mu = 0 (x = 1, plain sync): two pasts 1 apart in every cell write the same next")

# A4: time reversal: reading back is an axiom-5 write with dial 1/mu and the pull scaled by 1/mu
mu4 = 0.8
a, b = run(mu4, p0, c0, 30)
cur, nxt = a, b
back_rb = read_back(mu4, cur, nxt)
back_wr = cur + (1 / mu4) * (cur - nxt) + (1 / mu4) * pull(cur)
check("A4 the backward film is a write with dial 1/mu", np.allclose(back_rb, back_wr, atol=1e-13),
      "read-back at mu = 0.8 equals an axiom-5 write with memory dial 1.25 and pull x 1.25")


# A5: volume: the step's Jacobian on all 32 clocks (sine pull, not straight) has determinant mu^32
def jac(mu, cur):
    # d(next)/d(prev) = -mu I ; d(next)/d(cur) = (1 + mu) I + d pull
    dp = np.zeros((N, N))
    l, r = np.roll(cur, 1) - cur, np.roll(cur, -1) - cur
    for i in range(N):
        dp[i, i] = -KAPPA * (math.cos(l[i]) + math.cos(r[i]))
        dp[i, (i - 1) % N] += KAPPA * math.cos(l[i])
        dp[i, (i + 1) % N] += KAPPA * math.cos(r[i])
    J = np.zeros((2 * N, 2 * N))
    J[:N, N:] = np.eye(N)
    J[N:, :N] = -mu * np.eye(N)
    J[N:, N:] = (1 + mu) * np.eye(N) + dp
    return J


ok5, worst = True, 0.0
for mu5 in (1.0, 0.9, 0.5):
    s, ld = np.linalg.slogdet(jac(mu5, c0))
    want = N * math.log(mu5)
    worst = max(worst, abs(ld - want))
    ok5 &= abs(ld - want) < 1e-9
check("A5 each step squeezes the record by mu per clock", ok5,
      f"ln|det| of the 64x64 step = 32 ln mu for mu = 1, 0.9, 0.5 with the sine sync pull (worst miss {worst:.1e})")


# A6: read-back cost grows with steps when mu < 1, by ln(1/mu) per clock per step; flat when mu = 1
def volume_log(mu, n):
    tot, a, b = 0.0, p0.copy(), c0.copy()
    for _ in range(n):
        tot += np.linalg.slogdet(jac(mu, b))[1]
        a, b = b, write(mu, a, b)
    return tot


rows = []
for mu6 in (1.0, 0.95, 0.9):
    for n in (10, 40):
        bits = abs(volume_log(mu6, n)) / math.log(2)
        rows.append((mu6, n, bits))
ok6 = all(abs(b - n * N * math.log2(1 / m)) < 1e-6 for m, n, b in rows)
desc = "; ".join(f"mu {m}: {b:.0f} bits after {n}" for m, n, b in rows)
check("A6 read-back cost in bits = steps x clocks x log2(1/mu)", ok6, desc)


# A7: in floating point the cost shows as lost digits: read back from a slightly wrong present
def echo(mu, n, p=None, c=None):
    p = p0 if p is None else p
    c = c0 if c is None else c
    a, b = run(mu, p, c, n)
    pb, _ = run_back(mu, a + 1e-12, b, n)
    return float(abs(pb - p).max())


e_l = [echo(1.0, n) for n in (25, 100)]
e_9 = [echo(0.9, n) for n in (25, 100)]
check("A7 from a calm start a lossy log gets harder to read back the longer it runs; a lossless one doesn't",
      e_9[1] > 10 * e_9[0] and e_l[1] < 10 * e_l[0],
      f"error 1e-12 in the present: mu = 1 reads back to {e_l[0]:.0e} after 25 steps and {e_l[1]:.0e} after 100; "
      f"mu = 0.9 to {e_9[0]:.0e} and {e_9[1]:.0e}")

# A8: a miss for "only mu < 1 makes reading back hard": from a scrambled start the lossless net is chaotic,
# so a tiny error in the present also grows fast (a Loschmidt echo), and by A4 at mu = 1 the backward film is the
# same write, so it grows the same way toward the past: hard, but no direction
e_s = [echo(1.0, n, q0, d0) for n in (25, 100)]
check("A8 a lossless scrambled net is hard to read back too, the same both ways", e_s[1] > 1e3 * e_s[0],
      f"mu = 1, random turns: error 1e-12 in the present reads back to {e_s[0]:.0e} after 25 steps and {e_s[1]:.0e} after 100 "
      "(by A4 the backward film at mu = 1 is the same write, so the past is as hard as the future)")

print(f"\n{sum(results)} of {len(results)} checks pass")
raise SystemExit(0 if all(results) else 1)
