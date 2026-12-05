"""4.4.29.32.1.3 One joint zero: checks for the page's claims (see README.md).

1. Cells of numbers mod p: every joint J(a, b) that moves its one zero with either cell's re-zero,
   J(c·a, b) = c·J(a, b) and J(a, d·b) = d·J(a, b), is a·b·J(1, 1) (brute force over all maps, p = 2, 3).
2. The side-by-side pair (a, b) fails that and passes the two-zero version.
3. Complex cells: rho_n(z) = |z|·(z/|z|)^n multiplies for every n, keeps every real number exactly when n is odd,
   and adds only for n = 1 and n = -1 (the value and its conjugate).
"""
import cmath
import itertools
import random

ok = True


def check(name, cond):
    global ok
    print(("PASS " if cond else "FAIL ") + name)
    ok = ok and cond


# 1. brute force
for p in (2, 3):
    pairs = [(a, b) for a in range(p) for b in range(p)]
    passing = []
    for vals in itertools.product(range(p), repeat=len(pairs)):
        J = dict(zip(pairs, vals))
        if all(J[(c * a % p, b)] == c * J[(a, b)] % p and J[(a, c * b % p)] == c * J[(a, b)] % p
               for c in range(p) for (a, b) in pairs):
            passing.append(J)
    check(f"mod {p}: {len(passing)} joints pass, one per value of J(1,1)", len(passing) == p)
    check(f"mod {p}: each is a*b*J(1,1)",
          all(J[(a, b)] == a * b * J[(1, 1)] % p for J in passing for (a, b) in pairs))

# 2. the pair
pair = lambda a, b: (a, b)
check("pair fails one joint zero: J(2,1) != 2*J(1,1)", pair(2, 1) != tuple(2 * x for x in pair(1, 1)))
check("pair keeps two zeros: J(c a, d b) = (c J1, d J2)",
      all(pair(c * a, d * b) == (c * a, d * b) for c in range(-3, 4) for d in range(-3, 4)
          for a in range(-3, 4) for b in range(-3, 4)))

# 3. complex placements
random.seed(1)


def rho(n, z):
    if z == 0:
        return 0
    r = abs(z)
    return r * (z / r) ** n


zs = [complex(random.uniform(-2, 2), random.uniform(-2, 2)) for _ in range(200)]
for n in range(-5, 6):
    if n == 0:
        continue
    mult = all(abs(rho(n, z * w) - rho(n, z) * rho(n, w)) < 1e-9 for z, w in zip(zs, zs[1:]))
    reals = all(abs(rho(n, complex(t, 0)) - t) < 1e-12 for t in (-3.0, -1.0, -0.5, 0.5, 2.0))
    adds = all(abs(rho(n, z + w) - rho(n, z) - rho(n, w)) < 1e-9 for z, w in zip(zs, zs[1:]))
    check(f"n={n:+d}: multiplies", mult)
    check(f"n={n:+d}: keeps reals is {reals}, expected {n % 2 == 1}", reals == (n % 2 == 1))
    check(f"n={n:+d}: adds is {adds}, expected {abs(n) == 1}", adds == (abs(n) == 1))

check("n=3 witness: rho(1+i) = -1+i, rho(1)+rho(i) = 1-i",
      abs(rho(3, 1 + 1j) - (-1 + 1j)) < 1e-12 and abs(rho(3, 1) + rho(3, 1j) - (1 - 1j)) < 1e-12)

print("ALL PASS" if ok else "SOME FAILED")
