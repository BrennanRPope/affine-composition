"""4.4.29.32.1.2 No shared zero: checks.

A turn T that doesn't care where a cell's zero sits, T(c*v) = c*T(v) for every c (slopes multiply, so moving the zero
by c multiplies the slope by c), is multiplication by the fixed value T(1). Lean proves it for any set with an
identity. Here: brute force on finite groups (grainy, no smoothness), and numbers for the misses.
"""
import cmath
import itertools
import random

random.seed(1)
ok = True


def check(name, cond):
    global ok
    ok = ok and cond
    print(("PASS " if cond else "FAIL ") + name)


# 1. Finite groups: count every map T: G -> G that commutes with moving the zero by every element of a subgroup H.
def units_mod(n):
    return [a for a in range(1, n) if gcd(a, n) == 1]


def gcd(a, b):
    while b:
        a, b = b, a % b
    return a


def count_rezero_maps(G, H, mul):
    cnt = 0
    mults = 0
    for images in itertools.product(G, repeat=len(G)):
        T = dict(zip(G, images))
        if all(T[mul(c, v)] == mul(c, T[v]) for c in H for v in G):
            cnt += 1
            if any(all(T[v] == mul(v, t) for v in G) for t in G):
                mults += 1
    return cnt, mults


for n in (5, 7, 9):
    G = units_mod(n)
    mul = lambda a, b, n=n: a * b % n
    cnt, mults = count_rezero_maps(G, G, mul)
    check(f"units mod {n} (order {len(G)}): zero moved by every value -> {cnt} maps, all {mults} multiplications",
          cnt == len(G) == mults)
    H = [1, n - 1]  # zero moved only by +-1
    cnt, mults = count_rezero_maps(G, H, mul)
    expect = len(G) ** (len(G) // 2)
    check(f"units mod {n}: zero moved only by +-1 -> {cnt} maps (|G|^(|G|/2) = {expect}), only {mults} multiplications",
          cnt == expect and mults == len(G))

# 2. Built turns that care where the zero sits: on slopes the square and cube.
for d in (2, 3):
    c, v = complex(1.3, 0.4), complex(-0.2, 0.9)
    lhs, rhs = (c * v) ** d, c * v ** d
    check(f"power {d}: moving the zero then turning differs from turning then moving (|gap| = {abs(lhs - rhs):.3f})",
          abs(lhs - rhs) > 1e-6)

# 3. Multiplication by t never cares.
t = complex(0.6, -1.1)
worst = max(abs(t * c * v - c * (t * v)) for c, v in
            ((complex(random.gauss(0, 1), random.gauss(0, 1)), complex(random.gauss(0, 1), random.gauss(0, 1)))
             for _ in range(1000)))
check(f"multiplication by t commutes with every move of the zero (worst gap {worst:.1e})", worst < 1e-12)

# 4. Escapes when the zero may move only by some values.
conj = lambda z: z.conjugate()
worst_r = max(abs(conj(r * v) - r * conj(v)) for r, v in ((random.gauss(0, 1), complex(random.gauss(0, 1), random.gauss(0, 1))) for _ in range(500)))
c = complex(0, 1)
v = complex(1, 0.5)
check(f"conjugation: commutes with real moves (worst {worst_r:.1e}), not with i (gap {abs(conj(c * v) - c * conj(v)):.2f})",
      worst_r < 1e-12 and abs(conj(c * v) - c * conj(v)) > 1e-6)

g = 0.8
kerr = lambda z: z * cmath.exp(1j * g * abs(z) ** 2)
worst_p = max(abs(kerr(cmath.exp(1j * th) * v) - cmath.exp(1j * th) * kerr(v)) for th, v in
              ((random.uniform(0, 6.3), complex(random.gauss(0, 1), random.gauss(0, 1))) for _ in range(500)))
s = 1.7
gap_s = abs(kerr(s * v) - s * kerr(v))
check(f"Kerr turn z*exp(i g|z|^2): commutes with phase moves (worst {worst_p:.1e}), not with a size move (gap {gap_s:.2f})",
      worst_p < 1e-12 and gap_s > 1e-6)

print("ALL PASS" if ok else "SOME FAIL")
