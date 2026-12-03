"""Checks for page 7.2.11: the Fourier transform from the operation a o_k b = a + b + k*a*b.

The log ruler tau(a) = ln(1 + k*a)/k turns the operation into adding on the side of the wall -1/k that holds 0.
The waves are chi_w(a) = (1 + k*a)^(i*w/k) = exp(i*w*tau(a)), the even weighting is da/(1 + k*a), and the
transform is F(w) = integral of f(a) * conj(chi_w(a)) da/(1 + k*a). With m = 1 + k*a it is the Mellin transform.
F1-F6 are the continuous transform; F7-F10 are the finite cousin at k = 1 mod a prime and its quantum version.
About 20 s.
"""
import math
import cmath
import warnings
import numpy as np
from scipy.integrate import quad

warnings.filterwarnings("ignore")   # quad's accuracy notes near the wall; each check tests its own result

results = []


def check(name, ok, detail):
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'} {name}: {detail}")


def op(k, a, b):
    return a + b + k * a * b


def tau(k, a):
    return a if k == 0 else math.log1p(k * a) / k


# F1: the log ruler turns the operation into adding, on the side of the wall holding 0, for k of either sign
rng = np.random.default_rng(7)
worst = 0.0
for k in (-0.8, -0.3, 0.2, 0.5, 2.0):
    w = -1 / k
    for _ in range(200):
        # draw a and b on the side of the wall holding 0 (1 + k*a > 0)
        a, b = (rng.uniform(-0.95, 3) / abs(k) for _ in range(2))
        if 1 + k * a <= 0 or 1 + k * b <= 0:
            continue
        worst = max(worst, abs(tau(k, op(k, a, b)) - tau(k, a) - tau(k, b)))
check("F1 the log ruler ln(1 + k*a)/k turns the operation into adding", worst < 1e-12,
      f"k = -0.8, -0.3, 0.2, 0.5, 2, 1000 random pairs on the side of the wall holding 0, worst miss {worst:.1e}")

# F2: the even weighting da/(1 + k*a) is kept by sliding (Haar measure)
k = 0.5
lo = -1 / k


def h(a):
    return max(1 + k * a, 0.0) ** 2 * math.exp(-a * a)


def mu(a):
    return 1 / (1 + k * a)


misses = []
for b in (-0.9, 0.7, 3.0):
    I1 = quad(lambda a: h(op(k, a, b)) * mu(a), lo, 60, limit=400)[0]
    I2 = quad(lambda a: h(a) * mu(a), lo, 60, limit=400)[0]
    misses.append(abs(I1 - I2))
check("F2 the weighting da/(1 + k*a) is the same after sliding by any b", max(misses) < 1e-9,
      f"k = 0.5, slides b = -0.9, 0.7, 3: integrals of h(a o b) and h(a) agree to {max(misses):.0e}")


# F3: the convolution rule: the transform of the operation's convolution is the product of the transforms
def fade(a):
    return max(1 + k * a, 0.0) ** 2


def f(a):
    return fade(a) * math.exp(-(a - 0.3) ** 2)


def g(a):
    return fade(a) * math.exp(-2 * (a + 0.2) ** 2)


def inv(a):
    return -a / (1 + k * a)


def conv(c):
    return quad(lambda a: f(a) * g(op(k, c, inv(a))) * mu(a), lo, 20, limit=400)[0]


def transform(F, w, top=20):
    re = quad(lambda a: F(a) * math.cos(w * tau(k, a)) * mu(a), lo, top, limit=400)[0]
    im = quad(lambda a: -F(a) * math.sin(w * tau(k, a)) * mu(a), lo, top, limit=400)[0]
    return complex(re, im)


cs = np.linspace(lo + 1e-9, 20, 3001)
cv = np.array([conv(c) for c in cs])


def C(a):
    return float(np.interp(a, cs, cv, left=0.0, right=0.0))


rel = []
for w in (0.0, 0.8, 2.0, 4.0):
    lhs, rhs = transform(C, w), transform(f, w) * transform(g, w)
    rel.append(abs(lhs - rhs) / abs(rhs))
check("F3 the transform turns the operation's convolution into a product", max(rel) < 1e-4,
      f"k = 0.5, waves w = 0, 0.8, 2, 4: transform of f * g against the product of transforms, worst relative miss "
      f"{max(rel):.1e} (the convolution is sampled at 3001 points)")

# F4: with m = 1 + k*a the transform is the Mellin transform at s = -i*w/k
w = 0.8
s = -1j * w / k


def G(m):
    return f((m - 1) / k)


mel = complex(quad(lambda m: (G(m) * m ** (s - 1)).real, 0, 30, limit=400)[0],
              quad(lambda m: (G(m) * m ** (s - 1)).imag, 0, 30, limit=400)[0]) / k
direct = transform(f, w)
check("F4 the transform is the Mellin transform of f read on the slope m = 1 + k*a", abs(mel - direct) < 1e-9,
      f"k = 0.5, w = 0.8: Mellin at s = -iw/k, divided by k, {mel.real:.6f}{mel.imag:+.6f}i; direct "
      f"{direct.real:.6f}{direct.imag:+.6f}i")

# F5: as k -> 0 the transform becomes the ordinary Fourier transform
fk = lambda a: math.exp(-(a - 0.3) ** 2)
ordinary = complex(quad(lambda a: fk(a) * math.cos(1.5 * a), -20, 20)[0], -quad(lambda a: fk(a) * math.sin(1.5 * a), -20, 20)[0])
gaps = []
for kk in (0.1, 0.01, 0.001):
    lo_k = -1 / kk
    tk = lambda a: math.log1p(kk * a) / kk
    val = complex(quad(lambda a: fk(a) * math.cos(1.5 * tk(a)) / (1 + kk * a), max(lo_k, -20), 20, limit=400)[0],
                  -quad(lambda a: fk(a) * math.sin(1.5 * tk(a)) / (1 + kk * a), max(lo_k, -20), 20, limit=400)[0])
    gaps.append(abs(val - ordinary))
check("F5 at k = 0 it is the ordinary Fourier transform", gaps[0] > gaps[1] > gaps[2] and gaps[2] < 1e-3,
      f"Gaussian at w = 1.5: gap to the ordinary transform {gaps[0]:.1e}, {gaps[1]:.1e}, {gaps[2]:.1e} at "
      "k = 0.1, 0.01, 0.001")

# F6: the horizon miss. A function that doesn't fade at the wall has no finite weight there: the integral
# up to wall + eps grows like (f(wall)/k) * ln(1/eps). A function that fades settles.
eps = [10.0 ** -n for n in range(2, 10, 2)]
raw = lambda a: math.exp(-(a - 0.3) ** 2)
grow = [quad(lambda a: raw(a) * mu(a), lo + e, 20, limit=400, points=[lo + 2 * e])[0] for e in eps]
settle = [quad(lambda a: f(a) * mu(a), lo + e, 20, limit=400)[0] for e in eps]
slope = (grow[-1] - grow[-2]) / (math.log(1 / eps[-1]) - math.log(1 / eps[-2]))
want = raw(lo) / k
check("F6 the miss kept: a function that doesn't fade at the wall has infinite weight (the wall is a horizon)",
      abs(slope - want) < 0.01 * want and abs(settle[-1] - settle[0]) < 1e-6,
      f"k = 0.5, cut-off eps = 1e-2 ... 1e-8 from the wall: the non-fading integral climbs {grow[0]:.4f} -> "
      f"{grow[-1]:.4f}, slope per ln(1/eps) near the wall {slope:.5f} against f(wall)/k = {want:.5f}; the fading one stays at "
      f"{settle[-1]:.6f}")


# F7: the finite cousin. At k = 1 mod a prime p, adding 1 turns the operation into multiplication mod p;
# the p - 1 elements off the wall p - 1 form a cycle of p - 1 steps
def primes(n):
    return [q for q in range(2, n) if all(q % d for d in range(2, int(q ** 0.5) + 1))]


bad = []
for p in primes(60):
    lift_ok = all((1 + (a + b + a * b) % p) % p == (1 + a) * (1 + b) % p for a in range(p) for b in range(p))
    wall_ok = all((p - 1 + b + (p - 1) * b) % p == p - 1 for b in range(p))
    full = [a for a in range(p - 1) if len({(pow(1 + a, n, p) - 1) % p for n in range(1, p)}) == p - 1]
    if not (lift_ok and wall_ok and full):
        bad.append(p)
check("F7 at k = 1 mod a prime p the operation off the wall is a cycle of p - 1 steps", not bad,
      f"every prime below 60: the lift holds for every pair, p - 1 absorbs everything, and some element's steps "
      f"visit all p - 1 others (failures: {bad or 'none'})")


# F8: the operation's discrete transform turns its convolution mod p into a product
def tables(p):
    gen = next(a for a in range(p - 1) if len({(pow(1 + a, n, p) - 1) % p for n in range(1, p)}) == p - 1)
    log = {(pow(1 + gen, n, p) - 1) % p: n for n in range(p - 1)}   # the discrete log
    return gen, log


p = 13
gen, log = tables(p)
N = p - 1
off = list(range(p - 1))
W = np.array([[cmath.exp(-2j * math.pi * j * log[a] / N) for a in off] for j in range(N)])   # waves
fv, gv = rng.normal(size=N) + 1j * rng.normal(size=N), rng.normal(size=N) + 1j * rng.normal(size=N)
cv13 = np.zeros(N, complex)
for i, a in enumerate(off):
    for j2, b in enumerate(off):
        cv13[(a + b + a * b) % p] += fv[i] * gv[j2]
miss8 = np.max(np.abs(W @ cv13 - (W @ fv) * (W @ gv)))
check("F8 mod 13, the transform built on the operation turns its convolution into a product", miss8 < 1e-10,
      f"random complex f, g on the 12 elements off the wall; waves from the discrete log of the generator {gen}; "
      f"worst miss {miss8:.1e}")

# F9: the waves are the multiplicative (Dirichlet) characters mod p read on 1 + a, and they are orthogonal
orth = np.max(np.abs(W @ W.conj().T - N * np.eye(N)))
mult = max(abs(W[j, op(1, a, b) % p] - W[j, a] * W[j, b]) for j in range(N) for a in off for b in off)
check("F9 the waves are characters (chi(a o b) = chi(a) chi(b)) and orthogonal", orth < 1e-10 and mult < 1e-12,
      f"mod 13: worst character miss {mult:.0e}, worst orthogonality miss {orth:.0e}")

# F10: the quantum version. Normalised, the transform is unitary, and it is the standard quantum Fourier
# transform on 12 states after relabelling the basis by the discrete log (a permutation)
U = W / math.sqrt(N)
unit = np.max(np.abs(U @ U.conj().T - np.eye(N)))
Q = np.array([[cmath.exp(-2j * math.pi * j * n / N) for n in range(N)] for j in range(N)]) / math.sqrt(N)
P = np.zeros((N, N))
for a in off:
    P[log[a], a] = 1        # state |a> goes to |log(a)>
relabel = np.max(np.abs(U - Q @ P))
check("F10 the quantum version is unitary and is the standard QFT after relabelling by the discrete log", unit < 1e-12 and relabel < 1e-12,
      f"mod 13: worst unitarity miss {unit:.0e}; worst miss against QFT x relabelling {relabel:.0e} (the relabelling is "
      "the discrete log, which Shor's algorithm finds)")

print(f"\n{sum(results)} of {len(results)} checks pass")
raise SystemExit(0 if all(results) else 1)
