"""Short-seed writers made of law steps, and the tests that try to tell them from a strong reference.

The law step a ∘ₖ x = a + x + k·a·x is the line y = m·x + b with m = 1 + k·a and b = a.  Run on whole numbers
mod 2^w it is a linear congruential generator (LCG): x ← m·x + a mod 2^w.  Conversely every LCG with an odd
increment a is a law step, on the dial k = (m − 1)·a⁻¹ mod 2^w (Lean: `lcg_is_law`).  So the oldest seeded
random-number generator in computing is the law composed with itself, and its seed is the starting x: w bits.

Writers (each returns a numpy array of 0/1 bits):
  law_lcg(w, seed, nbits)   x ← a ∘ₖ x mod 2^w, bit = top bit of x            (seed: w bits)
  law_square(seed, nbits)   x ← x ∘₁ x mod N, i.e. (1 + x) is squared: Blum–Blum–Shub in the law's coordinate,
                            bit = low bit of 1 + x                          (seed: about 32 bits, N < 2^32)
  reference(key, nbits)     SHA-256 in counter mode, the strong reference
All are computed in independent blocks (each block's start reached by jumping ahead), so numpy does the work.
"""
import hashlib
import math
import numpy as np

# ---------- the writers ----------

MMIX_M, MMIX_A = 6364136223846793005, 1442695040888963407        # Knuth's MMIX LCG; a is odd


def law_constants(w):
    """(m, a, k) for the full-period law LCG mod 2^w: a odd, k = 4, m = 1 + 4a (Hull–Dobell); 64 bits uses MMIX."""
    M = 1 << w
    if w == 64:
        m, a = MMIX_M, MMIX_A
    else:
        a = (int(M * (math.sqrt(5) - 1) / 2) | 1) % M
        m = (1 + 4 * a) % M
    k = ((m - 1) * pow(a, -1, M)) % M
    return m, a, k


def affine_pow(m, b, n, M):
    """The line y = m x + b composed with itself n times, mod M (square and multiply on (m, b))."""
    rm, rb = 1, 0
    while n:
        if n & 1:
            rm, rb = (m * rm) % M, (m * rb + b) % M
        m, b = (m * m) % M, (m * b + b) % M
        n >>= 1
    return rm, rb


def law_lcg(w, seed, nbits, lanes=1024):
    M = 1 << w
    m, a, _ = law_constants(w)
    L = -(-nbits // lanes)
    jm, jb = affine_pow(m, a, L, M)                       # jump of one block
    starts, x = [], seed % M
    for _ in range(lanes):
        starts.append(x)
        x = (jm * x + jb) % M
    out = np.empty((lanes, L), dtype=np.uint8)
    if w == 64:
        v = np.array(starts, dtype=np.uint64)
        mm, aa = np.uint64(m), np.uint64(a)
        with np.errstate(over="ignore"):
            for t in range(L):
                out[:, t] = (v >> np.uint64(63)).astype(np.uint8)
                v = v * mm + aa                           # wraps mod 2^64: exactly the law step
    else:
        v = np.array(starts, dtype=np.uint64)
        mm, aa, mask = np.uint64(m), np.uint64(a), np.uint64(M - 1)
        with np.errstate(over="ignore"):
            for t in range(L):
                out[:, t] = ((v >> np.uint64(w - 1)) & np.uint64(1)).astype(np.uint8)
                v = (v * mm + aa) & mask
    return out.reshape(-1)[:nbits]


BBS_P, BBS_Q = 64007, 60647          # both prime and 3 mod 4, (p-1)/2 and (p-3)/4 prime too (long cycles); N < 2^32


def law_square(seed, nbits, lanes=1024):
    N = BBS_P * BBS_Q
    lam = math.lcm(BBS_P - 1, BBS_Q - 1)
    y0 = pow(seed % N or 3, 2, N)                          # start on a square, as Blum–Blum–Shub does
    L = -(-nbits // lanes)
    starts = [pow(y0, pow(2, j * L, lam), N) for j in range(lanes)]
    v = np.array(starts, dtype=np.uint64)
    out = np.empty((lanes, L), dtype=np.uint8)
    n = np.uint64(N)
    for t in range(L):
        out[:, t] = (v & np.uint64(1)).astype(np.uint8)   # low bit of y = 1 + x
        v = (v * v) % n                                    # y ← y², i.e. x ← x ∘₁ x
    return out.reshape(-1)[:nbits]


def reference(key, nbits):
    nbytes = -(-nbits // 8)
    buf = b"".join(hashlib.sha256(key + i.to_bytes(8, "big")).digest() for i in range(-(-nbytes // 32)))
    return np.unpackbits(np.frombuffer(buf[:nbytes], dtype=np.uint8))[:nbits]


# ---------- growing causal sets from a bit stream ----------

def grow(bits, n, sets):
    """Transitive percolation at p = 1/4: element j links to each earlier i when two fresh bits are both 1.
    Returns, per set, (relations, links, N1, N2, N3, longest chain, Myrheim–Meyer dimension)."""
    pairs = n * (n - 1) // 2
    need = 2 * pairs * sets
    b = bits[:need].reshape(sets, pairs, 2)
    link = (b[:, :, 0] & b[:, :, 1]).astype(bool)
    stats = []
    for s in range(sets):
        lk = link[s]
        past = [0] * n
        h = [1] * n
        q = 0
        for j in range(n):
            P = 0
            for i in range(j):
                if lk[q]:
                    P |= past[i] | (1 << i)
                q += 1
            past[j] = P
        fut = [0] * n
        for j in range(n):
            P = past[j]
            while P:
                low = P & -P
                fut[low.bit_length() - 1] |= 1 << j
                P ^= low
        R = sum(bin(p).count("1") for p in past)
        ab = [0, 0, 0, 0]
        for j in range(n):
            P = past[j]
            best = 0
            while P:
                low = P & -P
                i = low.bit_length() - 1
                c = bin(fut[i] & past[j]).count("1")
                if c < 4:
                    ab[c] += 1
                if h[i] > best:
                    best = h[i]
                P ^= low
            h[j] = best + 1
        stats.append((R, ab[0], ab[1], ab[2], ab[3], max(h), mm_dimension(R / pairs)))
    return np.array(stats, dtype=float)


STAT_NAMES = ["relations", "links", "N1", "N2", "N3", "longest chain", "Myrheim–Meyer dimension"]


def mm_dimension(r):
    """Solve r = Γ(d+1)Γ(d/2) / (2Γ(3d/2)) for d (the ordering fraction of a d-dimensional sprinkling)."""
    if r >= 1:
        return 1.0
    if r <= 0:
        return 10.0
    f = lambda d: math.exp(math.lgamma(d + 1) + math.lgamma(d / 2) - math.lgamma(1.5 * d)) / 2
    lo, hi = 1.0, 10.0
    for _ in range(50):
        mid = (lo + hi) / 2
        if f(mid) > r:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


# ---------- tests ----------

def ks_p(x, y):
    """Two-sample Kolmogorov–Smirnov p-value (asymptotic; conservative for whole-number data)."""
    x, y = np.sort(x), np.sort(y)
    allv = np.concatenate([x, y])
    D = np.max(np.abs(np.searchsorted(x, allv, side="right") / len(x) - np.searchsorted(y, allv, side="right") / len(y)))
    ne = len(x) * len(y) / (len(x) + len(y))
    lam = (math.sqrt(ne) + 0.12 + 0.11 / math.sqrt(ne)) * D
    if lam < 0.2:
        return 1.0
    return max(0.0, min(1.0, 2 * sum((-1) ** (j - 1) * math.exp(-2 * j * j * lam * lam) for j in range(1, 101))))


def ensemble_p(stats, ref):
    """Smallest KS p over the seven statistics, Bonferroni-corrected."""
    return min(1.0, len(STAT_NAMES) * min(ks_p(stats[:, c], ref[:, c]) for c in range(stats.shape[1])))


def z_p(z):
    return math.erfc(abs(z) / math.sqrt(2))


def chi2_p(x2, dof):
    """Upper tail of chi-square by the Wilson–Hilferty cube-root normal approximation."""
    z = ((x2 / dof) ** (1 / 3) - (1 - 2 / (9 * dof))) / math.sqrt(2 / (9 * dof))
    return 0.5 * math.erfc(z / math.sqrt(2))


def poisson_upper(k, mu):
    """Two-sided Poisson tail (double the smaller tail); a normal approximation once mu > 30."""
    if mu > 30:
        return z_p((k - mu) / math.sqrt(mu))
    cdf, term = 0.0, math.exp(-mu)
    for i in range(k):
        cdf += term
        term *= mu / (i + 1)
    lower = cdf + term                                     # P(X <= k)
    return min(1.0, 2 * min(1 - cdf, lower))


def battery(bits):
    """Six standard tests on a 0/1 stream; returns {name: p}."""
    b = bits.astype(np.int64)
    N = len(b)
    out = {}
    s = b.sum()
    out["monobit"] = z_p((s - N / 2) / math.sqrt(N / 4))
    pi = s / N
    runs = 1 + int(np.count_nonzero(b[1:] != b[:-1]))
    out["runs"] = z_p((runs - 2 * N * pi * (1 - pi)) / (2 * math.sqrt(N) * pi * (1 - pi)))
    blocks = b[: N // 1024 * 1024].reshape(-1, 1024).sum(1)
    out["block frequency"] = chi2_p(float(((blocks - 512) ** 2).sum() / 256), len(blocks))
    by = np.packbits(bits[: N // 8 * 8].astype(np.uint8))
    cnt = np.bincount(by, minlength=256)
    e = len(by) / 256
    out["bytes"] = chi2_p(float(((cnt - e) ** 2 / e).sum()), 255)
    sg = 2 * b - 1
    zs = [float(np.dot(sg[:-L], sg[L:])) / math.sqrt(N - L) for L in range(1, 17)]
    out["autocorrelation 1-16"] = min(1.0, 16 * z_p(max(zs, key=abs)))
    words = b[: N // 24 * 24].reshape(-1, 24) @ (1 << np.arange(24))
    W = len(words)
    coll = W - len(np.unique(words))
    out["collisions (24-bit words)"] = poisson_upper(coll, W * (W - 1) / 2 / 2 ** 24)
    return out


# ---------- the seed as switches: the configuration picks the rule ----------

PIECES = [(MMIX_M, MMIX_A), (3935559000370003845, 2531011)]    # two law steps mod 2^64 (both a odd, m = 1 mod 4)


def law_switches(s, config, nbits, w=64, lanes=1024):
    """No number seed: the state starts at 0.  The s switches (the bits of config) spell a word of law pieces;
    step t fires piece number (bit t mod s of config).  With w < 64 the same pieces run mod 2^w."""
    M = 1 << w
    word = [PIECES[(config >> i) & 1] for i in range(s)] if s else [PIECES[0]]
    word = [(m % M, a % M) for m, a in word]
    pm, pb = 1, 0                                           # one pass of the word, as one line y = pm x + pb
    for m, a in word:
        pm, pb = (m * pm) % M, (m * pb + a) % M
    per = len(word)
    L = -(-nbits // lanes)
    L = -(-L // per) * per
    jm, jb = affine_pow(pm, pb, L // per, M)
    starts, x = [], 0
    for _ in range(lanes):
        starts.append(x)
        x = (jm * x + jb) % M
    v = np.array(starts, dtype=np.uint64)
    out = np.empty((lanes, L), dtype=np.uint8)
    mask, sh = np.uint64(M - 1), np.uint64(w - 1)
    ws = [(np.uint64(m), np.uint64(a)) for m, a in word]
    with np.errstate(over="ignore"):
        for t in range(L):
            out[:, t] = ((v >> sh) & np.uint64(1)).astype(np.uint8)
            mm, aa = ws[t % per]
            v = v * mm + aa
            if w < 64:
                v &= mask
    return out.reshape(-1)[:nbits]


def battery_pass(bits, alpha=1e-3):
    """True when no test in the battery rejects at level alpha after a Bonferroni correction over the six tests."""
    ps = battery(bits)
    return min(ps.values()) * len(ps) > alpha, ps
