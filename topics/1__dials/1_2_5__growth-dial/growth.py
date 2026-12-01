"""The growth dial (tree 1.2.5): shared helpers for checks.py and figures.py.

The law a o_k b = a + b + k ab. Its growth curve at dial k is Z_k(t) = (1 + k t)^(1/k), which is
e^t at k = 0. The wall is w = -1/k: Z_k reaches 0 there when k > 0 and blows up there when k < 0.
"""
import math

# Rounded world population (billions), the UN (2015) column of Wikipedia's "Estimates of historical world
# population" tables, read Dec 1, 2026. Rounded estimates, not measurements.
POP_YEARS = [1750, 1800, 1850, 1900, 1950, 1960, 1970, 1980, 1990, 2000, 2010]
POP_BILLIONS = [0.791, 0.978, 1.262, 1.650, 2.525, 3.026, 3.691, 4.449, 5.321, 6.128, 6.916]


def law(a, b, k):
    return a + b + k * a * b


def wpow(a, n, k):
    """n copies of a under the law (n = 0 gives the identity 0)."""
    r = 0.0
    for _ in range(n):
        r = law(r, a, k)
    return r


def wall(k):
    return -1.0 / k


def Z(t, k):
    """The growth curve at dial k: (1 + k t)^(1/k); e^t at k = 0; nan past the wall."""
    if k == 0:
        return math.exp(t)
    base = 1 + k * t
    if base <= 0:
        return 0.0 if (k > 0 and base == 0) else float("nan")
    return base ** (1.0 / k)


def rung(n, k):
    """n-th derivative of Z_k at t = 0: prod_{j<n} (1 - j k)."""
    r = 1.0
    for j in range(n):
        r *= 1 - j * k
    return r


def taylor(t, k, terms):
    """Partial sum of the Taylor series of Z_k at 0: c_0 = 1, c_(n+1) = c_n (1 - n k)/(n + 1)."""
    c, total = 1.0, 0.0
    for n in range(terms):
        total += c * t ** n
        c *= (1 - n * k) / (n + 1)
    return total


def compound(a, N, k):
    """a spent in N equal slices, combined by the law at dial k."""
    return wpow(a / N, N, k)


def fit_hyperbolic(years, values, t_min=None, t_max=None):
    """Fit N = C (T - t)^p by least squares in logs, scanning the wall year T. Returns (T, p, C, rms)."""
    pts = [(y, v) for y, v in zip(years, values)
           if (t_min is None or y >= t_min) and (t_max is None or y <= t_max)]
    best = None
    T = max(y for y, _ in pts) + 1.0
    while T < 2200:
        xs = [math.log(T - y) for y, _ in pts]
        ys = [math.log(v) for _, v in pts]
        n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
        sxx = sum((x - mx) ** 2 for x in xs)
        p = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
        c = my - p * mx
        res = sum((y - (p * x + c)) ** 2 for x, y in zip(xs, ys))
        if best is None or res < best[3]:
            best = (T, p, math.exp(c), res)
        T += 0.05
    T, p, C, res = best
    return T, p, C, math.sqrt(res / len(pts))


def local_k(years, values):
    """Dial read off the data: per-capita rate r ~ N^(-k), so k = -d ln r / d ln N, from three
    neighbouring points at a time. Returns [(middle year, k)]."""
    out = []
    L = [math.log(v) for v in values]
    for i in range(len(years) - 2):
        r1 = (L[i + 1] - L[i]) / (years[i + 1] - years[i])
        r2 = (L[i + 2] - L[i + 1]) / (years[i + 2] - years[i + 1])
        m1 = (L[i] + L[i + 1]) / 2; m2 = (L[i + 1] + L[i + 2]) / 2
        out.append((years[i + 1], -(math.log(r2) - math.log(r1)) / (m2 - m1)))
    return out
