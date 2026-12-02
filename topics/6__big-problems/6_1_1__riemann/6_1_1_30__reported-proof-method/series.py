"""Shared exact series for 6.1.1.30. Pure Python fractions; no floating point."""
from fractions import Fraction as F
from math import factorial, comb

def sl_coeffs(N):
    """Taylor coefficients of the lemniscate sine sl, from sl'' = -2 sl^3, sl(0)=0, sl'(0)=1."""
    s = [F(0)] * (N + 1); s[1] = F(1)
    for n in range(2, N + 1):
        m = n - 2; tot = F(0)
        for i in range(1, m + 1):
            if not s[i]: continue
            for j in range(1, m - i + 1):
                if not s[j]: continue
                k = m - i - j
                if k >= 1 and s[k]: tot += s[i] * s[j] * s[k]
        s[n] = -2 * tot / (n * (n - 1))
    return s

def derivs_at_zero(c):
    """A_n = n! c_n: the n-th derivative at 0."""
    return [c[n] * factorial(n) for n in range(len(c))]

def log_coeffs(N):
    """l(t) = integral_0^t du / sqrt(1 - u^4) = sum_j C(2j,j)/4^j * t^(4j+1)/(4j+1)."""
    c = [F(0)] * (N + 1)
    j = 0
    while 4 * j + 1 <= N:
        c[4 * j + 1] = F(comb(2 * j, j), 4 ** j) / (4 * j + 1)
        j += 1
    return c

def mul(a, b, N):
    out = [F(0)] * (N + 1)
    for i, x in enumerate(a):
        if not x: continue
        for j in range(0, N + 1 - i):
            if b[j]: out[i + j] += x * b[j]
    return out

def compose(outer, inner, N):
    """outer(inner(t)) truncated at degree N; inner has no constant term."""
    out = [F(0)] * (N + 1); pw = [F(0)] * (N + 1); pw[0] = F(1)
    for n in range(1, N + 1):
        pw = mul(pw, inner, N)
        if outer[n]:
            for d in range(N + 1): out[d] += outer[n] * pw[d]
    return out

def vp(x, p):
    """p-adic valuation of a nonzero rational."""
    x = F(x); num, den = abs(x.numerator), x.denominator; v = 0
    while num % p == 0: num //= p; v += 1
    while den % p == 0: den //= p; v -= 1
    return v

def legendre(n, p):
    """v_p(n!) = sum floor(n / p^h): Chebyshev's staircase."""
    v, q = 0, p
    while q <= n: v += n // q; q *= p
    return v

def p_series_lead(coeffs, p):
    """Lowest degree whose coefficient is a p-adic unit (the [p]-series' leading term mod p), or None."""
    for d, c in enumerate(coeffs):
        if c and vp(c, p) == 0: return d
    return None

def primes(n):
    return [q for q in range(2, n + 1) if all(q % r for r in range(2, int(q ** 0.5) + 1))]
