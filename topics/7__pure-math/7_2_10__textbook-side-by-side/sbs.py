"""sbs.py: the law's side of the textbook side by side (page 7.2.10).

One function per worked example, in the order of Stewart's *Calculus: Early Transcendentals* (8th ed.).
Each function works the example the law's way, with the jet toolkit of page 7.2.9 (jets.py), and
returns the answer. checks.py works the same example the textbook's way and compares.

The problems are restated in our own words. Section numbers are Stewart's; example numbers are left
out because editions renumber them and we did not check them against a copy.

Verdicts: H = the law helps (it gives a reason the textbook only asserts, or turns a trick into a
routine), S = same work in other clothes, N = the law doesn't help. N rows are kept: they bound it.
"""
import math, os, sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "7_2_9__jet-solver"))
from jets import Jet, D, S, solve, law, law_inv, symmetric, exp, log, sqrt, atan, sin, cos, integrate  # noqa: E402


# -- two small helpers ------------------------------------------------------------------------------
def lead(a, tol=0):
    """Index and value of a jet's first rung that isn't zero: how deep it sits on the wall."""
    for j, x in enumerate(a.c):
        if abs(x) > tol:
            return j, x
    return None, 0


def limit_ratio(num, den, tol=0):
    """A 0/0 limit is a division on the wall. Strip the common power of the step and divide."""
    jn, cn = lead(num, tol)
    jd, cd = lead(den, tol)
    if jn is None or jn > jd:
        return 0
    if jn < jd:
        return math.inf
    return cn / cd


def line_compose(m1, b1, m2, b2):
    """Do y = m1 x + b1, then y = m2 x + b2: one line, slope m2 m1, intercept m2 b1 + b2."""
    return m2 * m1, m2 * b1 + b2


# Exact Taylor jets of sin and cos at 0 (order 5), for the limits that need exact rationals.
SIN0 = Jet([Fr(0), Fr(1), Fr(0), Fr(-1, 6), Fr(0), Fr(1, 120)])
COS0 = Jet([Fr(1), Fr(0), Fr(-1, 2), Fr(0), Fr(1, 24), Fr(0)])
EXP0 = Jet([Fr(1, math.factorial(j)) for j in range(6)])


# -- 2 Limits and derivatives -----------------------------------------------------------------------
def e01_rational_limit():
    """§2.2  lim x->1 (x - 1)/(x^2 - 1). Put x = 1 + eps; both sides sit on the wall to depth 1."""
    x = Jet.var(3, 0, Fr(1))
    return limit_ratio(x - 1, x * x - 1)


def e02_root_limit():
    """§2.2  lim t->0 (sqrt(t^2 + 9) - 3)/t^2. One jet pass, no rationalising."""
    t = Jet.var(4, 0, 0.0)
    return limit_ratio(sqrt(t * t + 9) - 3, t * t, tol=1e-12)


def e03_squeeze():
    """§2.3  lim x->0 x^2 sin(1/x). There is no jet at 0: 1/x is a division on the wall."""
    try:
        1 / Jet.var(3, 0, 0)
    except ZeroDivisionError:
        return "no jet"
    return "jet"


def e04_limit_at_infinity():
    """§2.6  lim x->oo (3x^2 - x - 2)/(5x^2 + 4x + 1). Put x = 1/u, clear u^2, and read the jet at u = 0."""
    u = Jet.var(3, 0, Fr(0))
    return limit_ratio(3 - u - 2 * u * u, 5 + 4 * u + u * u)


def e05_definition_quotient(a, k):
    """§2.7  f(x) = x^2 - 8x + 9 from the definition. At step k the quotient is exact: 2a - 8 + k.
    The k is the corner; the derivative is the quotient with the corner thrown away."""
    x = Jet.var(2, k, a)
    return D(x * x - 8 * x + 9).c[0]


def e06_sqrt_definition(a, k):
    """§2.8  f(x) = sqrt(x) from the definition: the step-k quotient (rationalised either way)."""
    return (math.sqrt(a + k) - math.sqrt(a)) / k


# -- 3 Differentiation rules ------------------------------------------------------------------------
def e07_power_rule_quotient(a, k):
    """§3.1  x^3: at step k the quotient is 3a^2 + 3ak + k^2. Falling powers have no corner at all."""
    x = Jet.var(3, k, a)
    return D(x * x * x).c[0]


def e08_exp_samples(k, n):
    """§3.1  the function equal to its own rate. At step k it compounds: samples (1 + k)^i."""
    return solve(lambda t, y: y, Fr(1), n, k).samples()


def e09_product_corner(f, g, a, k):
    """§3.2  the product rule as the law: Delta(fg) = f Dg + g Df + Df Dg, the last term the corner."""
    df, dg = f(a + k) - f(a), g(a + k) - g(a)
    return f(a + k) * g(a + k) - f(a) * g(a), f(a) * dg + g(a) * df + df * dg


def e09_product_jet(a):
    """§3.2  d/dx (x e^x) at a, read off a jet."""
    x = Jet.var(2, 0, float(a))
    return (x * exp(x)).rungs()[1]


def e10_quotient(a):
    """§3.2  y = (x^2 + x - 2)/(x^3 + 6): y'(a) by dividing jets (1/g is the law's way back)."""
    x = Jet.var(2, 0, Fr(a))
    return ((x * x + x - 2) / (x * x * x + 6)).rungs()[1]


def e10_way_back(r, k):
    """The relative rate of 1/g over one step, from g's relative rate r: the law's inverse."""
    return law_inv(r, k)


def e11_sin_over_theta(theta):
    """§3.3  sin(t)/t. The jet of sin already assumes sin' = cos, which is what this limit proves,
    so the law side has nothing to add; return the textbook's squeeze bounds cos t <= sin t/t <= 1."""
    return math.cos(theta), math.sin(theta) / theta, 1.0


def e12_chain_lines(a):
    """§3.4  F(x) = sqrt(x^2 + 1). Tangent lines compose and slopes multiply (two machines y = mx + b)."""
    inner_m, inner_b = 2 * a, (a * a + 1) - 2 * a * a           # tangent of x^2 + 1 at a
    u = a * a + 1
    outer_m, outer_b = 1 / (2 * math.sqrt(u)), math.sqrt(u) - u / (2 * math.sqrt(u))
    m, b = line_compose(inner_m, inner_b, outer_m, outer_b)
    return m, b


def e12_chain_jet(a):
    x = Jet.var(2, 0, float(a))
    return sqrt(x * x + 1).rungs()[1]


def e13_implicit_slope(x0, y0, curve):
    """§3.5  slope of curve(x, y) = 0 at (x0, y0): set x = x0 + eps, y = y0 + s eps, make the eps rung 0.
    The eps rung is linear in s, so two tries pin it."""
    def eps_rung(s):
        return curve(Jet.var(1, 0, Fr(x0)), Jet([Fr(y0), Fr(s)])).c[1]
    c0, c1 = eps_rung(0), eps_rung(1)
    return -c0 / (c1 - c0)


def e14_log_diff(a):
    """§3.6  y = x^(3/4) sqrt(x^2 + 1)/(3x + 2)^5: relative rates add (the law at k = 0)."""
    x = Jet.var(1, 0, float(a))
    y = exp(0.75 * log(x)) * sqrt(x * x + 1) / exp(5 * log(3 * x + 2))
    return y.c[1] / y.c[0]


def e14_law_relative(f, g, a, k):
    """At step k the relative rates of a product combine by the law, not by adding."""
    rf = (f(a + k) / f(a) - 1) / k
    rg = (g(a + k) / g(a) - 1) / k
    rfg = (f(a + k) * g(a + k) / (f(a) * g(a)) - 1) / k
    return rfg, law(rf, rg, k)


def e15_ladder():
    """§3.9  a 10 ft ladder, bottom sliding out at 1 ft/s, 6 ft from the wall: how fast does the top fall?"""
    return e13_implicit_slope(6, 8, lambda x, y: x * x + y * y - 100)


def e16_linear_approx(x):
    """§3.10  sqrt(x + 3) near 1: the order-1 jet is the tangent line y = mx + b."""
    j = sqrt(Jet.var(1, 0, 1.0) + 3)
    return j.c[0] + j.c[1] * (x - 1)


# -- 4 Applications of differentiation --------------------------------------------------------------
def e17_closed_interval():
    """§4.1  f = x^3 - 3x^2 + 1 on [-1/2, 4]. The jet checks the critical points; finding them is algebra."""
    f = lambda x: x * x * x - 3 * x * x + 1
    crit = [Fr(0), Fr(2)]                       # roots of 3x^2 - 6x, by hand
    rates = [f(Jet.var(1, 0, c)).c[1] for c in crit]
    vals = {x: f(x) for x in [Fr(-1, 2)] + crit + [Fr(4)]}
    return rates, max(vals.values()), min(vals.values())


def e18_mvt_steps(k):
    """§4.2  x^3 - x on [0, 2]. The theorem is existence; the stepped version just averages step rates."""
    f = lambda x: x ** 3 - x
    n = int(2 / k)
    rates = [(f((i + 1) * k) - f(i * k)) / k for i in range(n)]
    return rates


def e19_tan_limit():
    """§4.4  lim (tan x - x)/x^3: one jet pass instead of three rounds of L'Hopital."""
    x = Jet.var(5, 0, Fr(0))
    return limit_ratio(SIN0 / COS0 - x, x * x * x)


def e20_exp_over_square():
    """§4.4  lim x->oo e^x/x^2. With x = 1/u, e^(1/u) has no jet at u = 0."""
    try:
        exp(1 / Jet.var(3, 0, 0.0))
    except ZeroDivisionError:
        return "no jet"
    return "jet"


def e21_fence(x0):
    """§4.7  2400 ft of fence, river on one side: A = x(2400 - 2x). The jet gives A'(x0) and A''."""
    x = Jet.var(2, 0, Fr(x0))
    A = x * (2400 - 2 * x)
    return A.rungs()


def e22_newton(x0, steps):
    """§4.8  x^3 - 2x - 5 = 0: each step goes to the zero of the order-1 jet (the tangent line)."""
    x = x0
    for _ in range(steps):
        j = (lambda t: t * t * t - 2 * t - 5)(Jet.var(1, 0, x))
        x = x - j.c[0] / j.c[1]
    return x


def e23_motion():
    """§4.9  a(t) = 6t + 4, v(0) = -6, s(0) = 9: sum back twice."""
    a = Jet([Fr(4), Fr(6), Fr(0), Fr(0)])
    v = S(a, Fr(-6))
    s = S(Jet(v.c[:4]), Fr(9))
    return s.c[:4]


# -- 5, 6 Integrals and their uses ------------------------------------------------------------------
def e24_riemann(n):
    """§5.1  area under x^2 on [0, 1] with n strips. At step k = 1/n the sum back S is exact: it is the
    left sum. Right sum = left sum + k (f(1) - f(0)). No sum-of-squares formula needed."""
    k = Fr(1, n)
    x2 = Jet([Fr(0), k, Fr(1)], k)               # t^2 = t(t - k) + k t in Newton's form
    left = S(x2).at(Fr(1))
    return left, left + k * (1 - 0)


def e25_ftc(a):
    """§5.3  D(S(a)) = a exactly, at every step: the fundamental theorem is the telescope."""
    return D(S(a))


def e26_substitution():
    """§5.5  integral of x^3 cos(x^4 + 2) on [0, 1]: the jet gives the number, not the antiderivative."""
    return integrate(lambda x: x ** 3 * cos(x ** 4 + 2), 0.0, 1.0)


def e27_sphere(r):
    """§6.2  volume of a ball of radius r by slices: pi * S(r^2 - x^2) across [-r, r]. Exact."""
    t = Jet.var(2, 0, Fr(0))                    # t = x + r, from the left edge
    slice_area = 2 * r * t - t * t              # r^2 - (t - r)^2
    return S(slice_area).at(2 * r)              # times pi


# -- 7 Techniques of integration --------------------------------------------------------------------
def e28_check_antiderivative(F, f, a):
    """§7.1, §7.3, §7.4: the law can't find these antiderivatives, but one jet pass checks one: F' = f?"""
    x = Jet.var(1, 0, float(a))
    return F(x).c[1], f(a)


def e28_summation_by_parts(f, g):
    """§7.1  by parts at step 1: sum f_i (g_{i+1} - g_i) = f_n g_n - f_0 g_0 - sum g_{i+1} (f_{i+1} - f_i).
    The shift in g_{i+1} is the corner; at k = 0 it becomes integration by parts."""
    n = len(f) - 1
    lhs = sum(f[i] * (g[i + 1] - g[i]) for i in range(n))
    rhs = f[n] * g[n] - f[0] * g[0] - sum(g[i + 1] * (f[i + 1] - f[i]) for i in range(n))
    return lhs, rhs


def e31_trapezoid_midpoint(n):
    """§7.7  integral of 1/x on [1, 2] with n pieces, exactly."""
    h = Fr(1, n)
    xs = [1 + i * h for i in range(n + 1)]
    T = h * (Fr(1, 2) / xs[0] + sum(1 / x for x in xs[1:-1]) + Fr(1, 2) / xs[-1])
    M = h * sum(1 / (x + h / 2) for x in xs[:-1])
    return T, M


def e31_trapezoid_step(lam, k):
    """One trapezoid step of y' = lam y: y1 = y0 + (k/2)(lam y0 + lam y1). Its slope."""
    return (1 + k * lam / 2) / (1 - k * lam / 2), symmetric(lam, k)


def e32_improper(b):
    """§7.8  integral of 1/x^2 from 1 to b: the jet gives 1 - 1/b; whether b -> oo converges is analysis."""
    return integrate(lambda x: 1 / (x * x), 1.0, float(b), pieces=int(4 * (b - 1)) + 4)


# -- 9 Differential equations -----------------------------------------------------------------------
def e33_euler(h, steps):
    """§9.2  Euler's method for y' = x + y, y(0) = 1. Each step is a line y -> (1 + h) y + h x, and
    the steps compose by the law; the jet solver at step h gives the same samples."""
    j = solve(lambda t, y: t + y, Fr(1), steps, h)
    return j.samples()[steps]


def e33_euler_lines(h, steps):
    m, b, x = Fr(1), Fr(0), Fr(0)
    for _ in range(steps):
        m, b = line_compose(m, b, 1 + h, h * x)
        x += h
    return m * 1 + b


def e34_separable(n):
    """§9.3  dy/dx = x^2/y^2, y(0) = 2: one solve, no separating."""
    return solve(lambda t, y: t * t / (y * y), Fr(2), n).c


def e35_logistic_u(P, m, K):
    """§9.4  logistic growth. In u = 1/P one exact step (the Beverton-Holt map, m = e^(r h)) is a line:
    u -> u/m + (1 - 1/m)/K."""
    Pn = m * P / (1 + (m - 1) * P / K)
    return 1 / Pn, (1 / P) / m + (1 - 1 / m) / K


def e35_logistic_P(P0, r, K, t, h):
    m, P = math.exp(r * h), P0
    for _ in range(round(t / h)):
        P = m * P / (1 + (m - 1) * P / K)
    return P


def e36_linear(y0, n):
    """§9.5  y' + 3x^2 y = 6x^2. The answer is a line in y0: y = m y0 + b. One solve per y0."""
    return solve(lambda t, y: 6 * t * t - 3 * t * t * y, Fr(y0), n).c


# -- 11 Series --------------------------------------------------------------------------------------
def e37_geometric(a, r, n):
    """§11.2  sum of a r^(i-1): the partial sums run along the line s -> a + r s; the sum is its
    fixed point b/(1 - m)."""
    s, out = Fr(0), []
    for _ in range(n):
        s = a + r * s
        out.append(s)
    return out, a / (1 - r)


def e38_ratio(nmax):
    """§11.6  sum of n^3/3^n: the ratio test. The law has no part in a convergence test."""
    terms = [Fr(i ** 3, 3 ** i) for i in range(1, nmax + 1)]
    return terms[-1] / terms[-2], sum(terms)


def e39_series_product():
    """§11.10  e^x sin x to x^5: multiplying jets is multiplying series."""
    return (EXP0 * SIN0).c


if __name__ == "__main__":
    print("e01", e01_rational_limit(), " e19", e19_tan_limit(), " e33", e33_euler(Fr(1, 10), 3))
