"""Checks for 7.2.10, the textbook side by side. One check (or a small group) per worked example: the
law's answer from sbs.py against the textbook's answer, worked independently here. Exact rationals
wherever the answer is exact. Each check well under 1 s; the whole file well under 10 s.
Run through tools/run_checks.py.
"""
import math, time
from fractions import Fraction as Fr

T0 = time.time()
import sbs  # noqa: E402
from sbs import Jet  # noqa: E402

passed = failed = 0
slowest = 0.0
tally = {"H": 0, "S": 0, "N": 0}


def check(eid, verdict, name, ok, t_start):
    global passed, failed, slowest
    dt = time.time() - t_start
    slowest = max(slowest, dt)
    ok = bool(ok) and dt < 1.0
    print(("PASS " if ok else "FAIL ") + f"{eid} [{verdict}] {name}")
    passed += ok
    failed += not ok


def ex(eid, verdict):
    tally[verdict] += 1
    return eid, verdict, time.time()


close = lambda a, b, tol=1e-10: abs(a - b) <= tol * max(1.0, abs(b))

# --- 2 Limits and derivatives --------------------------------------------------------------------
e = ex("E01", "S"); check(*e[:2], "§2.2 (x-1)/(x^2-1) -> 1/2 (textbook: factor and cancel)",
                          sbs.e01_rational_limit() == Fr(1, 2), e[2])
e = ex("E02", "H"); check(*e[:2], "§2.2 (sqrt(t^2+9)-3)/t^2 -> 1/6 (textbook: rationalise)",
                          close(sbs.e02_root_limit(), 1 / 6), e[2])
t = time.time()
bound_ok = all(abs(x * x * math.sin(1 / x)) <= x * x for x in [0.1, 0.01, 1e-3, -1e-4])
e = ex("E03", "N"); check(*e[:2], "§2.3 x^2 sin(1/x) -> 0: no jet at 0; the squeeze |.| <= x^2 is the answer",
                          sbs.e03_squeeze() == "no jet" and bound_ok, e[2])
e = ex("E04", "S"); check(*e[:2], "§2.6 (3x^2-x-2)/(5x^2+4x+1) -> 3/5 (textbook: divide by x^2)",
                          sbs.e04_limit_at_infinity() == Fr(3, 5), e[2])
e = ex("E05", "H"); check(*e[:2], "§2.7 x^2-8x+9: step-k quotient = 2a - 8 + k exactly (the k is the corner)",
                          all(sbs.e05_definition_quotient(Fr(a), Fr(k)) == 2 * Fr(a) - 8 + Fr(k)
                              for a in [-2, 0, 3, Fr(7, 2)] for k in [Fr(1), Fr(1, 3), Fr(1, 100)]), e[2])
e = ex("E06", "S"); check(*e[:2], "§2.8 sqrt from the definition: quotient = 1/(sqrt(a+k)+sqrt(a)) -> 1/(2 sqrt a)",
                          all(close(sbs.e06_sqrt_definition(a, k), 1 / (math.sqrt(a + k) + math.sqrt(a)), 1e-7)
                              for a in [1, 4, 9] for k in [0.1, 1e-3])
                          and close(sbs.e06_sqrt_definition(4, 1e-9), 0.25, 1e-6), e[2])

# --- 3 Differentiation rules ---------------------------------------------------------------------
t = time.time()
k = Fr(1, 3)
falling_ok = all(sbs.D(Jet([0] * j + [1] + [0] * (5 - j), k)).c[j - 1] == j for j in range(1, 6))
e = ex("E07", "H"); check(*e[:2], "§3.1 power rule: x^3 quotient = 3a^2 + 3ak + k^2; falling powers exact at every k",
                          falling_ok and all(sbs.e07_power_rule_quotient(Fr(a), Fr(kk)) ==
                                             3 * Fr(a) ** 2 + 3 * Fr(a) * Fr(kk) + Fr(kk) ** 2
                                             for a in [-1, 2, Fr(5, 3)] for kk in [1, Fr(1, 4)]), e[2])
e = ex("E08", "H"); check(*e[:2], "§3.1 e^x: at step k the solver compounds, samples (1+k)^i; (1+k)^(1/k) -> e",
                          sbs.e08_exp_samples(Fr(1, 4), 4) == [Fr(5, 4) ** i for i in range(5)]
                          and abs((1 + 1e-3) ** 1e3 - math.e) < 2e-3, e[2])
corner = [sbs.e09_product_corner(lambda x: x, lambda x: (1 + x) ** 2, Fr(a), Fr(kk)) for a in [0, 2] for kk in [1, Fr(1, 5)]]
e = ex("E09", "H"); check(*e[:2], "§3.2 product rule: D(fg) = f Dg + g Df + Df Dg (corner) exactly; (x e^x)'(1) = 2e",
                          all(l == r for l, r in corner) and close(sbs.e09_product_jet(1), 2 * math.e), e[2])
t = time.time()
rel = Fr(2, 7); kk = Fr(1, 3)
# g with relative rate rel over one step: g(a) = 1, g(a + k) = 1 + k rel; 1/g's relative rate
way_back = (1 / (1 + kk * rel) - 1) / kk
e = ex("E10", "S"); check(*e[:2], "§3.2 quotient (x^2+x-2)/(x^3+6): y'(1) = 3/7; 1/g's step rate is the law's inverse",
                          sbs.e10_quotient(1) == Fr(3, 7) and sbs.e10_way_back(rel, kk) == way_back, e[2])
t = time.time()
lo, mid, hi = sbs.e11_sin_over_theta(0.01)
e = ex("E11", "N"); check(*e[:2], "§3.3 sin t/t -> 1: the jet of sin assumes it; the textbook's squeeze stands",
                          lo <= mid <= hi and hi - lo < 1e-4, t)
m, b = sbs.e12_chain_lines(2.0)
e = ex("E12", "H"); check(*e[:2], "§3.4 sqrt(x^2+1): composed tangent lines have slope 2/sqrt5 = the jet's rate",
                          close(m, 2 / math.sqrt(5)) and close(sbs.e12_chain_jet(2), 2 / math.sqrt(5))
                          and close(m * 2 + b, math.sqrt(5)), e[2])
e = ex("E13", "S"); check(*e[:2], "§3.5 circle x^2+y^2 = 25 at (3,4): slope -3/4 (textbook: implicit differentiation)",
                          sbs.e13_implicit_slope(3, 4, lambda x, y: x * x + y * y - 25) == Fr(-3, 4), e[2])
t = time.time()
rfg, lawval = sbs.e14_law_relative(lambda x: x * x + 1, lambda x: 3 * x - 1, Fr(2), Fr(1, 2))
e = ex("E14", "H"); check(*e[:2], "§3.6 log differentiation: y'/y(1) = 3/4 + 1/2 - 3 = -7/4; at step k rates compose by the law",
                          close(sbs.e14_log_diff(1), -1.75) and rfg == lawval, e[2])
e = ex("E15", "S"); check(*e[:2], "§3.9 ladder: top falls at 3/4 ft/s (textbook: implicit differentiation in t)",
                          sbs.e15_ladder() == Fr(-3, 4), e[2])
e = ex("E16", "S"); check(*e[:2], "§3.10 sqrt(x+3) near 1: order-1 jet = tangent line; sqrt 3.98 ~ 1.995, sqrt 4.05 ~ 2.0125",
                          close(sbs.e16_linear_approx(0.98), 1.995) and close(sbs.e16_linear_approx(1.05), 2.0125), e[2])

# --- 4 Applications of differentiation -----------------------------------------------------------
t = time.time()
rates, mx, mn = sbs.e17_closed_interval()
e = ex("E17", "N"); check(*e[:2], "§4.1 x^3-3x^2+1 on [-1/2,4]: max 17, min -3; finding f' = 0 is algebra, not the law",
                          rates == [0, 0] and mx == 17 and mn == -3, t)
t = time.time()
r = sbs.e18_mvt_steps(Fr(1, 2))
c = 2 / math.sqrt(3)
e = ex("E18", "N"); check(*e[:2], "§4.2 MVT x^3-x on [0,2]: c = 2/sqrt3 (existence); stepped rates average exactly 3",
                          close(3 * c * c - 1, 3) and sum(r) / len(r) == 3 and min(r) <= 3 <= max(r), t)
e = ex("E19", "H"); check(*e[:2], "§4.4 (tan x - x)/x^3 -> 1/3 in one jet pass (textbook: L'Hopital three times)",
                          sbs.e19_tan_limit() == Fr(1, 3), e[2])
e = ex("E20", "N"); check(*e[:2], "§4.4 e^x/x^2 -> oo: e^(1/u) has no jet at u = 0; L'Hopital twice it is",
                          sbs.e20_exp_over_square() == "no jet" and math.exp(50) / 2500 > 1e18, e[2])
A = sbs.e21_fence(600)
e = ex("E21", "S"); check(*e[:2], "§4.7 fence: A'(600) = 0, A'' = -4 < 0, A = 720000 (textbook: same steps)",
                          A[0] == 720000 and A[1] == 0 and A[2] == -4, e[2])
e = ex("E22", "S"); check(*e[:2], "§4.8 Newton x^3-2x-5 from 2: 2.0945514815 (the jet supplies f and f')",
                          close(sbs.e22_newton(2.0, 5), 2.0945514815423265, 1e-14), e[2])
e = ex("E23", "S"); check(*e[:2], "§4.9 a = 6t+4, v(0) = -6, s(0) = 9: s = t^3 + 2t^2 - 6t + 9",
                          sbs.e23_motion() == [9, -6, 2, 1], e[2])

# --- 5, 6 Integrals ------------------------------------------------------------------------------
t = time.time()
ok = True
for n in [4, 10, 1000]:
    L, R = sbs.e24_riemann(n)
    kk = Fr(1, n)
    ok &= R == Fr((n + 1) * (2 * n + 1), 6 * n * n) and L == Fr((n - 1) * (2 * n - 1), 6 * n * n)
    ok &= R - Fr(1, 3) == kk / 2 + kk * kk / 6
e = ex("E24", "H"); check(*e[:2], "§5.1 x^2 on [0,1]: S at step 1/n is the exact Riemann sum; R - 1/3 = k/2 + k^2/6",
                          ok, t)
t = time.time()
a = Jet([Fr(2), Fr(-1, 2), Fr(3, 7), Fr(1, 5)], Fr(1, 3))
a0 = Jet([Fr(2), Fr(-1, 2), Fr(3, 7), Fr(1, 5)], 0)
e = ex("E25", "H"); check(*e[:2], "§5.3 FTC: D(S(a)) = a exactly at k = 1/3 and at k = 0 (the telescope)",
                          sbs.e25_ftc(a).c == a.c and sbs.e25_ftc(a0).c == a0.c, t)
e = ex("E26", "N"); check(*e[:2], "§5.5 x^3 cos(x^4+2) on [0,1] = (sin 3 - sin 2)/4 numerically; no antiderivative",
                          close(sbs.e26_substitution(), (math.sin(3) - math.sin(2)) / 4, 1e-9), e[2])
e = ex("E27", "S"); check(*e[:2], "§6.2 ball by slices: pi * 4r^3/3 exactly (textbook: the same integral)",
                          all(sbs.e27_sphere(Fr(r)) == Fr(4, 3) * Fr(r) ** 3 for r in [1, 2, Fr(5, 2)]), e[2])

# --- 7 Techniques --------------------------------------------------------------------------------
t = time.time()
d, want = sbs.e28_check_antiderivative(lambda x: sbs.sin(x) - x * sbs.cos(x), lambda x: x * math.sin(x), 0.7)
fs = [Fr(i * i - 3, i + 2) for i in range(6)]
gs = [Fr(2 * i + 1, 7) ** 2 for i in range(6)]
l, rr = sbs.e28_summation_by_parts(fs, gs)
e = ex("E28", "S"); check(*e[:2], "§7.1 x sin x: sin x - x cos x checks by one jet pass; by parts at step 1 keeps a corner",
                          close(d, want) and l == rr, t)
t = time.time()
d, want = sbs.e28_check_antiderivative(
    lambda x: -sbs.sqrt(9 - x * x) / x - sbs.atan(x / sbs.sqrt(9 - x * x)),
    lambda x: math.sqrt(9 - x * x) / (x * x), 1.0)
e = ex("E29", "N"); check(*e[:2], "§7.3 sqrt(9-x^2)/x^2: trig substitution finds it; the jet only checks the answer",
                          close(d, want), t)
t = time.time()
d, want = sbs.e28_check_antiderivative(
    lambda x: sbs.log(x) / 2 + sbs.log(2 * x - 1) / 10 - sbs.log(x + 2) / 10,
    lambda x: (x * x + 2 * x - 1) / (2 * x ** 3 + 3 * x * x - 2 * x), 2.0)
e = ex("E30", "N"); check(*e[:2], "§7.4 partial fractions: (1/2)ln x + (1/10)ln(2x-1) - (1/10)ln(x+2) checks; not found",
                          close(d, want), t)
t = time.time()
T, M = sbs.e31_trapezoid_midpoint(5)
s1, s2 = sbs.e31_trapezoid_step(Fr(-3), Fr(1, 4))
e = ex("E31", "H"); check(*e[:2], "§7.7 1/x on [1,2], n = 5: T ~ 0.695635, M ~ 0.691908; trapezoid on y' = ly is the symmetric step",
                          abs(float(T) - 0.695635) < 1e-6 and abs(float(M) - 0.691908) < 1e-6
                          and float(M) < math.log(2) < float(T) and s1 == s2, t)
e = ex("E32", "N"); check(*e[:2], "§7.8 1/x^2 on [1, b] = 1 - 1/b; the b -> oo limit is analysis, not the law",
                          all(close(sbs.e32_improper(b), 1 - 1 / b, 1e-8) for b in [5, 20]), e[2])

# --- 9 Differential equations --------------------------------------------------------------------
h = Fr(1, 10)
e = ex("E33", "H"); check(*e[:2], "§9.2 Euler y' = x + y, h = 0.1: y(0.3) ~ 1.362 = three composed lines = solver at k = h",
                          sbs.e33_euler(h, 3) == Fr(681, 500) == sbs.e33_euler_lines(h, 3)
                          and abs(2 * math.exp(0.3) - 1.3 - 1.362) < 0.04, e[2])
t = time.time()
cs = sbs.e34_separable(6)
want = [2, 0, 0, Fr(1, 12), 0, 0, Fr(-1, 288)]       # 2 (1 + x^3/8)^(1/3), binomial series
e = ex("E34", "S"); check(*e[:2], "§9.3 y' = x^2/y^2, y(0) = 2: rungs of (x^3+8)^(1/3) with no separating; closed form still needs it",
                          cs == want, t)
t = time.time()
u_next, u_line = sbs.e35_logistic_u(Fr(100), Fr(3, 2), Fr(1000))
P40 = sbs.e35_logistic_P(100.0, 0.08, 1000.0, 40, 1.0)
e = ex("E35", "H"); check(*e[:2], "§9.4 logistic r = 0.08, K = 1000, P(0) = 100: a line in u = 1/P; P(40) = 1000/(1+9e^-3.2) ~ 731.6",
                          u_next == u_line and close(P40, 1000 / (1 + 9 * math.exp(-3.2)), 1e-9)
                          and abs(P40 - 731.6) < 0.1, t)
t = time.time()
J1, J2, J3 = (sbs.e36_linear(y0, 7) for y0 in (1, 2, 3))
e_mx3 = [1, 0, 0, -1, 0, 0, Fr(1, 2), 0]
e = ex("E36", "H"); check(*e[:2], "§9.5 y' + 3x^2 y = 6x^2: y = 2 + (y0-2) e^(-x^3), a line in y0 (integrating factor = slope)",
                          J2 == [2] + [0] * 7 and [c3 - c2 for c3, c2 in zip(J3, J2)] == [c2 - c1 for c2, c1 in zip(J2, J1)]
                          and [c3 - c2 for c3, c2 in zip(J3, J2)] == e_mx3, t)

# --- 11 Series -----------------------------------------------------------------------------------
t = time.time()
parts, fixed = sbs.e37_geometric(Fr(5), Fr(-2, 3), 10)
e = ex("E37", "H"); check(*e[:2], "§11.2 sum 5(-2/3)^(n-1) = 3: the fixed point of the line s -> 5 - (2/3)s",
                          fixed == 3 and all(p == 3 * (1 - Fr(-2, 3) ** (i + 1)) for i, p in enumerate(parts)), t)
t = time.time()
ratio, total = sbs.e38_ratio(120)
e = ex("E38", "N"); check(*e[:2], "§11.6 sum n^3/3^n converges (ratio -> 1/3; sum 33/8); the law has no part in it",
                          abs(float(ratio) - 1 / 3) < 0.01 and abs(float(total) - 33 / 8) < 1e-30 + 1e-12, t)
e = ex("E39", "S"); check(*e[:2], "§11.10 e^x sin x = x + x^2 + x^3/3 - x^5/30 + ... (multiplying jets = multiplying series)",
                          sbs.e39_series_product() == [0, 1, 1, Fr(1, 3), 0, Fr(-1, 30)], e[2])

total_t = time.time() - T0
print(f"verdicts: law helps on {tally['H']}, same on {tally['S']}, doesn't help on {tally['N']} "
      f"(of {sum(tally.values())} worked examples)")
print(f"slowest check under 1 s: {'yes' if slowest < 1 else 'no'}; whole file under 10 s: {'yes' if total_t < 10 else 'no'}")
ok_time = total_t < 10.0
print(f"{passed} of {passed + failed} checks pass" + ("" if ok_time else " (FAIL: over 10 s)"))
if failed or not ok_time:
    raise SystemExit(1)
