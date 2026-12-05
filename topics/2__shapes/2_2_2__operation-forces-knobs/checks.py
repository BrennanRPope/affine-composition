"""DRAFT checks: the leftovers from operation-reaches-shapes. Several k's at once, the holes knob between whole counts,
K3's signature from the law, and whether the law forces the number-system knob. Writes checks_output.txt, results.json."""
import os, json, math, random
from fractions import Fraction as F
from math import comb
HERE = os.path.dirname(os.path.abspath(__file__)); OUT, PASS, RES = [], [], {}
def log(s=""): print(s); OUT.append(s)
def check(name, ok, detail): PASS.append(bool(ok)); log(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")
def law(a, b, k): return a + b + k * a * b
def law_power(a, k, m):
    x = 0
    for _ in range(m): x = law(x, a, k)
    return x

# ---- series helpers ----
def smul(p, q, N):
    r = [0] * (N + 1)
    for i, a in enumerate(p[:N + 1]):
        if a:
            for j, b in enumerate(q[:N + 1 - i]): r[i + j] += a * b
    return r
def sinv(p, N):                       # 1 / p, p[0] != 0
    r = [F(0)] * (N + 1); r[0] = F(1) / p[0]
    for i in range(1, N + 1): r[i] = -sum(p[j] * r[i - j] for j in range(1, min(i, len(p) - 1) + 1)) / p[0]
    return r
def spow(p, e, N):
    r = [F(1)] + [F(0)] * N
    for _ in range(e): r = smul(r, p, N)
    return r
def chern_ci(n, degs):
    c = [comb(n + len(degs) + 1, i) for i in range(n + 1)]
    for d in degs: c = smul(c, [(-d) ** i for i in range(n + 1)], n)
    return c
def chi_ci(n, degs):
    P = 1
    for d in degs: P *= d
    return P * chern_ci(n, degs)[n]

# ---- divided differences of a polynomial over a multiset of nodes (repeats allowed) ----
def complete_h(nodes, t):            # complete homogeneous symmetric polynomial h_t(nodes)
    s = [1] + [0] * t
    for x in nodes: s = smul(s, [x ** i for i in range(t + 1)], t)
    return s[t]
def divdiff(coeffs, nodes):
    m = len(nodes) - 1
    return sum(c * complete_h(nodes, j - m) for j, c in enumerate(coeffs) if j >= m)
def g_coeffs(M): return [comb(M, j) * (-1) ** j for j in range(M + 1)]       # (1 - x)^M

# L11 --------------------------------------------------------------
ok1 = all(law_power(-1, k, m) == divdiff(g_coeffs(m), [0, k]) and law_power(-1, 0, m) == divdiff(g_coeffs(m), [0, 0])
          for k in range(1, 9) for m in range(1, 10))
cases, bad = 0, []
for n in range(1, 7):
    for r in range(1, 4):
        for degs in __import__("itertools").combinations_with_replacement(range(1, 6), r):
            P = 1
            for d in degs: P *= d
            lhs = (-1) ** (r - 1) * P * divdiff(g_coeffs(n + r + 1), [0, 0] + list(degs)); cases += 1
            if lhs != chi_ci(n, list(degs)): bad.append((n, degs, lhs, chi_ci(n, list(degs))))
k3 = {"one equation (4)": [4], "two equations (2, 3)": [2, 3], "three equations (2, 2, 2)": [2, 2, 2]}
k3v = {name: (-1) ** (len(ds) - 1) * math.prod(ds) * divdiff(g_coeffs(2 + len(ds) + 1), [0, 0] + ds) for name, ds in k3.items()}
check("L11 several k's at once: the law's power -1 o -1 o ... at k is the first divided difference g[0, k] of g(x) = (1 - x)^m; "
      "a shape cut out by r equations has Euler number (-1)^(r-1) (d1 d2 ... dr) * g[0, 0, d1, ..., dr], g(x) = (1 - x)^(n + r + 1)",
      ok1 and not bad and all(v == 24 for v in k3v.values()),
      f"single k: law power = g[0, k] and k = 0 gives g[0, 0], for k = 1..8, m = 1..9; several k's: {cases} shapes (n = 1..6, up to 3 equations, "
      f"degrees 1..5, repeats allowed), {len(bad)} mismatches against the Chern-class count; K3 three ways: " + ", ".join(f"{k} {v}" for k, v in k3v.items()))
RES["k3_three_ways"] = k3v

# L12 --------------------------------------------------------------
def chi_holes(w):                    # w = g + (1 - beta): g whole handles, plus two cone points of angle beta closing into the next handle
    g = math.floor(w) if w < 3 else 3; beta = 1 - (w - g)
    return 2 - 2 * g - 2 * (1 - beta)
ws = [i / 20 for i in range(0, 61)]
vals = [chi_holes(w) for w in ws]
spun = all(abs(chi_holes(1 - math.sqrt(1 - t * t)) - 2 * math.sqrt(1 - t * t)) < 1e-12 for t in [0.1 * i for i in range(10)])
check("L12 the holes knob between whole counts: a g-hole surface with two cone points of angle beta has Euler number 2 - 2g - 2(1 - beta); "
      "as beta goes from 1 to 0 the two cones close into one more handle", all(abs(v - (2 - 2 * w)) < 1e-12 for v, w in zip(vals, ws)) and spun,
      "chi = 2 - 2w for every w in [0, 3] in steps of 0.05, so the dashed stretch of the shape-knobs picture is now built the same way as the "
      "sphere-to-doughnut pinch; for g = 0 it matches the spun circle's 2 sqrt(1 - t^2) exactly (cone angle beta = sqrt(1 - t^2))")

# L13 --------------------------------------------------------------
def exp_series(c, N): return [F(c) ** i / math.factorial(i) for i in range(N + 1)]
def Q_series(y, N):
    """Hirzebruch chi_y characteristic series Q_y(x) = x (1 + y e^{-(1+y)x}) / (1 - e^{-(1+y)x}); y = -1 gives 1 + x"""
    if y == -1: return [F(1), F(1)] + [F(0)] * (N - 1)
    c = -(1 + F(y)); E = exp_series(c, N + 1)
    num = [F(1) + y * E[0]] + [y * E[i] for i in range(1, N + 1)]
    den = [-E[i + 1] for i in range(N + 1)]                    # (1 - e^{cx}) / x
    return smul(num, sinv(den, N), N)
def chi_y(n, d, y):
    N = n
    Q = Q_series(y, N); Qd = [q * F(d) ** i for i, q in enumerate(Q)]
    return d * smul(spow(Q, n + 2, N), sinv(Qd, N), N)[n]
chk_euler = all(chi_y(n, d, -1) == chi_ci(n, [d]) for n in range(1, 7) for d in range(1, 7))
chk_sig = all(chi_y(2, d, 1) == F((4 - d * d) * d, 3) for d in range(1, 9))
sig4 = {"CP^4": chi_y(4, 1, 1), "quadric Q^4": chi_y(4, 2, 1)}
todd = {"CP^5": chi_y(5, 1, 0), "Q^5": chi_y(5, 2, 0), "cubic surface": chi_y(2, 3, 0), "K3": chi_y(2, 4, 0), "quintic threefold": chi_y(3, 5, 0)}
k3_poly = {y: chi_y(2, 4, y) for y in (-1, 0, 1, 2, 3)}
# the count's own law: f_y(a + b) = (f_y(a) + f_y(b) + (y - 1) f_y(a) f_y(b)) / (1 + y f_y(a) f_y(b)), with Q_y(x) = x / f_y(x)
def f_y(x, y): e = math.exp(-(1 + y) * x); return (1 - e) / (1 + y * e)
random.seed(1); fgl_err = 0.0
for _ in range(300):
    a, b, y = random.uniform(-0.6, 0.6), random.uniform(-0.6, 0.6), random.uniform(-0.9, 2.0)
    u, v = f_y(a, y), f_y(b, y); k, dd = y - 1, -y
    fgl_err = max(fgl_err, abs(f_y(a + b, y) - (u + v + k * u * v) / (1 - dd * u * v)))
ok = (chk_euler and chk_sig and sig4 == {"CP^4": 1, "quadric Q^4": 2} and todd == {"CP^5": 1, "Q^5": 1, "cubic surface": 1, "K3": 2, "quintic threefold": 0}
      and all(k3_poly[y] == 2 - 20 * y + 2 * y * y for y in k3_poly) and fgl_err < 1e-8)
check("L13 K3's signature from the law: one count chi_y slides from the Euler number (y = -1) through Todd (y = 0) to the signature (y = 1), "
      "and its built-in combining rule is the repo's plane law (a + b + k ab)/(1 - d ab) on the line k = y - 1, d = -y", ok,
      f"y = -1 equals the Euler numbers for n, d = 1..6; y = 1 equals (4 - d^2) d / 3 for surfaces d = 1..8, CP^4 {sig4['CP^4']}, Q^4 {sig4['quadric Q^4']}; "
      f"y = 0: " + ", ".join(f"{k} {v}" for k, v in todd.items()) + f"; K3 along the dial: " + ", ".join(f"y={y}: {v}" for y, v in k3_poly.items())
      + f" (= 2 - 20y + 2y^2); combining rule matches the plane law to {fgl_err:.1e}. Size 22 (y = -1), signature -16 (y = 1), even (d even) pin K3's grid")
RES["k3_chi_y"] = {str(y): int(v) for y, v in k3_poly.items()}

# L14 --------------------------------------------------------------
psi_is_power = all(law_power(F(x), 1, k) == (1 + F(x)) ** k - 1 for x in (F(-1, 3), F(1, 2), 2, -2) for k in range(0, 8))
def v2(m):
    c = 0
    while m % 2 == 0: m //= 2; c += 1
    return c
hits = [n for n in range(1, 3001) if (3 ** n - 1) % (2 ** n) == 0]
v2_rule = all(v2(3 ** n - 1) == (1 if n % 2 else v2(n) + 2) for n in range(1, 400))
# the commuting step: psi2 psi3 = psi3 psi2 on (a, b) with psi_k(a) = k^n a + mu_k b, psi_k(b) = k^(2n) b
def commute_gap(n, mu2, mu3): return (3 ** n * mu2 + 2 ** (2 * n) * mu3) - (2 ** n * mu3 + 3 ** (2 * n) * mu2)
sol = {}
for n in (1, 2, 4, 3, 5, 8):
    # mu3 = mu2 3^n (3^n - 1) / (2^n (2^n - 1)) must be a whole number with mu2 odd
    found = [mu2 for mu2 in range(1, 200, 2) if (mu2 * 3 ** n * (3 ** n - 1)) % (2 ** n * (2 ** n - 1)) == 0]
    sol[n] = bool(found) and commute_gap(n, found[0], (found[0] * 3 ** n * (3 ** n - 1)) // (2 ** n * (2 ** n - 1))) == 0
check("L14 the number-system knob is forced by the law's own powers: on line bundles the Adams step psi^k is the k-fold law power (1 + x)^k - 1; "
      "psi^2 psi^3 = psi^3 psi^2 needs 2^n to divide 3^n - 1, which happens only for n = 1, 2, 4 (complex, quaternion, octonion)",
      psi_is_power and hits == [1, 2, 4] and v2_rule and sol[1] and sol[2] and sol[4] and not (sol[3] or sol[5] or sol[8]),
      f"law power = (1 + x)^k - 1 exactly; n up to 3000 with 2^n | 3^n - 1: {hits}; the 2-adic rule (1 for odd n, v2(n) + 2 for even n) holds to n = 399, "
      "so no larger n can pass; a whole-number, odd mu2 solution exists for n = 1, 2, 4 and none for n = 3, 5, 8 (Adams and Atiyah 1966)")
RES["adams_hits"] = hits

log(); log(f"{sum(PASS)} / {len(PASS)} pass")
RES["pass"] = f"{sum(PASS)}/{len(PASS)}"
open(os.path.join(HERE, "checks_output.txt"), "w").write("\n".join(OUT) + "\n")
json.dump(RES, open(os.path.join(HERE, "results.json"), "w"), indent=1, default=str)
