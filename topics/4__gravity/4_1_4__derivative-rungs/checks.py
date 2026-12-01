"""Checks for 4.1.4: does each derivative rung compose one hyperoperation higher under a boost?

Exact (sympy) except R8, which takes a numeric limit. Run through tools/run_checks.py.
"""
import sympy as sp
from rungs import D, B, B1, B2, a, NMAX, lab_rungs, boost, stretch

passed = failed = 0


def check(name, ok):
    global passed, failed
    print(("PASS " if ok else "FAIL ") + name)
    passed += bool(ok)
    failed += (not ok)


U = lab_rungs()
w = stretch(D, B)
v = (B**2 - 1) / (B**2 + 1)
u = U[0]

# R1 velocity: Einstein's addition, and the law at k = 1 through d(u) = 2u/(1 - u) (claim C10)
up = boost(u, B)
check("R1a velocity rung: u' = (u + v)/(1 + uv)", sp.cancel(up - (u + v) / (1 + u * v)) == 0)
d = lambda x: 2 * x / (1 - x)
check("R1b velocity rung is the law: d(u') = d(u) + d(v) + d(u) d(v)",
      sp.cancel(d(up) - (d(u) + d(v) + d(u) * d(v))) == 0)

# R2 proper rungs don't move: proper acceleration a1 = gamma^3 * lab acceleration, same in both frames
gam = (D**2 + 1) / (2 * D)
check("R2a proper acceleration = cosh^3(theta) * lab acceleration", sp.cancel(gam**3 * U[1] - a[0]) == 0)
check("R2b ... and the boosted lab acceleration gives the same proper acceleration",
      sp.cancel(boost(gam, B)**3 * boost(U[1], B) - a[0]) == 0)

# R3 slope of rung n is w^(n+1), n = 1..5
slopes_ok = sp.cancel(sp.diff(up, D) / sp.diff(u, D) - w**2) == 0
for n in range(2, NMAX + 1):
    top = a[n - 2]
    slopes_ok &= sp.cancel(sp.diff(boost(U[n - 1], B), top) / sp.diff(U[n - 1], top) - w**(n + 1)) == 0
check("R3 every lab rung n = 1..5 has slope w^(n+1) under the boost, w = dt/dt'", slopes_ok)

# R4 acceleration: pure multiplication, a' = w^3 a, no shift
check("R4 acceleration rung multiplies: a' = w^3 a exactly", sp.cancel(boost(U[1], B) - w**3 * U[1]) == 0)

# R5 jerk: a shift appears, built from acceleration squared
b3 = sp.cancel(boost(U[2], B) - w**4 * U[2])
ratio = sp.cancel(b3 / U[1]**2)
check("R5a jerk rung has a shift b3 != 0 (affine, not pure multiplication)", b3 != 0)
check("R5b the shift is (acceleration)^2 times a factor of D and B alone", not (ratio.free_symbols & set(a)))
check("R5c the shift is 3 a^2 (u - u') w^4 / (1 - u^2): jerk' = w^4 (jerk + 3a^2 (u - u')/(1 - u^2))",
      sp.cancel(b3 - 3 * U[1]**2 * (u - up) * w**4 / (1 - u**2)) == 0)
b4 = sp.cancel(boost(U[3], B) - w**5 * U[3])
check("R5d snap rung also has a shift, built from lower rungs only",
      b4 != 0 and sp.diff(b4, a[2]) == 0)

# R6 the jerk map y -> m y + b is not on any one dial (m = 1 + k b with fixed k)
m3 = w**4
kval = lambda subs: sp.nsimplify(((m3 - 1) / b3).subs(subs))
k1 = kval({D: 2, B: 3, a[0]: 1, a[1]: 0})
k2 = kval({D: 2, B: 3, a[0]: 2, a[1]: 0})
check("R6 jerk rung's (slope - 1)/shift changes with the state (%s vs %s): affine, but on no fixed dial" % (k1, k2),
      k1 != k2)

# R7 two boosts = one: the stretch is a cocycle and the jerk maps compose as affine maps
check("R7a stretch cocycle w(D,B1) w(B1 D,B2) = w(D,B1 B2)",
      sp.cancel(stretch(D, B1) * stretch(B1 * D, B2) - stretch(D, B1 * B2)) == 0)
m_ = lambda d0, b0: stretch(d0, b0)**4
b3gen = lambda d0, b0: sp.cancel((boost(U[2], B) - w**4 * U[2]).subs({B: b0}).subs(D, d0))
lhs = sp.cancel(m_(B1 * D, B2) * b3gen(D, B1) + b3gen(B1 * D, B2))
rhs = b3gen(D, B1 * B2)
check("R7b jerk maps compose as y = mx + b maps do: (m2 m1, m2 b1 + b2) is the one-boost map", sp.cancel(lhs - rhs) == 0)

# R8 Galilean limit: with c restored, rung 1 adds and every higher rung is left alone
import math
def phys(c, uu, aa, jj, vv):
    th, ph = math.atanh(uu / c), math.atanh(vv / c)
    Dn, Bn = math.exp(th), math.exp(ph)
    a1 = (aa / c) * math.cosh(th)**3
    j_expr = U[2].subs({D: Dn, a[0]: a1})
    a2 = float(sp.solve(sp.Eq(j_expr, jj / c), a[1])[0])
    sub = {D: Bn * Dn, a[0]: a1, a[1]: a2}
    return [c * float(U[0].subs(sub)), c * float(U[1].subs(sub)), c * float(U[2].subs(sub))]
uu, aa, jj, vv = 3.0, 2.0, 5.0, 4.0
gal = phys(1e7, uu, aa, jj, vv)
check("R8 c -> infinity: u' -> u + v, a' -> a, jerk' -> jerk (Galilean: add, then nothing) %s" %
      [round(x, 6) for x in gal], abs(gal[0] - 7) < 1e-5 and abs(gal[1] - 2) < 1e-5 and abs(gal[2] - 5) < 1e-5)

# R9 the bound: power is not associative, so no group action carries it (Lean: DerivativeRungs.no_high_rung)
check("R9 power is not associative: (2^2)^3 = 64 but 2^(2^3) = 256", (2**2)**3 != 2**(2**3))

print("%d pass, %d fail" % (passed, failed))
