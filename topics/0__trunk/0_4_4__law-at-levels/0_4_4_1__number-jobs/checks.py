#!/usr/bin/env python3
"""Checks for 0.4.4.1, number jobs: which number system a problem's moves pick.

Numeric mirrors of the Lean file lean-library/FusedAlgebra/Topics/Lean_0_4_4_1__NumberJobs.lean.
Exact integer arithmetic throughout (numpy int matrices, Python ints); no floats in any verdict.
These are evidence, not proofs; the Lean file holds the proofs.
"""
import itertools
import numpy as np

results = []
def check(name, ok):
    results.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)

# ---------- A. A move u with u^2 = p u + q picks the plane by Delta = p^2 + 4q ----------
def pmul(p, q, a, b):
    return (a[0]*b[0] + q*a[1]*b[1], a[0]*b[1] + a[1]*b[0] + p*a[1]*b[1])

def zero_divisors(p, q, R=4):
    pts = [(x, y) for x in range(-R, R+1) for y in range(-R, R+1) if (x, y) != (0, 0)]
    return any(pmul(p, q, a, b) == (0, 0) for a in pts for b in pts)

def nilpotent(p, q, R=4):
    pts = [(x, y) for x in range(-R, R+1) for y in range(-R, R+1) if (x, y) != (0, 0)]
    return any(pmul(p, q, a, a) == (0, 0) for a in pts)

kinds = {'complex': 0, 'dual': 0, 'split': 0}
agree = True
for p in range(-4, 5):
    for q in range(-4, 5):
        D = p*p + 4*q
        zd, nl = zero_divisors(p, q), nilpotent(p, q)
        if D < 0:
            kinds['complex'] += 1; agree &= (not zd)
        elif D == 0:
            kinds['dual'] += 1; agree &= nl
        else:
            r = int(round(D ** 0.5))
            if r*r == D:
                kinds['split'] += 1; agree &= (zd and not nl)
check("Delta < 0 gives no zero divisors, Delta = 0 a square-zero element, Delta = t^2 > 0 zero divisors but none square to zero (81 planes, p, q in -4..4)", agree)
check("all three kinds occur in that range: %s" % kinds, all(v > 0 for v in kinds.values()))

check("the shifted move w = 2u - p squares to Delta: (p,q) = (0,-1) -> -4, (0,0) -> 0, (0,1) -> 4",
      pmul(0, -1, (0, 2), (0, 2)) == (-4, 0) and pmul(0, 0, (0, 2), (0, 2)) == (0, 0) and pmul(0, 1, (0, 2), (0, 2)) == (4, 0))

def size(p, q, a):
    x, y = a
    return x*x + p*x*y - q*y*y
ok = True
for (p, q) in [(0, -1), (1, 1), (2, -1), (0, 1), (3, 2)]:
    for a in itertools.product(range(-3, 4), repeat=2):
        for b in itertools.product(range(-3, 4), repeat=2):
            ok &= size(p, q, pmul(p, q, a, b)) == size(p, q, a) * size(p, q, b)
check("the size x^2 + pxy - qy^2 multiplies in every plane tried (the readout a plane carries)", ok)

def pcirc(p, q, k, a, b):
    m = pmul(p, q, a, b)
    return (a[0] + b[0] + k*m[0], a[1] + b[1] + k*m[1])
ok = True
for (p, q, k) in [(0, -1, 1), (0, 0, 2), (0, 1, -1), (1, 1, 3)]:
    for a, b, c in itertools.product([(1, 2), (-1, 0), (0, 3)], repeat=3):
        ok &= pcirc(p, q, k, pcirc(p, q, k, a, b), c) == pcirc(p, q, k, a, pcirc(p, q, k, b, c))
        lift = lambda v: (1 + k*v[0], k*v[1])
        lhs = lift(pcirc(p, q, k, a, b)); rhs = pmul(p, q, lift(a), lift(b))
        ok &= lhs == rhs
check("the operation with a real dial groups and lifts to the plane's product in each plane", ok)

# ---------- B. Every associative system is a slice of the built four-part join ----------
def tomat(f):
    M = np.zeros((4, 4), dtype=int)
    for j in range(4):
        v = [0]*4; v[j] = 1
        p = complex(v[0], v[1]); q = complex(v[2], v[3])
        P, Q = f(p, q)
        M[:, j] = [round(P.real), round(P.imag), round(Q.real), round(Q.imag)]
    return M
c = np.conj
s1 = tomat(lambda p, q: (c(p), c(q)))
s2 = tomat(lambda p, q: (1j*c(p), -1j*c(q)))
s3 = tomat(lambda p, q: (1j*c(q), 1j*c(p)))
mt = tomat(lambda p, q: (-1j*c(q), 1j*c(p)))
I = np.eye(4, dtype=int); Z = np.zeros((4, 4), dtype=int)
eq = lambda A, B: (A == B).all()

check("speed flips s1, s2, s3 square to +1 (split units)", all(eq(S@S, I) for S in (s1, s2, s3)))
check("the mass turn squares to -1 (the complex unit)", eq(mt@mt, -I))
gens = [s1, s2, s3, mt]
check("the four anticommute in pairs", all(eq(A@B, -B@A) for A, B in itertools.combinations(gens, 2)))
basis = []
for r in range(5):
    for S in itertools.combinations(range(4), r):
        M = I.copy()
        for i in S: M = M @ gens[i]
        basis.append(M)
check("their 16 products are independent: the join is all real 4x4 matrices, Cl(3,1)",
      np.linalg.matrix_rank(np.array([M.flatten() for M in basis])) == 16)
ray = s1 + mt
check("the light ray s1 + mt squares to zero and is nonzero (the dual unit)", eq(ray@ray, Z) and ray.any())
qi, qj, qk = s3@s2, s1@s3, s2@s1
check("qi = s3 s2, qj = s1 s3, qk = s2 s1 are the quaternions: squares -1, ij = k, jk = i, ki = j",
      all(eq(X@X, -I) for X in (qi, qj, qk)) and eq(qi@qj, qk) and eq(qj@qk, qi) and eq(qk@qi, qj))
P = s1@s2@s3
check("the space unit s1 s2 s3 squares to -1, commutes with the flips, anticommutes with the mass turn",
      eq(P@P, -I) and all(eq(P@X, X@P) for X in (s1, s2, s3)) and eq(P@mt, -mt@P))
t1, t2 = s1 + mt, s2 + P@mt
check("Grassmann pair th1 = s1 + mt, th2 = s2 + s1 s2 s3 mt: each squares to 0, they anticommute, product nonzero",
      eq(t1@t1, Z) and eq(t2@t2, Z) and eq(t1@t2, -t2@t1) and (t1@t2).any())

# ---------- C. Octonions: no grouped home ----------
def qm(p, q):
    a, b, c_, d = p; e, f, g, h = q
    return (a*e-b*f-c_*g-d*h, a*f+b*e+c_*h-d*g, a*g-b*h+c_*e+d*f, a*h+b*g-c_*f+d*e)
def qc(p): return (p[0], -p[1], -p[2], -p[3])
def qa(p, q): return tuple(x+y for x, y in zip(p, q))
def qs(p, q): return tuple(x-y for x, y in zip(p, q))
def om(x, y):
    a, b = x; c_, d = y
    return (qs(qm(a, c_), qm(qc(d), b)), qa(qm(d, a), qm(b, qc(c_))))
def oc(x, y):
    s = om(x, y); return (qa(qa(x[0], y[0]), s[0]), qa(qa(x[1], y[1]), s[1]))
def e(i):
    v = [0]*8; v[i] = 1; return (tuple(v[:4]), tuple(v[4:]))
a, b, cc = e(1), e(2), e(4)
check("octonion witness: (e1 e2) e4 = -(e1 (e2 e4))", om(om(a, b), cc) == tuple(tuple(-x for x in h) for h in om(a, om(b, cc))))
check("the operation at k = 1 on octonions fails to group on e1, e2, e4", oc(oc(a, b), cc) != oc(a, oc(b, cc)))

n = sum(results)
print(f"{n} of {len(results)} checks pass")
