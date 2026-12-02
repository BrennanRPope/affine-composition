"""Checks for 6.1.1.30.1, a dial to level 2. Run through tools/run_checks.py.
G = mathematics (sympy exact or whole-number counts); P = polish. Numbers are evidence, not proofs."""
import json, os, re, random
import sympy as sp
from math import comb

res = []
def check(name, ok, info=''):
    res.append(ok); print(('PASS ' if ok else 'FAIL ') + name + (f'   [{info}]' if info else ''))
here = os.path.dirname(os.path.abspath(__file__)); data = {}
s1, s2, X = sp.symbols('s1 s2 X')

def third_point(c, sa, sb):
    """Node y^2 = x^2 (x + c): the point with line-through-node slope s is (s^2 - c, s(s^2 - c)).
    Return the slope parameter of the third point on the chord through two such points."""
    P = (sa**2 - c, sa*(sa**2 - c)); Q = (sb**2 - c, sb*(sb**2 - c))
    lam = (Q[1] - P[1]) / (Q[0] - P[0]); nu = P[1] - lam*P[0]
    # x^3 + c x^2 - (lam x + nu)^2 = 0 has roots xP + xQ + xR = lam^2 - c
    xR = sp.simplify(lam**2 - c - P[0] - Q[0]); yR = sp.simplify(lam*xR + nu)
    return sp.simplify(yR / xR)

# G1, G2: the node's group is multiplication, and the dial k is the gap between its tangent slopes
random.seed(1); ok = True; samples = []
for c in [sp.Integer(1), sp.Integer(4), sp.Rational(9, 4)]:
    r = sp.sqrt(c); phi = lambda s: (s - r) / (s + r)
    for _ in range(6):
        sa, sb = sp.Rational(random.randint(3, 40), random.randint(1, 9)), sp.Rational(-random.randint(3, 40), random.randint(1, 9))
        if abs(sa) <= r or abs(sb) <= r or sa == sb: continue
        sr = third_point(c, sa, sb)
        ok &= sp.simplify(phi(sa) * phi(sb) * phi(sr) - 1) == 0
        samples.append(str(c))
check('G1 on the node y^2 = x^2 (x + c), three points on a line have phi-values multiplying to 1, phi = (s - sqrt c)/(s + sqrt c): the chord rule is multiplication (exact, 3 nodes x 6 chords)', ok)
t, c = sp.symbols('t c', positive=True)
# near the identity, s = -1/t (t = -x/y, the standard parameter); a = (phi - 1)/k with k = 2 sqrt c
a_of_t = sp.series(((-1/t - sp.sqrt(c)) / (-1/t + sp.sqrt(c)) - 1) / (2*sp.sqrt(c)), t, 0, 3).removeO()
check('G2 with k = 2 sqrt c, the coordinate a = (phi - 1)/k starts as a = t + ..., so 1 + k a multiplies and a composes as a + b + k ab: the dial k is the gap between the node\'s two tangent slopes +-sqrt c',
      sp.simplify(a_of_t.coeff(t, 1) - 1) == 0 and sp.simplify(a_of_t.coeff(t, 0)) == 0, f'a = {sp.simplify(a_of_t)}')

# G3: the cusp is plain addition (k = 0)
ok = True
for _ in range(8):
    sa, sb = sp.Rational(random.randint(1, 30), random.randint(1, 7)), sp.Rational(-random.randint(1, 30), random.randint(1, 7))
    if sa == -sb: continue
    sr = third_point(sp.Integer(0), sa, sb)
    ok &= sp.simplify(1/sa + 1/sb + 1/sr) == 0
check('G3 on the cusp y^2 = x^3 (c = 0, the tangent slopes meet), three points on a line have 1/s summing to 0: the chord rule is plain addition, the dial at k = 0 (exact, 8 chords)', ok)

# G4, G5: Legendre family y^2 = x(x - 1)(x - lam): supersingular lam are the roots of the Hasse polynomial
def hasse(p):
    m = (p - 1) // 2
    return [comb(m, i)**2 % p for i in range(m + 1)]
P = [q for q in sp.primerange(5, 200)]
ok = all(hasse(q)[0] % q == 1 and sum(hasse(q)) % q != 0 for q in P)
check('G4 the Hasse polynomial H_p(lam) = sum C(m, i)^2 lam^i (m = (p - 1)/2) is 1 at lam = 0 and C(2m, m), not 0, at lam = 1 mod p, for every prime 5 <= p < 200: level 2 never sits at the node ends lam = 0, 1, nor anywhere p-adically near them',
      ok)
L = sp.symbols('L'); ok = True
for q in [q for q in P if q < 80]:
    H = sp.Poly(sum(cf * L**i for i, cf in enumerate(hasse(q))), L, modulus=q)
    ok &= H.degree() == (q - 1)//2 and sp.gcd(H, H.diff(L)).degree() == 0
check('G5 for every prime 5 <= p < 80 the Hasse polynomial has (p - 1)/2 distinct roots: exactly (p - 1)/2 knob settings are level 2 at p (Igusa), the rest level 1', ok)

def legendre_symbol(a, p):
    a %= p
    if a == 0: return 0
    return 1 if pow(a, (p - 1)//2, p) == 1 else -1
def ap(lam, p):
    return -sum(legendre_symbol(x * (x - 1) * (x - lam), p) for x in range(p))
heat = {}; ok = True
for q in [q for q in P if q < 110]:
    roots = [l for l in range(q) if sum(cf * pow(l, i, q) for i, cf in enumerate(hasse(q))) % q == 0]
    byap = [l for l in range(2, q) if ap(l, q) % q == 0]
    ok &= roots == byap; heat[q] = roots
check('G6 for 5 <= p < 110, the knob settings lam in F_p where H_p vanishes are exactly those whose curve has a_p = 0 mod p (point count), so the heat map in figure 2 is checked two ways', ok)
data['heat'] = {str(k): v for k, v in heat.items()}

# G7: fixed knob settings, many primes
PR = list(sp.primerange(5, 3000)); rows = {}
for lam in [-1, 3, 5]:
    rows[lam] = [q for q in PR if (lam - 0) % q not in (0, 1) and ap(lam % q, q) % q == 0]
cm_ok = rows[-1] == [q for q in PR if q % 4 == 3]
check('G7 the knob setting lam = -1 (y^2 = x^3 - x, complex multiplication by i) is level 2 at exactly the primes p = 3 mod 4 below 3000, half of them',
      cm_ok, f'{len(rows[-1])} of {len(PR)} primes')
check('G8 the settings lam = 3 and lam = 5 (no complex multiplication) are level 2 at only a few primes below 3000, but at some (Elkies: infinitely many)',
      0 < len(rows[3]) < 40 and 0 < len(rows[5]) < 40, f'lam = 3: {rows[3]}; lam = 5: {rows[5]}')
data['rows'] = {str(k): v for k, v in rows.items()}; data['nprimes'] = len(PR)

# G9: the elliptic rule bends: x -> a (+) x is not a straight line
Y = sp.symbols('Y')
euler = (X * sp.sqrt(1 - Y**4) + Y * sp.sqrt(1 - X**4)) / (1 + X**2 * Y**2)
bend = sp.diff(euler.subs(X, sp.Rational(1, 2)), Y, 2).subs(Y, sp.Rational(1, 3))
check('G9 the lemniscate\'s addition X (+) Y = (X sqrt(1 - Y^4) + Y sqrt(1 - X^4))/(1 + X^2 Y^2) bends in Y (second derivative at X = 1/2, Y = 1/3 is not 0), while a + x + k ax is straight in x',
      sp.N(bend) != 0 and sp.diff(X + Y + 2*X*Y, Y, 2) == 0, f'{sp.N(bend):.4f}')

# Polish
lean = open(os.path.join(here, 'lean', 'Lean_6_1_1_30_1__StraightLines.lean'), encoding='utf-8').read()
check('P1 the Lean file states straight_comm_forces_slope and straight_comm_is_operation and has no sorry',
      'theorem straight_comm_forces_slope' in lean and 'theorem straight_comm_is_operation' in lean and 'sorry' not in lean.split('-/', 1)[1])
readme = open(os.path.join(here, 'README.md'), encoding='utf-8').read()
check('P2 the README opens with the tree header and says plainly whether the bigger rule would improve the theory',
      readme.splitlines()[2].startswith('**Tree [6.1.1.30.1-') and 'improve' in readme.split('## ')[1].lower())
check('P3 the README has Assumptions and Known vs new sections', '## Assumptions' in readme and '## Known vs new' in readme)
check('P4 every figure the README shows exists', all(os.path.exists(os.path.join(here, f)) for f in re.findall(r'\]\((figures/[^)]+)\)', readme)))
check('P5 the README does not call the theory "the law"', not re.search(r'\bthe law\b', readme, re.I))
json.dump(data, open(os.path.join(here, 'data.json'), 'w'), indent=0)
print(f'\n{sum(res)} of {len(res)} pass')
