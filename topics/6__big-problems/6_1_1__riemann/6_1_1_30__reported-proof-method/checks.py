"""Checks for 6.1.1.30, the reported proof's method beside the operation.
Run through the runner: python3 tools/run_checks.py topics/6__big-problems/6_1_1__riemann/6_1_1_30__reported-proof-method
G = mathematics (exact fractions or sympy); P = polish. Numbers are evidence, not proofs."""
import json, math, os, re
import sympy as sp
from series import *

res = []
def check(name, ok, info=''):
    res.append(ok); print(('PASS ' if ok else 'FAIL ') + name + (f'   [{info}]' if info else ''))

N = 241
s = sl_coeffs(N); A = derivs_at_zero(s)
data = {}

# --- The paper's lemniscate example (its section I.3), recomputed from scratch ---
check('G1 the derivatives A_n = sl^(n)(0) of the lemniscate sine are integers for n <= 241 (exact)',
      all(a.denominator == 1 for a in A))
check('G2 A_n = 0 unless n = 1 mod 4 (n <= 241), as the paper says',
      all((A[n] == 0) == (n % 4 != 1) for n in range(1, N + 1)))
t17 = {p: vp(A[17], p) for p in [3, 5, 7, 11, 13]}
check('G3 the paper\'s n = 17 row: exponent of 3 is 6, of 7 is 2, of 11 is 1, of the split primes 5 and 13 is 0',
      t17 == {3: 6, 5: 0, 7: 2, 11: 1, 13: 0}, f'A_17 = {int(A[17])}')
data['A17'] = int(A[17]); data['n17'] = t17

ns = [n for n in range(1, N + 1) if n % 4 == 1]
P = [q for q in primes(60) if q > 2]
inert = [q for q in P if q % 4 == 3]; split = [q for q in P if q % 4 == 1]
dev = {q: [vp(A[n], q) - n * q / (q * q - 1) for n in ns] for q in inert}
maxdev = max(abs(x) for q in inert for x in dev[q])
check('G4 inert primes (p = 3 mod 4, p < 60): v_p(A_n) stays within 5 of the smooth line n p/(p^2 - 1) for every n <= 241',
      maxdev < 5, f'largest gap {maxdev:.3f}')
legdev = max(abs(legendre(n, q) - n / (q - 1)) for q in inert for n in ns)
data['inert_max_gap'] = round(maxdev, 4); data['factorial_max_gap'] = round(legdev, 4)
spl = max(vp(A[n], q) for q in split for n in ns)
check('G5 split primes (p = 1 mod 4, p < 60): v_p(A_n) stays small (no growth with n) for n <= 241',
      spl <= 3, f'largest exponent {spl}')
data['split_max_exponent'] = spl
data['curves'] = {str(q): [vp(A[n], q) for n in ns] for q in [3, 5, 7, 11, 13]}
data['ns'] = ns
data['legendre3'] = [legendre(n, 3) for n in range(1, N + 1)]

# --- Heights: the [p]-series' leading degree mod p ---
M = 53; l = log_coeffs(M); s53 = s[:M + 1]
lead = {}
for q in [3, 5, 7, 13]:
    ps = compose(s53, [q * x for x in l], M)
    lead[q] = (p_series_lead(ps, q), min(vp(c, q) for c in ps if c))
check('G6 lemniscate formal group: [p](t) = sl(p l(t)) has p-integral coefficients and leading unit term t^(p^2) at inert 3, 7 (height 2), t^p at split 5, 13 (height 1)',
      lead[3][0] == 9 and lead[7][0] == 49 and lead[5][0] == 5 and lead[13][0] == 13 and all(v[1] >= 0 for v in lead.values()),
      str({q: lead[q][0] for q in lead}))
data['lemniscate_p_lead'] = {str(q): lead[q][0] for q in lead}

x, y, z, t, k = sp.symbols('x y z t k')
op = lambda a, b, kk: a + b + kk * a * b
oplead = {}
ok = True
for kk in [1, 2, 3, 6]:
    for q in [3, 5, 7]:
        pser = sp.Poly(sp.expand(((1 + kk * x) ** q - 1) / kk), x).all_coeffs()[::-1]
        d = p_series_lead([sp.Rational(c) for c in pser], q)
        want = None if kk % q == 0 else q
        ok &= (d == want); oplead[f'k={kk},p={q}'] = d
check('G7 the operation a + b + k ab: [p](x) = ((1 + kx)^p - 1)/k leads with x^p when p does not divide k (height 1) and vanishes mod p when it does (height infinite, additive); never x^(p^2)',
      ok, str(oplead))
data['operation_p_lead'] = {kk: v for kk, v in oplead.items()}

# --- The operation's exponential: derivatives carry no prime information ---
ex = (sp.exp(k * t) - 1) / k
check('G8 the operation\'s exponential (e^(kt) - 1)/k (its logarithm is log(1 + ka)/k) has n-th derivative k^(n-1) at 0, n <= 20 (exact)',
      all(sp.simplify(sp.diff(ex, t, n).subs(t, 0) - k ** (n - 1)) == 0 for n in range(1, 21)))
ok = all(abs(sum(vp(kk ** (n - 1), q) * math.log(q) for q in primes(kk)) - (n - 1) * math.log(kk)) < 1e-9
         for kk in [2, 6, 12, 30] for n in range(2, 40))
check('G9 so for whole-number k, the primes dividing k^(n-1) account for its whole size: sum v_p log p = log|k^(n-1)|, no primes beyond those of k ever appear',
      ok)

# --- Bound: the operation is every polynomial formal group law in one variable ---
def general_poly(deg):
    cs = {}; F_ = x + y
    for i in range(1, deg + 1):
        for j in range(1, deg + 1 - i):
            c = sp.Symbol(f'c{min(i,j)}_{max(i,j)}'); cs[c] = 1; F_ += c * x ** i * y ** j
    return F_, list(cs)
results = {}
for deg in [3, 4, 5]:
    Fp, cs = general_poly(deg)
    assoc = sp.expand(Fp.subs({x: Fp, y: z}, simultaneous=True) - Fp.subs({y: Fp.subs({x: y, y: z}, simultaneous=True)}, simultaneous=True))
    eqs = sp.Poly(assoc, x, y, z).coeffs()
    sol = sp.solve(eqs, cs, dict=True)
    forms = [sp.factor(sp.expand(Fp.subs(sv))) for sv in sol]
    c11 = sp.Symbol('c1_1')
    results[deg] = all(sp.expand(f - (x + y + c11 * x * y)) == 0 for f in forms)
check('G10 every symmetric polynomial F(x, y) = x + y + (terms in xy) of degree <= 5 that is associative is x + y + c xy: the operation is the whole family of polynomial one-variable formal group laws (sympy; the general statement is known)',
      all(results.values()), str(results))

# --- Polish ---
here = os.path.dirname(os.path.abspath(__file__))
readme = open(os.path.join(here, 'README.md'), encoding='utf-8').read()
check('P1 the README opens with the tree header and says plainly whether this is a lead',
      readme.splitlines()[2].startswith('**Tree [6.1.1.30-') and 'not a lead' in readme.split('## ')[1].lower())
check('P2 the README has Assumptions and Known vs new sections',
      '## Assumptions' in readme and '## Known vs new' in readme)
check('P3 every figure the README shows exists',
      all(os.path.exists(os.path.join(here, f)) for f in re.findall(r'\]\((figures/[^)]+)\)', readme)))
check('P4 the README cites the paper by its address', 'math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/zeta-paper.pdf' in readme)
check('P5 the README does not call the theory "the law"', not re.search(r'\bthe law\b', readme, re.I))

json.dump(data, open(os.path.join(here, 'data.json'), 'w'), indent=1)
print(f'\n{sum(res)} of {len(res)} pass')
