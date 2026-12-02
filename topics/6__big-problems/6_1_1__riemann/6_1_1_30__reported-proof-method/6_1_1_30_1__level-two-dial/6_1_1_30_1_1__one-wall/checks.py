"""Checks for 6.1.1.30.1.1, one wall forces the operation. Run through tools/run_checks.py.
G = mathematics (exact rational arithmetic); P = polish. The Lean file proves the general statements."""
import json, os, re, random
from fractions import Fraction as Q

res = []
def check(name, ok, info=''):
    res.append(ok); print(('PASS ' if ok else 'FAIL ') + name + (f'   [{info}]' if info else ''))
here = os.path.dirname(os.path.abspath(__file__)); data = {}
random.seed(7)
rnd = lambda: Q(random.randint(-40, 40), random.randint(1, 9))

def closed(m, pts):
    return all(m(m(a) * x + a) == m(a) * m(x) for a in pts for x in pts)

# G1: the operation's slope 1 + k a is closed, has one wall at -1/k, and its elements commute
ok = True
for k in [Q(1), Q(-1, 2), Q(3, 7)]:
    m = lambda a, k=k: 1 + k * a
    pts = [rnd() for _ in range(25)] + [-1 / k]
    ok &= closed(m, pts) and m(-1 / k) == 0
    ok &= all(m(a) * x + a == m(x) * a + x for a in pts for x in pts)
check('G1 slope 1 + k a (k = 1, -1/2, 3/7): chaining two lines gives another element\'s line, the one wall is -1/k, and order never matters (exact, 26 x 26 pairs each)', ok)

# G2: the key step, a tilted line's fixed point is forced to slope 0, on random closed families
ok = True; walls = []
for k in [Q(2), Q(-3, 5)]:
    m = lambda a, k=k: 1 + k * a
    for _ in range(20):
        a = rnd()
        if m(a) in (0, 1): continue
        c = a / (1 - m(a))
        ok &= (m(a) * c + a == c) and m(c) == 0
        walls.append(str(c))
check('G2 every tilted element a pins the point a/(1 - m(a)), and closure forces slope 0 there: every pinned point is the wall', ok, f'pinned points {sorted(set(walls))}')

# G3: one wall can't be dropped: slope 1 at 0 and 0 elsewhere is closed (every nonzero element a constant map)
m = lambda a: Q(1) if a == 0 else Q(0)
pts = [rnd() for _ in range(25)] + [Q(0)]
check('G3 without "one wall": m(0) = 1 and m = 0 elsewhere is closed but is not the operation (every nonzero element sends everything to one point)', closed(m, pts))

# G4: the numbers must allow division: on whole numbers, slope (-1)^a is closed with no wall at all
mz = lambda a: 1 if a % 2 == 0 else -1
zs = range(-30, 31)
okz = all(mz(mz(a) * x + a) == mz(a) * mz(x) for a in zs for x in zs)
notop = any(mz(a) != 1 + (mz(1) - 1) * a for a in zs)
check('G4 on whole numbers slope (-1)^a is closed, has no wall, and is not the operation: its tilted element a = 1 would pin the point 1/2, which is not a whole number', okz and notop)

# G5: mixing two dials: a line from each composes to a line whose pinned point is neither wall
k1, k2 = Q(1), Q(-1, 2)
a, b = Q(2), Q(3)
m1, m2 = 1 + k1 * a, 1 + k2 * b
slope, icpt = m1 * m2, m1 * b + a
pin = icpt / (1 - slope)
slope_o, icpt_o = m2 * m1, m2 * a + b
check('G5 a line from dial k = 1 then one from k = -1/2 gives a composite pinning a third point, neither wall, and the other order gives another intercept: order matters once dials mix',
      pin not in (-1 / k1, -1 / k2) and icpt != icpt_o, f'walls -1 and 2, composite pins {pin}; intercepts {icpt} vs {icpt_o}')
data.update({'G5': {'pin': str(pin), 'icpt': str(icpt), 'icpt_other_order': str(icpt_o)}})

# Polish
readme = open(os.path.join(here, 'README.md'), encoding='utf-8').read()
check('P1 README opens with the tree header', readme.splitlines()[2].startswith('**Tree [6.1.1.30.1.1-'))
check('P2 README has Assumptions and Known vs new sections', '## Assumptions' in readme and '## Known vs new' in readme)
check('P3 every figure the README shows exists', all(os.path.isfile(os.path.join(here, f)) for f in re.findall(r'\]\((figures/[^)]+)\)', readme)))
check('P4 the theory is never called "the law" in prose', not re.search(r'\bthe law\b', readme, re.I))
lean = open(os.path.join(here, 'lean', 'Lean_6_1_1_30_1_1__OneWall.lean'), encoding='utf-8').read()
check('P5 the Lean file has no sorry or axiom and names the three theorems the README cites',
      'sorry' not in lean and not re.search(r'^\s*axiom\b', lean, re.M)
      and all(n in lean for n in ['one_wall_forces_slope', 'one_wall_commutes', 'fixed_point_is_wall']))

json.dump(data, open(os.path.join(here, 'data.json'), 'w'), indent=1)
print(f'{sum(res)} of {len(res)} pass')
