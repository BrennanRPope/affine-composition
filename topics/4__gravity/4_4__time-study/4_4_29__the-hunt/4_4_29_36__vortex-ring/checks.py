"""Checks for page 4.4.29.36 (vortex rings on the 3D clock net).

Reads runs_results.json (from runs.py) and runs three short live checks. About 20 s.
"""
import json
from pathlib import Path
import numpy as np
from ring import ring_phase, ring_shape, run_x2, pull, cost, wrap

HERE = Path(__file__).parent
RES = json.loads((HERE / 'runs_results.json').read_text())
results = []


def check(name, ok, detail):
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'} {name}: {detail}")


def runs(kind):
    return [r for r in RES if r['kind'] == kind]


def gone(r):
    for q in r['rows']:
        if q[1] == 0:
            return q[0]
    return None


def find(kind, **kw):
    return next(r for r in RES if r['kind'] == kind and all(abs(r['args'].get(k, -99) - v) < 1e-9 for k, v in kw.items()))


# T1: with momentum every ring at rest dies; it reaches a quarter of its radius at about the time
# a thin string pulled by its own tension does (R0 arccos(1/4)), a little later for big rings
def quarter(r):
    R0 = r['rows'][0][2]
    for q in r['rows']:
        if q[2] < R0 / 4:
            return q[0]


x2 = runs('x2')
ratios = {r['args']['R']: quarter(r) / (r['args']['R'] * np.arccos(0.25)) for r in x2}
check('T1 momentum rings all collapse at about light speed',
      all(gone(r) is not None for r in x2) and all(0.9 < v < 1.4 for k, v in ratios.items() if k >= 6),
      'time to a quarter radius / string time: ' + ', '.join(f'R={k}: {v:.2f}' for k, v in sorted(ratios.items())))

# T2: momentum runs keep their energy (no hidden loss)
drift = max(abs(r['rows'][-1][4] - r['rows'][0][4]) / r['rows'][0][4] for r in x2 + runs('boost'))
check('T2 energy kept with momentum', drift < 5e-3, f'largest relative drift {drift:.1e}')

# T3: plain sync: every ring gone, none stuck to the grain, up to R = 28
x1 = runs('x1')
outs = {r['args']['R']: r['outcome'] for r in x1}
check('T3 plain-sync rings all shrink away', all(v == 'gone' for v in outs.values()), str(outs))

# T4: plain sync: area falls at a steady rate, so the lifetime grows about as R^2
Rs = np.array([r['args']['R'] for r in x1 if r['args']['R'] >= 6], float)
Ts = np.array([gone(r) for r in x1 if r['args']['R'] >= 6], float)
p = np.polyfit(np.log(Rs), np.log(Ts), 1)[0]
check('T4 sync lifetime grows like R^2', 1.6 < p < 2.3, f'lifetime ~ R^{p:.2f}')

# T5: sent along its axis at 0.6 or 0.9 of light speed, the ring moves only a few cells (the
# push leaves as waves, as for C78's kept turns) and dies at about the same time as at rest
base = gone(find('x2', R=12))
lines = []
ok = True
for v in (0.6, 0.9):
    r = find('boost', R=12, v=v)
    zs = [q[3][2] for q in r['rows'] if q[3]]
    moved = abs(zs[-1] - zs[0])
    tg = gone(r)
    ok &= tg is not None and moved < 5 and abs(tg / base - 1) < 0.2
    lines.append(f'v={v}: moved {moved:.1f} cells (a free ring would go {v * tg:.0f}), gone at {tg} (at rest {base})')
check('T5 a pushed ring barely moves and still dies', ok, '; '.join(lines))

# T6: linked with a straight kept turn, or wound twice, the ring still goes
def qt(kind, **kw):
    return quarter(find(kind, **kw))


tw = {k: qt(k, R=10, line=1) for k in ('twist2', 'twist1')}
db = {k: gone(find(k, R=10, n=2)) for k in ('double2', 'double1')}
ok = all(v is not None for v in list(tw.values()) + list(db.values()))
check('T6 link and double winding do not save it', ok,
      f'linked ring at a quarter radius by {tw} (plain: momentum {qt("x2", R=10)}, sync {qt("x1", R=10)}); '
      f'doubled ring gone by {db} (plain: momentum {gone(find("x2", R=10))}, sync {gone(find("x1", R=10))})')

# T7 (borrowed row): the Gross-Pitaevskii ring keeps its size and travels at Kelvin's speed
lines, ok = [], True
for r in runs('gp'):
    R0, xi = r['args']['R'], r['args']['xi']
    Rs_ = np.array([q[2] for q in r['rows']])
    zs = np.array([q[3][2] for q in r['rows']])
    ts = np.array([q[0] for q in r['rows']])
    v = abs(np.polyfit(ts, zs, 1)[0])
    vk = (np.log(8 * R0 / xi) - 0.615) / (2 * R0)
    keep = Rs_.min() / R0
    ok &= keep > 0.8 and abs(v / vk - 1) < 0.25 and (Rs_ > 0).all()
    lines.append(f'R={R0}, xi={xi}: smallest radius {keep:.2f} R0, speed {v:.3f} vs {vk:.3f}')
check('T7 borrowed fluid ring holds and travels', ok, '; '.join(lines))

# T8 (live): k drops out. A cell is the element a on dial k with 1 + k a = e^{i theta}; the
# link cost written through the lift, 1 - Re[(1 + k a_j) / (1 + k a_i)], contains no k.
rng = np.random.default_rng(3)
th = rng.uniform(-np.pi, np.pi, 1000)
worst = 0.0
for k in (0.5, 2.0, -1.0, 1j, 0.3 - 0.8j):
    a = (np.exp(1j * th) - 1) / k
    c_a = 1 - np.real((1 + k * a[1:]) / (1 + k * a[:-1]))
    worst = max(worst, np.abs(c_a - (1 - np.cos(th[1:] - th[:-1]))).max())
check('T8 the dial drops out of the net', worst < 1e-12, f'largest cost difference over five dials {worst:.1e}')

# T9 (live): no hidden friction: a momentum run reversed comes back to its start
L = 24
th0 = ring_phase(L, 5)
th1, v1 = th0.copy(), np.zeros_like(th0)
run_x2(th1, v1, 0.05, 10, 10)
v1 *= -1
run_x2(th1, v1, 0.05, 10, 10)
err = np.abs(wrap(th1 - th0)).max()
check('T9 momentum run reverses exactly', err < 1e-8, f'largest clock error after 10 forward and 10 back {err:.1e}')

# T10 (live): the start really is one ring of one turn
th = ring_phase(48, 10)
n, c, r = ring_shape(th)
check('T10 start ring reads right', abs(r - 10) < 0.1 and n == 80, f'{n} pierced faces, radius {r:.2f}')

print(f'{sum(results)} of {len(results)} pass')
