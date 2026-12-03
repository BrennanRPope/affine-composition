"""Checks for page 4.4.29.36 (vortex rings on the 3D clock net).

Reads runs_results.json (from runs.py) and sized_results.json (from sized.py, round 2) and runs
four short live checks. About 25 s.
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

# ---- Round 2 (Dec 3): cells with a size that moves (sized.py -> sized_results.json) ----
SZ = json.loads((HERE / 'sized_results.json').read_text())


def sz(kind, p, R=8):
    return next(r for r in SZ if r['kind'] == kind and abs(r['p'] - p) < 1e-9 and r['R'] == R)


def sz_gone(r):
    return next((q[0] for q in r['rows'] if q[2] == 0), None)


def sz_drift(r):
    return max(abs(q[6]) for q in r['rows'] if q[6] is not None)


# T11: the path weight's motion with sizes held at 1 scrambles the whole box
ph = sz('phase', 0.0)
check('T11 sizes held at 1: the box scrambles', ph['rows'][-1][1] > 1000 * 64,
      f"{ph['rows'][-1][1]} pierced faces by t = {ph['rows'][-1][0]:g} (the ring alone is 64)")

# T12: sizes free with no size cost: loops open and close across the box, the ring is not kept
pa = sz('path', 0.0)
nall = [q[1] for q in pa['rows']]
check('T12 sizes free, no size cost: the ring is lost among new loops',
      max(nall) > 5 * 64 and min(nall[1:]) == 0 and min(q[5] for q in pa['rows']) < 0.05,
      f'pierced faces from {min(nall[1:])} to {max(nall)}; smallest size {min(q[5] for q in pa["rows"]):.2f}')

# T13: the lift's own size cost: the ring travels but dies, sooner for a stronger cost; energy kept
gs = [sz_gone(sz('lift', p)) for p in (1.0, 0.25, 0.05)]
big = sz('lift', 0.25, 12)
travel = sz('lift', 0.25)['rows'][0][4] - [q for q in sz('lift', 0.25)['rows'] if q[2] > 0][-1][4]
dr = max(sz_drift(sz('lift', p)) for p in (1.0, 0.25, 0.05))
check("T13 lift's own size cost: travels, then dies (stronger dies sooner)",
      all(g is not None for g in gs) and gs[0] < gs[1] < gs[2] and sz_gone(big) is not None and travel > 20 and dr < 1e-3,
      f'gone at t = {gs} for strength 1, 0.25, 0.05 (R = 8), t = {sz_gone(big)} at R = 12; '
      f'travelled {travel:.0f} cells first; energy drift {dr:.1e}')

# T14: the borrowed width cost with a core over a cell thick holds the ring and carries it,
# near Kelvin's speed in these units (motion i z' = -lap z + g(|z|^2-1)z: twice the fluid speed, core 1/sqrt(g))
lines, ok = [], True
for R in (8, 12):
    r = sz('width', 0.5, R)
    alive = [q for q in r['rows'] if q[2] > 0]
    last = alive[-1]
    v = (alive[0][4] - last[4]) / last[0]
    xi = 1 / np.sqrt(0.5)
    kel = 2 * (np.log(8 * R / xi) - 0.615) / (2 * R)
    ok &= sz_gone(r) is None and min(q[3] for q in alive) > 0.85 * R and abs(v / kel - 1) < 0.2
    lines.append(f'R = {R}: smallest radius {min(q[3] for q in alive):.2f}, speed {v:.3f} vs {kel:.3f}')
check('T14 borrowed width cost, core 1.4 cells: the ring holds and travels', ok, '; '.join(lines))

# T15: the same borrowed cost with a core under a cell (g = 4, 0.5 cells) lets the ring die too;
# 0.7 cells (g = 2) still holds: what matters is the core's thickness
g2, g4 = sz('width', 2.0), sz('width', 4.0)
check('T15 a core under a cell thick dies even with the borrowed cost',
      sz_gone(g4) is not None and sz_gone(g2) is None and max(sz_drift(g2), sz_drift(g4)) < 1e-3,
      f'core 0.5 cells gone at t = {sz_gone(g4)}; core 0.7 cells still there at t = 100, radius {g2["rows"][-1][3]:.2f}')

# T16 (live): the path weight's motion keeps the total size (sum |z|^2) and the energy
from sized import rhs, rk4, energy
L = 24
z = np.exp(1j * ring_phase(L, 5))
f = rhs('path', 0.0)
n0, e0 = np.sum(np.abs(z) ** 2), energy('path', 0.0, z)
for _ in range(100):
    z = rk4(f, z, 0.05)
dn = abs(np.sum(np.abs(z) ** 2) / n0 - 1)
de = abs(energy('path', 0.0, z) / e0 - 1)
check('T16 path-weight motion keeps total size and energy', dn < 1e-5 and de < 1e-3,
      f'total size drift {dn:.1e}, energy drift {de:.1e} over 100 steps')

print(f'{sum(results)} of {len(results)} pass')
