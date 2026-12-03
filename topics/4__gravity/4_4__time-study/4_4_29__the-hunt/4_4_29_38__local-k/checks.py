"""Checks for page 4.4.29.38 (local k: each cell carries its own dial).

Five short live checks of the tools, then checks on runs_results.json (from runs.py).
About 15 s.
"""
import json
from pathlib import Path

import numpy as np

import localk as L

HERE = Path(__file__).parent
RES = json.loads((HERE / 'runs_results.json').read_text())
ring = L.ring
results = []


def check(name, ok, detail):
    results.append(bool(ok))
    print(f"{'PASS' if ok else 'FAIL'} {name}: {detail}")


rng = np.random.default_rng(5)

# T1 (live): a value moved to another dial keeps its slope, and the move carries the operation
k, kp, a, b = (rng.normal(size=4) + 1j * rng.normal(size=4))
op = lambda kk, x, y: x + y + kk * x * y  # noqa: E731
e1 = abs(1 + kp * L.transport(a, k, kp) - (1 + k * a))
e2 = abs(L.transport(op(k, a, b), k, kp) - op(kp, L.transport(a, k, kp), L.transport(b, k, kp)))
check('T1 moving a value keeps its slope and carries the operation', e1 < 1e-12 and e2 < 1e-12,
      f'slope error {e1:.1e}, operation error {e2:.1e}')

# T2 (live): the sync pull read through the lift is blind to every cell's dial
th = rng.uniform(-np.pi, np.pi, size=(8, 8, 8))
kf = rng.normal(size=th.shape) + 1j * rng.normal(size=th.shape)
err = np.abs(L.lift_pull(L.values(np.exp(1j * th), kf), kf) - L.pull(th)).max()
check('T2 pull through the lift ignores a random dial field', err < 1e-10, f'largest difference {err:.1e}')

# T3 (live): around closed loops of random dials a value comes back unchanged
worst = max(abs(L.loop_transport(rng.normal(size=n) + 1j * rng.normal(size=n)) - 1) for n in (3, 5, 17, 101))
check('T3 no turn held around any loop of dials', worst < 1e-12, f'largest |factor - 1| {worst:.1e}')

# T4 (live): a rate that moves with the sync current is axiom 5's momentum, number for number
th0 = ring.ring_phase(20, 5.0)
tha, va = th0.copy(), np.zeros(th0.shape)
ring.run_x2(tha, va, 0.05, 2.0, 2.0)
thb, kb = L.run_kappa_flow(th0.copy(), np.zeros(th0.shape), 0.05, 40)
d = float(np.abs(L.wrap(tha - thb)).max())
check('T4 rate dial moving with the sync pull = axiom 5', d < 1e-12, f'largest clock difference {d:.1e}')

# T5 (live): the price motion keeps its energy and its amount, and kappa is minus the clock rate
psi = ring.gp_start(20, 5.0, 1.0)
ok5 = []
for kind in ('none', 'gp', 'lift'):
    p = psi.copy()
    e0, n0 = L.price_energy(p, kind, 0.5), float((np.abs(p) ** 2).sum())
    dt = 0.0125 if kind == 'lift' else 0.05
    for _ in range(int(2 / dt)):
        p = L.price_step(p, kind, 0.5, dt)
    de = abs(L.price_energy(p, kind, 0.5) - e0) / abs(e0)
    dn = abs(float((np.abs(p) ** 2).sum()) - n0) / n0
    ok5.append((kind, de, dn))
q = L.price_step(psi, 'gp', 0.5, 1e-4)
rate = np.angle(q / psi) / 1e-4
kap = L.local_dial(psi, 'gp', 0.5)
mask = np.abs(psi) > 0.3
dk = float(np.abs(rate[mask] + kap[mask]).max())
check('T5 price motion keeps energy and amount; kappa = -clock rate',
      all(de < 1e-4 and dn < 1e-6 for _, de, dn in ok5) and dk < 1e-3,
      ', '.join(f'{k}: energy {de:.0e}, amount {dn:.0e}' for k, de, dn in ok5) + f'; kappa vs rate {dk:.0e}')

# T6: a dial redrawn at random in every cell every tick changes no ring (values carried by slope)
dA = max(r['max_clock_difference'] for r in RES['A']['rings'])
check('T6 jumping dials leave rings exactly as they were', dA < 1e-10, f'largest clock difference {dA:.1e}')

# T7: clock rates fixed by place (k = i kappa, plain sync) don't save the ring; a rate wave kills it sooner
B1 = RES['B1']
base = B1['B1 none R10']['t_gone']
all_die = all(r['t_gone'] is not None for r in B1.values())
wave_sooner = B1['B1 wave 0.2 R10']['t_gone'] < base
check('T7 rate fields: every ring dies', all_die and wave_sooner,
      ', '.join(f"{k[3:]}: gone t = {r['t_gone']}" for k, r in B1.items()))

# T8: price reading, rings. No cost per cell: dies. Borrowed GP cost: holds and travels. The lift's
# own cost: the core stays off the wall (n = 0) and the ring shrinks while it travels
C = RES['C_ring']
none, gp, lf, lf12 = C['C ring none'], C['C ring gp'], C['C ring lift'], C['C ring lift R12']
lift_floor = min(q[1] for q in lf12['smallest_amount'][1:])
gp_floor = min(q[1] for q in gp['smallest_amount'][1:])
ok8 = (none['gone'] and not gp['gone'] and gp['r_min_over_r0'] > 0.8 and abs(gp['moved_z']) > 15
       and lf['r_min_over_r0'] < 0.5 and lf12['r_end_over_r0'] < 0.5 and lift_floor > 0.05 and gp_floor < 0.01)
check('T8 price reading, ring: needs a cost per cell; the lift cost shrinks it', ok8,
      f"none gone at t = {none['rows'][-1][0]}; gp radius >= {gp['r_min_over_r0']} R0, moved {gp['moved_z']} cells; "
      f"lift R=8 down to {lf['r_min_over_r0']} R0, R=12 to {lf12['r_end_over_r0']} R0 by t = 100; "
      f"lift R=12 core never below n = {lift_floor}, borrowed core down to {gp_floor}")

# T9: price reading, one row. No cost: the dip stops and spreads. GP: travels at its starting speed.
# Lift: a shallower dip that travels near sound speed and keeps its depth from t = 100 to 250
R9 = RES['C_row']
nr, gr, lr = R9['C row none'], R9['C row gp'], R9['C row lift']
lift_band = max(lr['depth_t100_t250']) - min(lr['depth_t100_t250'])
ok9 = (abs(nr['speed_measured']) < 0.05 and abs(gr['speed_measured'] - gr['v_start']) < 0.02
       and 0.9 * lr['c'] < lr['speed_measured'] < 1.02 * lr['c'] and lift_band < 0.1)
check('T9 price reading, row: grey dips hold with a cost per cell', ok9,
      f"none speed {nr['speed_measured']}; gp {gr['speed_measured']} (start {gr['v_start']:.3f}); "
      f"lift {lr['speed_measured']} (sound {lr['c']:.3f}), depth band {lift_band:.3f}")

# T10 (live): the grey soliton start is right: smallest size v/c, row periodic
p = L.grey_soliton(512, 0.35, 0.5)
ok10 = abs(np.abs(p).min() - 0.35 / np.sqrt(0.5)) < 1e-3 and abs(p[0] - np.roll(p, 1)[0]) < 0.05
check('T10 grey soliton start reads right', ok10, f'smallest |psi| {np.abs(p).min():.4f} vs v/c {0.35 / np.sqrt(0.5):.4f}')

print(f'{sum(results)} of {len(results)} pass')
