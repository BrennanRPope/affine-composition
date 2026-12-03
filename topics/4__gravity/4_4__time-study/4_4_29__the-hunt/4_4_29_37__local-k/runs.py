"""Runs for page 4.4.29.37 (local k). Writes runs_results.json; print goes to runs_output.txt.

  A  k as a relabelling: rings with every cell's dial redrawn each tick (vs one fixed dial).
  B1 k = i kappa, kappa a fixed field of clock rates (random, or a smooth wave in z), plain sync.
  B2 kappa moving with the sync current: the same numbers as axiom 5's momentum.
  C  kappa as the price of a conserved amount: ring in 3D and grey soliton on one row,
     per-cell cost none / gp (borrowed) / lift (the lift's (ln n)^2 shape).
"""
import json
import time
from multiprocessing import Pool

import numpy as np

import localk as L
ring = L.ring

OUT = {}


def run_A():
    rng = np.random.default_rng(7)
    res = []
    for R in (6.0, 10.0):
        Lb = 40
        th = ring.ring_phase(Lb, R)
        # the same ring stepped with one fixed dial, and with every dial redrawn each tick
        dt, chunk = 0.05, 40
        maxdiff = 0.0
        radii = []
        for c in range(4):
            thf_end = L.run_x2_plain(th, dt, chunk * (c + 1))
            thj_end = L.run_x2_jumping_k(th, dt, chunk * (c + 1), np.random.default_rng(100 + c))
            d = float(np.abs(L.wrap(thf_end - thj_end)).max())
            n, _, r = ring.ring_shape(thf_end)
            radii.append(round(r, 3))
            maxdiff = max(maxdiff, d)
        res.append({'R': R, 'max_clock_difference': maxdiff, 'radius_fixed_k_t2_4_6_8': radii})
    loops = []
    for n in (3, 4, 8, 50):
        ks = rng.normal(size=n) + 1j * rng.normal(size=n)
        loops.append({'loop_length': n, 'factor_minus_1': float(abs(L.loop_transport(ks) - 1))})
    return {'A': {'rings': res, 'loops': loops}}


def ring_rates(args):
    label, kind, amp, R = args
    Lb = 40
    th = ring.ring_phase(Lb, R)
    rng = np.random.default_rng(3)
    if kind == 'random':
        kappa = amp * rng.normal(size=th.shape)
    elif kind == 'wave':
        z = np.arange(Lb)[None, None, :] * np.ones((Lb, Lb, 1))
        kappa = amp * np.sin(TAU * z / Lb)
    else:
        kappa = np.zeros(th.shape)
    rows = L.run_rates(th, kappa, 0.4 / 6, 400.0, 2.0)
    t_quarter = next((r[0] for r in rows if r[1] > 0 and r[2] < R / 4), None)
    gone = next((r[0] for r in rows if r[1] == 0), None)
    return label, {'kind': kind, 'amp': amp, 'R': R, 't_quarter_radius': t_quarter, 't_gone': gone,
                   'radius': [(r[0], round(r[2], 3)) for r in rows],
                   'length': [(r[0], r[1]) for r in rows]}


TAU = 2 * np.pi


def run_B2():
    th = ring.ring_phase(32, 8.0)
    v = np.zeros(th.shape)
    th_a = th.copy()
    rows = ring.run_x2(th_a, v, 0.05, 6.0, 6.0)
    th_b, kap = L.run_kappa_flow(th.copy(), np.zeros(th.shape), 0.05, 120)
    return {'B2': {'max_difference_vs_axiom5': float(np.abs(L.wrap(th_a - th_b)).max()),
                   'max_rate_difference': float(np.abs(v - kap).max())}}


def ring_price(args):
    label, kind, g, R, Lb, tmax = args
    xi = 1 / np.sqrt(2 * g) if g > 0 else 1.0
    psi = ring.gp_start(Lb, R, xi)
    e0 = L.price_energy(psi, kind, g)
    n0 = float((np.abs(psi) ** 2).sum())
    dt = 0.0125 if kind == 'lift' else 0.05    # the lift's cost is stiff near the wall
    nmin = []
    rows = []
    ref = None
    t = 0.0
    nsteps = int(round(tmax / dt))
    every = int(round(5.0 / dt))
    snaps = {}
    for s in range(nsteps + 1):
        if s % every == 0:
            th = np.angle(psi)
            nn, c, r = ring.ring_shape(th, ref, normals=(0, 1))
            if c is not None:
                ref = c
            rows.append((round(t, 3), nn, round(r, 3), None if c is None else [round(float(q), 3) for q in c]))
            nmin.append((round(t, 3), round(float((np.abs(psi) ** 2).min()), 4)))
            if s in (0, nsteps // 2, nsteps):
                Lh = Lb // 2
                cy = int(round(ref[1])) % Lb if ref is not None else Lh
                snaps[round(t, 1)] = {
                    'n': (np.abs(psi[:, cy, :]) ** 2).round(4).tolist(),
                    'kappa': L.local_dial(psi, kind, g)[:, cy, :].round(4).tolist()}
            if nn == 0:
                break
        if s == nsteps:
            break
        psi = L.price_step(psi, kind, g, dt)
        t += dt
    e1 = L.price_energy(psi, kind, g)
    n1 = float((np.abs(psi) ** 2).sum())
    live = [r for r in rows if r[1] > 0]
    zs = [q[3][2] for q in live]    # unwrap step by step (a ring can travel more than half the box)
    dz = sum((b - a + Lb / 2) % Lb - Lb / 2 for a, b in zip(zs, zs[1:]))
    return label, {'kind': kind, 'g': g, 'R': R, 'L': Lb, 'rows': rows,
                   'r_min_over_r0': round(min(r[2] for r in live) / live[0][2], 3),
                   'r_end_over_r0': round(live[-1][2] / live[0][2], 3),
                   'moved_z': round(dz, 2), 't_last': live[-1][0], 'gone': rows[-1][1] == 0,
                   'speed': round(dz / max(live[-1][0], 1e-9), 4),
                   'energy_drift': (e1 - e0) / abs(e0), 'amount_drift': (n1 - n0) / n0,
                   'smallest_amount': nmin, 'snaps': snaps}


def soliton_price(args):
    label, kind, g, vfrac = args
    N = 1024
    c = np.sqrt(g) if g > 0 else np.sqrt(0.5)
    v = vfrac * c
    psi = L.grey_soliton(N, v, g if g > 0 else 0.5)
    dt = 0.05
    tmax = 400.0
    nsteps = int(round(tmax / dt))
    every = int(round(10.0 / dt))
    ref = N / 4
    rows = []
    rowsn = {}
    t = 0.0
    for s in range(nsteps + 1):
        if s % every == 0:
            pos, depth = L.dip(psi, ref)
            ref = pos
            rows.append((round(t, 2), round(pos, 3), round(depth, 4)))
            if s in (0, nsteps // 2, nsteps):
                rowsn[round(t, 1)] = (np.abs(psi) ** 2).round(4).tolist()
        if s == nsteps:
            break
        psi = L.price_step(psi, kind, g, dt)
        t += dt
    # fit only up to t = 250: after that the two dips (moving opposite ways) near each other
    fit = [q for q in rows if q[0] <= 250]
    sp = (fit[-1][1] - fit[0][1]) / fit[-1][0]
    return label, {'kind': kind, 'g': g, 'v_start': v, 'c': c, 'rows': rows,
                   'speed_measured': round(sp, 4), 'depth_start': rows[0][2], 'depth_t250': fit[-1][2],
                   'depth_t100_t250': [q[2] for q in fit if q[0] >= 100],
                   'profiles': rowsn}


if __name__ == '__main__':
    t0 = time.time()
    OUT.update(run_A())
    print('A  k as a relabelling (dial of every cell redrawn every tick, values carried by slope):')
    for r in OUT['A']['rings']:
        print(f"   ring R = {r['R']}: largest clock difference from one fixed dial = {r['max_clock_difference']:.1e}; "
              f"radius at t = 2,4,6,8: {r['radius_fixed_k_t2_4_6_8']}")
    for r in OUT['A']['loops']:
        print(f"   value carried round a loop of {r['loop_length']} random dials comes back x(1 + {r['factor_minus_1']:.1e})")
    OUT.update(run_B2())
    print('B2 kappa moving with the sync current vs axiom 5 momentum: '
          f"clock diff {OUT['B2']['max_difference_vs_axiom5']:.1e}, rate diff {OUT['B2']['max_rate_difference']:.1e}")

    jobs_B1 = [('B1 none R10', 'none', 0.0, 10.0), ('B1 random 0.1 R10', 'random', 0.1, 10.0),
               ('B1 random 0.3 R10', 'random', 0.3, 10.0), ('B1 random 1.0 R10', 'random', 1.0, 10.0),
               ('B1 wave 0.05 R10', 'wave', 0.05, 10.0), ('B1 wave 0.2 R10', 'wave', 0.2, 10.0)]
    jobs_C = [('C ring none', 'none', 0.0, 8.0, 48, 100.0), ('C ring gp', 'gp', 0.5, 8.0, 48, 100.0),
              ('C ring lift', 'lift', 0.5, 8.0, 48, 100.0), ('C ring lift R12', 'lift', 0.5, 12.0, 56, 100.0)]
    jobs_S = [('C row none', 'none', 0.0, 0.5), ('C row gp', 'gp', 0.5, 0.5), ('C row lift', 'lift', 0.5, 0.5),
              ('C row lift fast', 'lift', 0.5, 0.8)]
    with Pool(4) as pool:
        rB1 = pool.map_async(ring_rates, jobs_B1)
        rC = pool.map_async(ring_price, jobs_C)
        rS = pool.map_async(soliton_price, jobs_S)
        OUT['B1'] = dict(rB1.get())
        OUT['C_ring'] = dict(rC.get())
        OUT['C_row'] = dict(rS.get())
    print('B1 k = i kappa, a fixed field of clock rates, plain sync, ring R = 10:')
    for k, r in OUT['B1'].items():
        print(f"   {k:20s} quarter radius at t = {r['t_quarter_radius']}, gone at t = {r['t_gone']}")
    print('C  kappa as the price of a conserved amount, ring in 3D (t up to 100):')
    for k, r in OUT['C_ring'].items():
        print(f"   {k:18s} r_min/r0 = {r['r_min_over_r0']}, r_end/r0 = {r['r_end_over_r0']}, moved {r['moved_z']} cells "
              f"by t = {r['t_last']} (speed {r['speed']}), gone = {r['gone']}, energy drift {r['energy_drift']:.1e}, "
              f"amount drift {r['amount_drift']:.1e}")
    print('C  grey soliton on one row of 1024 cells (speed fitted to t = 250):')
    for k, r in OUT['C_row'].items():
        print(f"   {k:16s} started at {r['v_start']:.3f} (sound {r['c']:.3f}); measured {r['speed_measured']}; "
              f"dip depth {r['depth_start']} -> {r['depth_t250']} at t = 250")
    with open('runs_results.json', 'w') as f:
        json.dump(OUT, f)
    print(f'done in {time.time() - t0:.0f} s')
