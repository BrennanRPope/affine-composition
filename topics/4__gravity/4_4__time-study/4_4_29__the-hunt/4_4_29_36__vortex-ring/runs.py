"""Vortex rings on the 3D clock net (page 4.4.29.36): every run behind the page.

Writes runs_results.json and runs_output.txt. About 4 minutes on four cores.

Families (all on a periodic cubic net, each cell its own clock, link cost 1 - cos):
  x2      momentum (flagged axiom 5, x = 2, mu = 1, no loss), ring at rest, radius R
  x1      plain sync (x = 1), ring of radius R
  boost   momentum, ring sent along its axis at speed v (squeezed by gamma along z)
  twist   ring linked once with a straight kept turn through its middle (x = 2 and x = 1)
  double  ring of winding 2 (two turns wound into one ring: the net's only way to thicken it)
  gp      BORROWED Gross-Pitaevskii net (cells of any size, first-order i-motion), radius R,
          core thickness xi: Kelvin's travelling ring, for contrast only
"""
import json, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
from ring import (ring_phase, ring_shape, plaquettes, run_x1, run_x2, wrap, cost,
                  gp_start, gp_step)

HERE = Path(__file__).parent
DT2, DT1, DTGP = 0.05, 0.4 / 6, 0.05


def box(R):
    L = max(40, int(2 * R + 28))
    return L + (L % 2)


def snap(th, ref=None):
    pts, w = plaquettes(th)
    return [[round(float(q), 2) for q in p] for p in pts]


def x2(R, n=1, line=0, v=0.0, snaps=(), tmax=None, keep_slice=False):
    L = box(R) if v == 0 else 64
    g = 1 / np.sqrt(1 - v * v)
    th = ring_phase(L, R, n=n, line=line, zscale=g)
    vel = -v * wrap(np.roll(th, -1, 2) - np.roll(th, 1, 2)) / 2 if v else np.zeros_like(th)
    shots, slices = {}, {}

    def on(t, th_, v_):
        for s in snaps:
            if abs(t - s) < 1e-6:
                shots[str(s)] = snap(th_)
                if keep_slice:
                    j = int(L / 2)
                    slices[str(s)] = np.round(wrap(th_[:, j, :]), 3).tolist()
    tmax = tmax or (3 * R + 30 if v == 0 else 80)
    rows = run_x2(th, vel, DT2, tmax, 0.5, on_sample=on, normals=(0, 1) if line else (0, 1, 2))
    return dict(L=L, rows=rows, shots=shots, slices=slices)


def x1(R, n=1, line=0, snaps=()):
    L = box(R)
    th = ring_phase(L, R, n=n, line=line)
    shots = {}

    def on(t, th_, v_):
        for s in snaps:
            if abs(t - s) < 1e-6:
                shots[str(s)] = snap(th_)
    rows, out = run_x1(th, DT1, 3000, 2.0, on_sample=on, normals=(0, 1) if line else (0, 1, 2))
    return dict(L=L, rows=rows, outcome=out, shots=shots)


def gp(R, xi, tmax=100.0, snaps=()):
    L = 48 if R <= 8 else 64
    g = 1 / (2 * xi * xi)
    psi = gp_start(L, R, xi)
    rows, shots, ref, t = [], {}, None, 0.0
    steps = int(round(tmax / DTGP))
    for k in range(steps + 1):
        if k % int(round(1 / DTGP)) == 0:
            th = np.angle(psi)
            n, c, r = ring_shape(th, ref)
            if c is not None:
                ref = c
            rows.append((round(t, 6), n, r, None if c is None else [float(q) for q in c],
                         float((np.abs(psi) ** 2).sum())))
            for s in snaps:
                if abs(t - s) < 1e-6:
                    shots[str(s)] = snap(th)
        psi = gp_step(psi, g, DTGP)
        t += DTGP
    return dict(L=L, rows=rows, shots=shots, g=g)


JOBS = (
    [('x2', dict(R=R, snaps=(0, 6, 12, 18) if R == 12 else (), keep_slice=(R == 12),
                 tmax=(60 if R == 12 else None))) for R in (3, 4, 6, 8, 10, 12, 16, 24)]
    + [('x1', dict(R=R, snaps=(0, 20, 40, 60) if R == 12 else ())) for R in (2, 3, 6, 10, 12, 20, 28)]
    + [('boost', dict(R=12, v=v)) for v in (0.6, 0.9)]
    + [('twist2', dict(R=10, line=1, snaps=(0, 6, 12))), ('twist1', dict(R=10, line=1, snaps=(0, 20, 40)))]
    + [('double2', dict(R=10, n=2)), ('double1', dict(R=10, n=2))]
    + [('gp', dict(R=8, xi=1.0, snaps=(0, 50, 100))), ('gp', dict(R=12, xi=1.0)),
       ('gp', dict(R=8, xi=0.7)), ('gp', dict(R=8, xi=1.5))]
)


def work(job):
    kind, kw = job
    t0 = time.time()
    if kind in ('x2', 'boost', 'twist2', 'double2'):
        out = x2(**kw)
    elif kind in ('x1', 'twist1', 'double1'):
        out = x1(**kw)
    else:
        out = gp(**kw)
    out.update(kind=kind, args={k: v for k, v in kw.items() if k not in ('snaps', 'keep_slice', 'tmax')},
               seconds=round(time.time() - t0, 1))
    return out


def gone_time(rows):
    for r in rows:
        if r[1] == 0:
            return r[0]
    return None


def main():
    with Pool(4) as p:
        res = p.map(work, sorted(JOBS, key=lambda j: -(j[1].get('R', 0) ** 2 if j[0].startswith('x1') else j[1].get('R', 0))))
    lines = []
    for r in res:
        rows = r['rows']
        e0, e1 = rows[0][4], rows[-1][4]
        tg = gone_time(rows)
        z = [row[3][2] for row in rows if row[3]]
        lines.append(f"{r['kind']:8s} {json.dumps(r['args']):34s} L={r['L']:3d} start R={rows[0][2]:.2f} "
                     f"gone at t={tg}  end t={rows[-1][0]}  outcome={r.get('outcome', '-')}  "
                     f"z moved {z[-1] - z[0]:+.2f}  energy/norm {e0:.2f} -> {e1:.2f}  ({r['seconds']} s)")
    text = '\n'.join(lines)
    print(text)
    (HERE / 'runs_output.txt').write_text(text + '\n')
    (HERE / 'runs_results.json').write_text(json.dumps(res, separators=(',', ':')))


if __name__ == '__main__':
    main()
