"""4.4.29.36.1: a knotted loop of kept turn (a trefoil) on the 3D clock net.

Uses the net and motions of 4.4.29.36 (../ring.py): own clocks, link cost 1 - cos, plain sync (x = 1) or
flagged axiom 5's momentum (x = 2, mu = 1). The knot is the zero line of Milnor's f = u^2 - v^3 on the
3-sphere, brought to space by stereographic projection at scale s (Milnor 1968; the construction of knotted
optical vortices, Dennis et al. 2010): the clock reading is arg f. Borrowed row for contrast: the same knot
on the Gross-Pitaevskii net (put in by hand), where knotted vortices are known to untie by reconnection.
Run: python3 runs.py -> runs_results.json, runs_output.txt
"""
import json, sys, time, os
import numpy as np
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from ring import plaquettes, pull, cost, coords, gp_step

L = 64
DT2, DT1, DTGP = 0.05, 0.4 / 6, 0.05

def milnor(L, s, centre=None):
    X, Y, Z = coords(L)
    c = np.array(centre if centre is not None else (L / 2 + 0.31, L / 2 + 0.17, L / 2 + 0.43))
    x, y, z = (X - c[0]) / s, (Y - c[1]) / s, (Z - c[2]) / s
    r2 = x * x + y * y + z * z
    u = (r2 - 1 + 2j * z) / (r2 + 1)
    v = 2 * (x + 1j * y) / (r2 + 1)
    return u ** 2 - v ** 3

def loops(th):
    """Length (pierced faces) and number of separate loops (faces joined if within one cell)."""
    pts, _ = plaquettes(th)
    if len(pts) == 0:
        return 0, 0
    tree = cKDTree(pts, boxsize=th.shape[0])
    m = tree.sparse_distance_matrix(tree, 1.01)
    return len(pts), int(connected_components(m, directed=False)[0])

def run(mode, s, tmax, every, snaps=()):
    th = np.angle(milnor(L, s))
    rows, shots = [], {}
    t, v = 0.0, np.zeros_like(th)
    a = pull(th) if mode == 'x2' else None
    E0 = cost(th)
    nsteps = 0
    dt = DT2 if mode == 'x2' else DT1
    while True:
        if t >= every * len(rows) - 1e-9:
            n, k = loops(th)
            E = cost(th) + (0.5 * float((v * v).sum()) if mode == 'x2' else 0.0)
            rows.append([round(t, 4), n, k, E])
            for sn in snaps:
                if sn not in shots and t >= sn - 1e-9:
                    shots[sn] = plaquettes(th)[0].tolist()
            if n == 0 or t >= tmax - 1e-9:
                break
        if mode == 'x2':
            v += 0.5 * dt * a; th += dt * v; a = pull(th); v += 0.5 * dt * a
        else:
            th += dt * pull(th)
        t += dt
    return rows, shots

def gp_faces(psi):
    return plaquettes(np.angle(psi))

def run_gp(s, xi, tmax, every, snaps=()):
    g = 1 / (2 * xi * xi)
    f = milnor(L, s)
    psi = np.tanh(np.abs(f) * s / (np.sqrt(2) * xi)) * np.exp(1j * np.angle(f))
    rows, shots, t = [], {}, 0.0
    while True:
        if t >= every * len(rows) - 1e-9:
            n, k = loops(np.angle(psi))
            rows.append([round(t, 4), n, k, float(np.abs(psi).mean())])
            for sn in snaps:
                if sn not in shots and t >= sn - 1e-9:
                    shots[sn] = gp_faces(psi)[0].tolist()
            if n == 0 or t >= tmax - 1e-9:
                break
        psi = gp_step(psi, g, DTGP); t += DTGP
    return rows, shots

if __name__ == '__main__':
    res, lines = {'L': L}, []
    jobs = [('x2', 8, 60.0, 1.0, (0, 20, 35, 41)), ('x2', 10, 60.0, 1.0, (0, 24, 38, 44)),
            ('x1', 8, 400.0, 4.0, (0, 60, 100, 120)), ('x1', 10, 600.0, 4.0, (0, 80, 140, 184))]
    for mode, s, tmax, every, snaps in jobs:
        t0 = time.time()
        rows, shots = run(mode, s, tmax, every, snaps=snaps)
        res[f'{mode}_s{s}'] = {'rows': rows, 'shots': {str(k): v for k, v in shots.items()}}
        gone = rows[-1][0] if rows[-1][1] == 0 else None
        kmax = max(r[2] for r in rows)
        lines.append(f"{mode} s={s}: length {rows[0][1]} faces, {rows[0][2]} loop at start; most loops at once {kmax}; "
                     f"gone at t = {gone}; energy drift {abs(rows[-1][3] - rows[0][3]) / rows[0][3]:.1e} ({time.time() - t0:.0f} s)")
        print(lines[-1], flush=True)
    t0 = time.time()
    rows, shots = run_gp(10, 1.0, 120.0, 2.0, snaps=(0.0, 30.0, 60.0, 120.0))
    res['gp_s10'] = {'rows': rows, 'shots': {str(k): v for k, v in shots.items()}}
    lines.append(f"gp s=10 xi=1: loops over time {[r[2] for r in rows[::5]]}; length {rows[0][1]} -> {rows[-1][1]} ({time.time() - t0:.0f} s)")
    print(lines[-1], flush=True)
    json.dump(res, open('runs_results.json', 'w'))
    open('runs_output.txt', 'w').write('\n'.join(lines) + '\n')
