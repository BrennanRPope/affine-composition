"""4.4.29.11.5 Bent strands: does pulling a red strand out of its bunch in full 3D make a string?

Checks G0-G4. Run through tools/run_checks.py. Pure numpy, about five minutes on four cores.
Full 3D grid (cube.py): three equal coils (lam = 1), one shared link turn, cell h = 0.5, periodic along the strands,
frozen rim; strands pinned by holes (the wound coil kept at zero within one cell of its path), each run paired with a
holes-only reference so the holes' own cost drops out. A smaller box than scan.py's (radius 9, length 18, plateau 4.5).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import json, math, multiprocessing as mp
import numpy as np, cube

R, LZ, LP, RAMP = 9, 18.0, 4.5, 2.25
on = lambda z: (0.0, 0.0)
def strands(kind, d):
    b = cube.bulge(d, LP, RAMP, LZ)
    return [((1, 0, 0), b), ((0, 1, 1), on)] if kind == "red" else [((1, 1, 1), b)]
def job(a):
    kind, d, wind = a
    return a, cube.run(R, LZ, strands(kind, d), 3000 if wind else 1000, wind)[0]

if __name__ == "__main__":
    results, passed = {}, []
    def check(name, ok, detail):
        passed.append(bool(ok)); results[name] = {"pass": bool(ok), **detail}
        print(f"{'PASS' if ok else 'FAIL'} {name}  {json.dumps(detail)}")
    # G0: the energy's gradient, worked out by hand, matches a finite difference
    B = cube.Box(5, 2.0); psi, th, holes = B.ansatz([((1, 0, 0), lambda z: (0.7, 0.3 * z))])
    rng = np.random.default_rng(1); psi = psi + 0.1 * rng.normal(size=psi.shape); th = th + 0.1 * rng.normal(size=th.shape)
    _, gp, gt = B.parts(psi, th, True); c = B.N // 2; eps = 1e-6; errs = []
    for i in [(0, c + 2, c - 1, 2), (2, c, c + 3, 1)]:
        p1, p2 = psi.copy(), psi.copy(); p1[i] += eps; p2[i] -= eps
        errs.append(abs((B.energy(p1, th) - B.energy(p2, th)) / (2 * eps) - 2 * gp[i].real))
    for j in [(0, c + 2, c + 1, 2), (2, c + 1, c + 1, 3)]:
        t1, t2 = th.copy(), th.copy(); t1[j] += eps; t2[j] -= eps
        errs.append(abs((B.energy(psi, t1) - B.energy(psi, t2)) / (2 * eps) - gt[j]))
    check("G0 the hand-worked gradient matches a finite difference", max(errs) < 1e-5, {"largest error": float(f"{max(errs):.1e}")})

    xs = [0.0, 0.5, 1.0, 2.0, 3.0, 4.5]
    jobs = [("red", d, w) for d in (0.0, 3.0, 4.5) for w in (True, False)] + [("bunch", 4.5, w) for w in (True, False)]
    with mp.Pool(4) as p:
        E = dict(p.map(job, jobs, chunksize=1)); S = p.apply(cube.separation, (xs, R))
    W = lambda k, d: E[(k, d, True)] - E[(k, d, False)]
    dr = {d: W("red", d) - W("red", 0.0) for d in (3.0, 4.5)}; db = W("bunch", 4.5) - W("red", 0.0)

    check("G1 a straight red strand held apart from its green + blue pair costs more per length the farther it is, but less "
          "than in step with the distance (like a log)",
          0 < S[4] < S[5] and (S[5] - S[4]) / 1.5 < (S[4] - S[3]) / 1.0,
          {"per length at " + str(x): round(v, 4) for x, v in zip(xs, S)})
    check("G2 pulled out in a bulge, the red strand costs more the farther it goes, and the cost keeps rising about in step "
          "with the distance (the last 1.5 adds at least 60% of what the first 3 added, per unit distance)",
          dr[3.0] > 0 and (dr[4.5] - dr[3.0]) / 1.5 > 0.6 * dr[3.0] / 3.0, {"d 3": round(dr[3.0], 3), "d 4.5": round(dr[4.5], 3)})
    pr = {d: cube.predicted(d, xs, S, LP, RAMP)[0] for d in (3.0, 4.5)}
    check("G3 most of that cost (over 80%, and never more than all of it plus a fifth) is the flat separation cost summed "
          "along the strand, the bulge's top plus its two legs; the rest is small",
          all(0.8 * dr[d] < pr[d] < 1.2 * dr[d] for d in pr), {f"d {d} [measured, summed]": [round(dr[d], 3), round(pr[d], 3)] for d in pr})
    check("G4 bending the whole neutral bunch the same way costs at least as much: a cost that grows with the distance "
          "isn't special to colour",
          db >= dr[4.5], {"bunch d 4.5": round(db, 3), "red d 4.5": round(dr[4.5], 3)})
    print(f"{sum(passed)} of {len(passed)} checks pass")
    json.dump(results, open("results.json", "w"), indent=1)
