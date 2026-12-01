"""6.2.9.1.1 runs: back-to-start error against drops in 3D turbulence (48^3). Writes runs_results.json
(about 4 min on 4 cores)."""
import json, time
from multiprocessing import Pool
import numpy as np
from arrow3d import *

N, DT, EVERY = 48, 0.01, 0.125
U0 = None


def setting(name):
    kind, v = name.split(":")
    return dict(hard=lambda: coherent_hard(float(v)), soft=lambda: coherent_soft(float(v)),
                cut=lambda: spectral_cut(int(v)))[kind]()


def case(args):
    T, name, every = args
    box = Box3(N)
    if name == "growth":
        taus = [T / 4, T / 2, T]
        return dict(T=T, name=name, every=every, taus=taus, all=growth(box, U0, T, DT, taus))
    if name == "stam":
        r = stam_with(box, U0, T, every, DT)
    elif name == "exact":
        r = run_with(box, U0, None, T, every, DT)
    else:
        r = run_with(box, U0, setting(name), T, every, DT)
    d = np.array(r["drops"])
    return dict(T=T, name=name, every=every, back=r["back"], drops=r["drops"],
                D=float(np.sqrt(np.sum(d ** 2))), S=float(np.sum(d)))


CASES = ([(T, s, EVERY) for T in (0.25, 0.5) for s in
          ["hard:0.1", "hard:0.25", "hard:0.5", "hard:1", "soft:0.03", "soft:0.1", "soft:0.25", "soft:1", "cut:15", "cut:14", "cut:12",
           "stam", "exact", "growth"]]
         + [(0.5, s, e) for s in ("hard:0.5", "cut:14", "stam") for e in (0.0625, 0.25)]
         + [(T, s, EVERY) for T in (1.0, 2.0) for s in ("soft:0.03", "hard:0.1", "soft:0.25", "exact", "growth")])

if __name__ == "__main__":
    t0 = time.time()
    U0 = start(N)
    print("spun up", round(time.time() - t0, 1))
    with Pool(4) as p:
        out = p.map(case, sorted(CASES, key=lambda c: (-c[0], c[2])))
    from arrow3d import _modulus_threshold
    box = Box3(N)
    w = box.vort(U0)
    cs = [wavedec3(w[i], LEVELS) for i in range(3)]
    eps = _modulus_threshold(cs)
    m = np.concatenate([np.sqrt(sum(c[j][i] ** 2 for c in cs)).ravel() for j in range(1, LEVELS + 1) for i in range(7)])
    info = dict(n=N, kept=float(np.mean(m >= eps)), enstrophy_kept=float(np.sum(m[m >= eps] ** 2) / np.sum(m ** 2)),
                kurtosis=float(np.mean(m[m < eps] ** 4) / np.mean(m[m < eps] ** 2) ** 2))
    json.dump(dict(info=info, cases=out), open("runs_results.json", "w"), indent=1)
    print(info)
    for r in out:
        print(r["T"], r["name"], r["every"], *(f"{r[k]:.3e}" for k in ("back", "D", "S")) if "back" in r else r["all"])
    print("took", round(time.time() - t0, 1), "s")
