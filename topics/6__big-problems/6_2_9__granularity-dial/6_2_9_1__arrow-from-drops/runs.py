"""6.2.9.1 runs: back-to-start error against what each setting drops. Writes runs_results.json (about 3 min, 4 cores)."""
import json, time
from multiprocessing import Pool
import numpy as np
from arrow import *

N = 128
DT = 0.01 * 256 / N
EVERY = 0.25


def setting(name):
    kind, val = name.split(":")
    v = float(val)
    return dict(hard=lambda: coherent_hard(v), soft=lambda: coherent_soft(v),
                cut=lambda: spectral_cut(int(v), N))[kind]()


def start(flow):
    return shear_start(N) if flow == "shear" else turbulent_start(N)


def case(args):
    flow, T, name = args[:3]
    every = args[3] if len(args) > 3 else EVERY
    w0 = start(flow)
    box = spectral_vorticity_box(N, 0.0)
    if name == "stam":
        r = stam_with(N, w0, T, every)
    elif name == "exact":
        r = run_with(box, w0, None, T, every, DT)
        r["drops"] = []
    elif name == "growth":
        taus = [T / 4, T / 2, T]
        return dict(flow=flow, T=T, name=name, taus=taus, small=growth(box, w0, T, DT, taus, kind="small"),
                    all=growth(box, w0, T, DT, taus, kind="all"))
    else:
        r = run_with(box, w0, setting(name), T, every, DT, keep=True)
    d = np.array(r["drops"])
    return dict(flow=flow, T=T, name=name, every=every, back=r["back"], drops=r["drops"],
                D=float(np.sqrt(np.sum(d ** 2))), S=float(np.sum(d)),
                cos=float(np.mean(r["cos"])) if r.get("cos") else None)


CASES = ([("shear", 4.0, s) for s in ["hard:0.5", "hard:1", "hard:2", "soft:0.25", "soft:0.5", "soft:1", "soft:2",
                                     "soft:4", "cut:32", "cut:21", "cut:16", "stam", "exact", "growth"]]
         + [("turb", T, s) for T in (2.0, 4.0) for s in ["hard:0.5", "hard:1", "soft:1", "cut:32", "cut:21", "stam",
                                                          "exact", "growth"]]
         + [("turb", T, s) for T in (8.0, 16.0) for s in ["hard:0.5", "cut:32", "cut:40", "exact", "growth"]]
         + [(f, 4.0, s, e) for f in ("shear", "turb") for s in ("hard:1", "cut:21") for e in (0.125, 0.5, 1.0)])

if __name__ == "__main__":
    t0 = time.time()
    with Pool(4) as p:
        out = p.map(case, sorted(CASES, key=lambda c: -c[1]))
    json.dump(out, open("runs_results.json", "w"), indent=1)
    for r in out:
        if "back" in r:
            print(r["flow"], r["T"], r["name"], f"{r['back']:.3e}", f"{r['D']:.3e}", f"{r['S']:.3e}", r["cos"])
        else:
            print(r["flow"], r["T"], "growth", r["small"], r["all"])
    print("took", round(time.time() - t0, 1), "s")
