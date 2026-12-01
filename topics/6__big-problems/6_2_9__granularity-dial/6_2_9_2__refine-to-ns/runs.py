"""6.2.9.2 runs: Stam on grids 32 to 768 against Navier-Stokes at 512 (nu = 0.002 and 0.0005), and out and back
with no viscosity. Writes runs_results.json (about 10 min on 4 cores)."""
import json, time
from multiprocessing import Pool
from refine import reference, stam_run, gap, stam_back

TIMES = [2.0, 4.0, 6.0, 8.0]
NUS = [0.002, 0.0005]
GRIDS = [32, 48, 64, 96, 128, 192, 256, 384, 512, 768]
BACK = [(n, T) for T in (1.0, 4.0) for n in GRIDS[:-1]]


def job(a):
    if a[0] == "ref":
        return a, reference(512, a[1], TIMES, 0.005)
    if a[0] == "stam":
        return a, stam_run(a[2], a[1], TIMES)
    return a, stam_back(a[1], a[2])


if __name__ == "__main__":
    t0 = time.time()
    jobs = ([("stam", nu, n) for n in GRIDS[::-1] for nu in NUS] + [("ref", nu) for nu in NUS]
            + [("back", n, T) for n, T in BACK[::-1]])
    with Pool(4) as p:
        done = dict(p.map(job, jobs, chunksize=1))
    out = dict(times=TIMES, grids=GRIDS, nus=NUS, k99={}, gaps=[], back=[])
    for nu in NUS:
        ref = done[("ref", nu)]
        out["k99"][str(nu)] = {str(T): ref[T]["k99"] for T in TIMES}
        for n in GRIDS:
            st = done[("stam", nu, n)]
            for T in TIMES:
                g, e = gap(st[T], ref[T]["uv"])
                out["gaps"].append(dict(nu=nu, n=n, T=T, gap=g, energy=e))
    for n, T in BACK:
        out["back"].append(dict(n=n, T=T, back=done[("back", n, T)]))
    json.dump(out, open("runs_results.json", "w"), indent=1)
    for r in out["gaps"]:
        print(r)
    print(out["k99"]); print(out["back"])
    print("took", round(time.time() - t0), "s")
