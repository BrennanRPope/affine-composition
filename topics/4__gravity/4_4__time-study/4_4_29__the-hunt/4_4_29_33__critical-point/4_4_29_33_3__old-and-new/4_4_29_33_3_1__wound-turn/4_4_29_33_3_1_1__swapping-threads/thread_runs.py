"""4.4.29.33.3.1.1 runs: the wound pair of 4.4.29.33.3.1 again, now with tangles that gain and lose threads (threads.py).
Same net, same settled starts, same seeds, same lossless steps; the only change is that every 5 steps (0.25 time units)
the threads are updated from the cores, and threads carry no sync. Usage: python3 thread_runs.py MODE (none, slide, roll, or long: the rolling balanced pair to t = 3000).
'none' runs the first 100 time units of one baseline setting, to show the code gives back 4.4.29.33.3.1.
The settled starts are cached in settled_<d>.npy (not committed; rebuilt if missing, about 70 s each).
Writes runs_<MODE>.json. About 6 minutes per mode."""
import json, math, os, sys, time
import numpy as np
from threads import update, force, energy, cores, wound
L, LZ, dt, settle, pair_field, band = wound.L, wound.LZ, wound.dt, wound.settle, wound.pair_field, wound.band
def settled(d):
    fn = f'settled_{d}.npy'
    if not os.path.exists(fn):
        x0 = (L - d) / 2; np.save(fn, settle(pair_field(x0, x0 + d), steps=80000))
    return np.repeat(np.load(fn), LZ, axis=2)
def run(mode, d, heat0, t_end, seed, every=10, upd=5):
    th = settled(d)
    rng = np.random.default_rng(seed); v = rng.normal(0, math.sqrt(2 * heat0), th.shape) if heat0 > 0 else np.zeros_like(th)
    z = np.zeros_like(th, bool); tx, ty = update(mode, th, z, z)
    f = force(th, tx, ty); rows = []; nev = round(every / dt)
    for n in range(round(t_end / dt) + 1):
        if n % nev == 0:
            w, m = band(th); nc = int((cores(th) != 0).sum()); nt = int(tx.sum() + ty.sum())
            rows.append(dict(t=n * dt, heat=float((v ** 2).mean()), width=float(np.median(w)), paired=float((w > 0).mean()),
                             mid=float(np.nanmedian(m)) if np.isfinite(m).any() else None, cores=nc, threads=nt,
                             energy=float(energy(th, tx, ty) + 0.5 * (v ** 2).sum())))
        v += 0.5 * dt * f; th += dt * v
        if n % upd == 0: tx, ty = update(mode, th, tx, ty)
        f = force(th, tx, ty); v += 0.5 * dt * f
    return dict(mode=mode, d=d, heat0=heat0, seed=seed, rows=rows)
if __name__ == '__main__':
    mode = sys.argv[1]
    tag = mode
    if tag == 'long': mode, plan = 'roll', [(48, 1.0, 3000, 5)]
    elif mode == 'none': plan = [(16, 0.5, 100, 2)]
    else: plan = [(16, 0.0, 400, 1), (16, 0.5, 600, 2), (16, 1.0, 600, 3), (48, 1.0, 900, 5)]
    out = {'mode': mode, 'L': L, 'LZ': LZ, 'dt': dt, 'update_every': 5, 'runs': []}
    for d, h, te, s in plan:
        t0 = time.time(); r = run(mode, d, h, te, s); out['runs'].append(r)
        meet = next((x['t'] for x in r['rows'] if x['paired'] < 0.5), None); last = r['rows'][-1]
        late = [x['threads'] / max(x['cores'], 1) for x in r['rows'][len(r['rows']) // 2:]]
        print(f"{mode} d={d} heat0={h}: met at {meet}, final heat {last['heat']:.2f}, width {last['width']}, "
              f"threads per core face {np.mean(late):.2f} ± {np.std(late):.2f}, energy {r['rows'][0]['energy']:.0f} -> {last['energy']:.0f}  ({time.time()-t0:.0f}s)", flush=True)
        json.dump(out, open(f'runs_{tag}.json', 'w'), indent=0)
