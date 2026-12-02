"""4.4.29.33.1, F5: how wide are the kept turns (vortex lines) at temperature, with free sizes held by the
borrowed cost lam/4 (|psi|^2 - 1)^2, lam = 0.5? Same Metropolis measuring tool as F4 in runs.py.
For each sample, mark the corner cells of every plaquette a turn winds around (distance 0), then cells
1, 2, 3 steps away; average |psi|^2 at each distance and divide by the mean over all cells.
Writes vortex_profile.json. About one minute on one core."""
import json, time, numpy as np
from runs import f4_mc  # noqa: F401  (same update rule; re-implemented below to sample profiles)
wr = lambda x: (x + np.pi) % (2 * np.pi) - np.pi

def corners(th):
    core = np.zeros(th.shape, bool)
    for a in range(3):
        for b in range(a + 1, 3):
            ta, tab, tb = np.roll(th, -1, a), np.roll(np.roll(th, -1, a), -1, b), np.roll(th, -1, b)
            w = wr(ta - th) + wr(tab - ta) + wr(tb - tab) + wr(th - tb)
            v = np.abs(w) > np.pi
            core |= v | np.roll(v, 1, a) | np.roll(v, 1, b) | np.roll(np.roll(v, 1, a), 1, b)
    return core

def profile(L, T, lam, seed, nth=1000, nm=3000, every=5, dmax=3):
    rng = np.random.default_rng(seed); sh = (L,) * 3
    p = np.ones(sh, complex)
    par = (np.indices(sh).sum(0) % 2).astype(bool); masks = (par, ~par)
    d = 0.5 * np.sqrt(T) + 0.3
    num = np.zeros(dmax + 2); cnt = np.zeros(dmax + 2); dens = []
    for sw in range(nth + nm):
        for m in masks:
            nb = sum(np.roll(p, sg, ax) for ax in range(3) for sg in (1, -1))
            pn = p + d * (rng.normal(size=sh) + 1j * rng.normal(size=sh))
            a0, a1 = np.abs(p)**2, np.abs(pn)**2
            dE = 3 * (a1 - a0) - np.real((pn - p) * np.conj(nb)) + 0.25 * lam * ((a1 - 1)**2 - (a0 - 1)**2)
            ok = m & (rng.random(sh) < np.exp(-np.clip(dE, -50, 50) / T))
            p = np.where(ok, pn, p)
        if sw >= nth and sw % every == 0:
            a = np.abs(p)**2; mean = a.mean()
            reach = corners(np.angle(p)); dens.append(reach.mean())
            if not reach.any():
                continue
            seen = reach.copy(); shell = reach
            for k in range(dmax + 1):
                num[k] += (a[shell] / mean).sum(); cnt[k] += shell.sum()
                grown = seen.copy()
                for ax in range(3):
                    for sg in (1, -1):
                        grown |= np.roll(seen, sg, ax)
                shell = grown & ~seen; seen = grown
            num[-1] += (a[~seen] / mean).sum(); cnt[-1] += (~seen).sum()
    prof = [float(num[k] / cnt[k]) if cnt[k] else float('nan') for k in range(dmax + 2)]
    return dict(L=L, T=T, profile=prof, counts=cnt.tolist(), core_fraction=float(np.mean(dens)))

if __name__ == '__main__':
    t0 = time.time(); out = []
    for T in (0.6, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.6):
        r = profile(16, T, 0.5, 9000 + int(100 * T)); out.append(r)
        print(T, [round(x, 3) for x in r['profile']], round(r['core_fraction'], 3), f'{time.time()-t0:.0f}s', flush=True)
    json.dump(out, open('vortex_profile.json', 'w'), indent=1)
