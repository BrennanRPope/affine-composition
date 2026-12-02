"""4.4.29.34.1: masses of the clock net just above its critical point.

Unit clocks on an L x L x Lz periodic grid, cost 1 - cos per link (the critical-
point page's net).  A heat bath (checkerboard Metropolis plus energy-keeping
reflections) is used as a measuring tool only.  Measures the plane-summed
correlators of e^{i theta} (charge 1) and e^{2 i theta} (charge 2) along z and
reads their masses from the decay.  Writes runs_results.json.  ~11 minutes.
"""
import json, math, time
import numpy as np
rng = np.random.default_rng(7)
L, Lz = 16, 48
Ts = [2.30, 2.40, 2.55, 2.80, 3.20]
THERM, MEAS = 1000, 6000

def nb_sum(th):
    c, s = np.cos(th), np.sin(th)
    C = sum(np.roll(c, sh, ax) for ax in range(3) for sh in (1, -1))
    S = sum(np.roll(s, sh, ax) for ax in range(3) for sh in (1, -1))
    return C, S

x, y, z = np.indices((L, L, Lz))
masks = [((x + y + z) % 2 == p) for p in (0, 1)]

def sweep(th, T, delta):
    acc = 0
    for m in masks:
        C, S = nb_sum(th)
        new = th + rng.uniform(-delta, delta, th.shape)
        dE = -(np.cos(new) - np.cos(th)) * C - (np.sin(new) - np.sin(th)) * S
        ok = m & (rng.random(th.shape) < np.exp(-np.clip(dE, -50, 50) / T))
        th = np.where(ok, new, th); acc += ok.sum()
    for m in masks:  # reflection about the neighbours' mean: keeps the cost
        C, S = nb_sum(th)
        th = np.where(m, 2 * np.arctan2(S, C) - th, th)
    return th, acc / th.size

out = {'L': L, 'Lz': Lz, 'runs': []}
for T in Ts:
    t0 = time.time()
    th = rng.uniform(-math.pi, math.pi, (L, L, Lz)); delta = 2.0
    for n in range(THERM):
        th, a = sweep(th, T, delta)
        delta *= 1.05 if a > 0.5 else 0.95
    G1 = np.zeros(Lz); G2 = np.zeros(Lz)
    for n in range(MEAS):
        th, a = sweep(th, T, delta)
        w1 = np.exp(1j * th).sum(axis=(0, 1)); w2 = np.exp(2j * th).sum(axis=(0, 1))
        f1 = np.fft.fft(w1); f2 = np.fft.fft(w2)
        G1 += np.fft.ifft(np.abs(f1) ** 2).real; G2 += np.fft.ifft(np.abs(f2) ** 2).real
    G1 /= MEAS * Lz * L * L; G2 /= MEAS * Lz * L * L
    out['runs'].append(dict(T=T, G1=G1.tolist(), G2=G2.tolist()))
    print(f"T = {T}: {time.time() - t0:.0f} s", flush=True)
json.dump(out, open('runs_results.json', 'w'))
