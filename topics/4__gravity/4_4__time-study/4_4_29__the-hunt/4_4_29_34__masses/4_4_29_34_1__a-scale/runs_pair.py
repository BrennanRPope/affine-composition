"""4.4.29.34.1, A4: the lightest charge-2 state just above the critical point.

Same net and measuring tool as runs.py, at T = 2.30 and 2.40.  Correlator of the
two-wave operator O(z) = (sum over a plane of e^{i theta})^2 along z, beside
2·G1(z)^2, its value if the two waves don't feel each other.  Writes
runs_pair_results.json.  ~5 minutes.
"""
import json, math, time
import numpy as np
src = open('runs.py').read().split("out = {'L'")[0]
exec(src)
rng = np.random.default_rng(11)
out = {'L': L, 'Lz': Lz, 'runs': []}
for T in (2.30, 2.40):
    t0 = time.time()
    th = rng.uniform(-math.pi, math.pi, (L, L, Lz)); delta = 2.0
    for n in range(THERM):
        th, a = sweep(th, T, delta); delta *= 1.05 if a > 0.5 else 0.95
    G1 = np.zeros(Lz); C = np.zeros(Lz)
    for n in range(MEAS):
        th, a = sweep(th, T, delta)
        w1 = np.exp(1j * th).sum(axis=(0, 1)) / L
        G1 += np.fft.ifft(np.abs(np.fft.fft(w1)) ** 2).real
        C += np.fft.ifft(np.abs(np.fft.fft(w1 ** 2)) ** 2).real
    G1 /= MEAS * Lz; C /= MEAS * Lz
    out['runs'].append(dict(T=T, G1=G1.tolist(), C=C.tolist()))
    print(f"T = {T}: {time.time() - t0:.0f} s", flush=True)
json.dump(out, open('runs_pair_results.json', 'w'))
