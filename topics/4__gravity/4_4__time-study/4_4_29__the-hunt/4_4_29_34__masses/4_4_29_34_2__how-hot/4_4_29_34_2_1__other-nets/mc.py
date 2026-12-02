"""Heat-bath measuring tool (not part of the axioms): checkerboard-style Metropolis by
colour classes plus cost-keeping reflections, on any net from nets.py.  Used only to
find each net's own critical temperature, from where the ratio <m^4>/<m^2>^2 of two
net sizes cross (Binder 1981)."""
import math
import numpy as np

def sweep(th, A, colours, T, rng, delta=1.6, n_over=2):
    for cl in colours:
        C = A[cl] @ np.cos(th); S = A[cl] @ np.sin(th)
        new = th[cl] + delta * rng.uniform(-1, 1, len(cl))
        dE = -(np.cos(new) * C + np.sin(new) * S) + (np.cos(th[cl]) * C + np.sin(th[cl]) * S)
        acc = rng.random(len(cl)) < np.exp(-np.clip(dE / T, -50, 50))
        th[cl] = np.where(acc, new, th[cl])
    for _ in range(n_over):
        for cl in colours:
            C = A[cl] @ np.cos(th); S = A[cl] @ np.sin(th)
            th[cl] = 2 * np.arctan2(S, C) - th[cl]
    return th

def binder(A, colours, T, therm, meas, seed):
    rng = np.random.default_rng(seed); N = A.shape[0]
    th = rng.uniform(-math.pi, math.pi, N)
    for _ in range(therm): sweep(th, A, colours, T, rng)
    m2 = m4 = 0.0
    for _ in range(meas):
        sweep(th, A, colours, T, rng)
        m = abs(np.exp(1j * th).mean()) ** 2
        m2 += m; m4 += m * m
    m2 /= meas; m4 /= meas
    return m4 / m2 ** 2, m2
