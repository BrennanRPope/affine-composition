"""Grainy steps, smooth average (finding 18 of 4.4.20.1).

The light-speed writer in 1+1, built as in finding 15: two parts (right-moving, left-moving), each step a light-speed
hop, and a mass turn that mixes the parts: (R, L) -> (R + i*mu*L, L + i*mu*R). Units: light speed 1, mass m = 1,
time T = 3. The smooth rule is the fine-step version with h = 0.01 and mu = m*h at every step; for part 1 it is
compared with the continuum kernel (Bessel functions, the known massive Dirac kernel in 1+1).

1. Fixed regular grid of size eps (Feynman's checkerboard): the average over all paths, compared with the continuum.
2. Grains in time: the mass turn can happen only at random ticks (probability lam*h per fine step, shared by all
   paths), with weight mu = m/lam. Averaged over where the ticks fall.
3. Grains in space: turns only at random fixed cells (probability lam*h per cell), weight m/lam. Averaged over where
   the grains sit.
4. The spread of probabilities over grain placements in 2: mean |psi|^2 minus |mean psi|^2, relative to the smooth one.

Errors are max over windows of width 0.3 in |x| < 2.4 of the averaged left-moving amplitude, relative to the largest
window value. numpy only; fixed seed; a few minutes.
"""
import numpy as np

m, T = 1.0, 3.0


def bessel(z, order):
    out = np.zeros_like(z)
    for k in range(40):
        f = 1.0
        for j in range(1, k + 1):
            f *= j
        g = f
        for j in range(k + 1, k + order + 1):
            g *= j
        out += (-1) ** k * (z / 2) ** (2 * k + order) / (f * g)
    return out


print("1. Fixed grid (checkerboard), average over all paths vs the smooth kernel")
for eps in [0.1, 0.05, 0.025, 0.0125]:
    n = int(round(T / eps)); N = 2 * n + 3; o = n + 1
    R = np.zeros(N, complex); L = np.zeros(N, complex); R[o] = 1
    mu = 1j * m * eps
    for _ in range(n):
        R, L = R + mu * L, L + mu * R
        R = np.roll(R, 1); L = np.roll(L, -1)
    x = (np.arange(N) - o) * eps
    inside = np.abs(x) < T - 0.5
    nz = (np.abs(R) + np.abs(L)) > 0
    s = np.sqrt(np.maximum(T ** 2 - x ** 2, 0))
    kL = 1j * (m / 2) * bessel(m * s, 0)
    sel = nz & inside
    err = np.max(np.abs(L[sel] / (2 * eps) - kL[sel])) / np.max(np.abs(kL[sel]))
    print(f"   grain {eps:.4f}: error {err:.3f}, empty cells inside the cone {np.mean(~nz[inside]):.2f}")

h = 0.01; n = int(round(T / h)); N = 2 * n + 3; o = n + 1
x = (np.arange(N) - o) * h
rng = np.random.default_rng(2)


def run(S, mode, lam):
    p = lam * h; mu = 1j * m / lam
    R = np.zeros((S, N), complex); L = np.zeros((S, N), complex); R[:, o] = 1
    g = (rng.random((S, N)) < p) * mu if mode == "space" else None
    for _ in range(n):
        if mode == "smooth":
            mk = 1j * m * h
        elif mode == "time":
            mk = (rng.random((S, 1)) < p) * mu
        else:
            mk = g
        R, L = R + mk * L, L + mk * R
        R = np.roll(R, 1, axis=1); L = np.roll(L, -1, axis=1)
    return R, L


bins = [(a, a + 0.3) for a in np.arange(-2.4, 2.4, 0.3)]
def win(v): return np.array([v[(x >= a) & (x < b)].sum() for a, b in bins])

sR, sL = run(1, "smooth", 1); sR, sL = sR[0], sL[0]
W = win(sL); scale = np.max(np.abs(W))
ref2 = np.abs(sR) ** 2 + np.abs(sL) ** 2
inside = (np.abs(x) < 2.4) & (ref2 > 0)

print("2-3. Averages over grain placements (error at 2000 and 8000 samples)")
noise = {}
for lam in [5, 20, 80]:
    for mode in ["time", "space"]:
        errs = []; tot = 0; q = 0; Rt = 0; cnt = 0
        for S in [2000, 8000]:
            while cnt < S:
                R, L = run(1000, mode, lam); tot = tot + L.sum(0); cnt += 1000
                if mode == "time":
                    Rt = Rt + R.sum(0); q = q + (np.abs(R) ** 2 + np.abs(L) ** 2).sum(0)
            errs.append(np.max(np.abs(win(tot / cnt) - W)) / scale)
        if mode == "time":
            spread = q / cnt - np.abs(Rt / cnt) ** 2 - np.abs(tot / cnt) ** 2
            noise[lam] = np.mean(spread[inside]) / np.mean(ref2[inside])
        what = "grains in time " if mode == "time" else "grains in space"
        print(f"   grain {1/lam:.4f}, {what}: error {errs[0]:.3f} -> {errs[1]:.3f}")
print("4. Spread of probabilities over tick placements, relative to the smooth one")
for lam, v in noise.items():
    print(f"   grain {1/lam:.4f}: {v:.2f}")
