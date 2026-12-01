"""6.2.9.2 tools: run Stam's graphics fluid on finer and finer grids against well-resolved Navier-Stokes, and out
and back with no viscosity, to see whether its gap closes smoothly. Uses 6.2.9's grain.py."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from grain import Stam2D, shear_layer, spectral_vorticity_box, TWO_PI  # noqa: E402


def resample(f, n):
    """A band-limited periodic field on an m x m grid, read on an n x n grid (exact when the field has no
    wavenumbers at or above n/2)."""
    m = f.shape[0]
    F = np.fft.fft2(f)
    k = np.fft.fftfreq(m, 1.0 / m)
    keep = np.abs(k) < n / 2
    G = np.zeros((n, n), complex)
    kn = np.fft.fftfreq(n, 1.0 / n)
    iy = np.array([np.where(kn == q)[0][0] for q in k[keep]])
    G[np.ix_(iy, iy)] = F[np.ix_(keep, keep)]
    return np.real(np.fft.ifft2(G)) * (n / m) ** 2


def reference(N, nu, times, dt):
    """Pseudo-spectral Navier-Stokes from the shear layer: velocities and the enstrophy wavenumber k99 (holding 99%
    of the enstrophy) at each time."""
    b = spectral_vorticity_box(N, nu)
    u, v = shear_layer(b.X, b.Y)
    k = np.fft.fftfreq(N, 1.0 / N)
    KX, KY = np.meshgrid(k, k)
    w = np.real(np.fft.ifft2(1j * KX * np.fft.fft2(v) - 1j * KY * np.fft.fft2(u)))
    wh = np.fft.rfft2(w) * b.mask
    out, t, K = {}, 0.0, np.sqrt(b.K2)
    for T in times:
        for _ in range(int(round((T - t) / dt))):
            wh = b.step(wh, dt)
        t = T
        e = np.abs(wh) ** 2 * np.where(b.KX == 0, 1, 2)
        order = np.argsort(K.ravel())
        cum = np.cumsum(e.ravel()[order]) / e.sum()
        out[T] = dict(uv=b.velocity(wh), k99=float(K.ravel()[order][np.searchsorted(cum, 0.99)]))
    return out


def stam_run(n, nu, times, cfl=0.5):
    s = Stam2D(n, nu)
    u, v = s.projected(*shear_layer(s.X, s.Y))
    dt = cfl * s.h
    out, t = {}, 0.0
    for T in times:
        steps = int(round((T - t) / dt))
        for _ in range(steps):
            u, v = s.step(u, v, dt)
        t += steps * dt
        out[T] = (u.copy(), v.copy())
    return out


def gap(stam_uv, ref_uv):
    """Relative L2 distance of Stam's velocity from the reference read on Stam's grid, and Stam's energy ÷ the
    reference's."""
    n = stam_uv[0].shape[0]
    ru, rv = resample(ref_uv[0], n), resample(ref_uv[1], n)
    su, sv = stam_uv
    d = np.sqrt(np.sum((su - ru) ** 2 + (sv - rv) ** 2) / np.sum(ru ** 2 + rv ** 2))
    return float(d), float(np.sum(su ** 2 + sv ** 2) / np.sum(ru ** 2 + rv ** 2))


def stam_back(n, T, cfl=0.5):
    """Out for T with no viscosity, every velocity turned round, back for T: relative L2 miss in velocity."""
    s = Stam2D(n, 0.0)
    u0, v0 = s.projected(*shear_layer(s.X, s.Y))
    u, v, dt = u0, v0, cfl * s.h
    steps = int(round(T / dt))
    for _ in range(steps):
        u, v = s.step(u, v, dt)
    u, v = -u, -v
    for _ in range(steps):
        u, v = s.step(u, v, dt)
    return float(np.sqrt(np.sum((-u - u0) ** 2 + (-v - v0) ** 2) / np.sum(u0 ** 2 + v0 ** 2)))
