"""6.2.9.1: is a dial setting exactly as irreversible as what it drops?

Shared tools for the runs and checks. Builds on ../grain.py (Stam's solver, wavelets, the self-set threshold)
and the pseudo-spectral solver of 6.2.8 (vpins.Box)."""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from grain import (Stam2D, shear_layer, spectral_vorticity_box, wavedec2, waverec2, farge_threshold)

LEVELS = 6
TWO_PI = 2 * np.pi


def rel(a, b):
    return float(np.sqrt(np.sum((a - b) ** 2) / np.sum(b ** 2)))


def shear_start(n):
    """The thick shear layer of 6.2.9, as vorticity on an n x n grid, dealiased."""
    b = spectral_vorticity_box(n, 0.0)
    s = Stam2D(n, 0)
    u, v = shear_layer(s.X, s.Y)
    u, v = s.projected(u, v)
    k = np.fft.fftfreq(n, 1.0 / n)
    KX, KY = np.meshgrid(k, k)
    w = np.real(np.fft.ifft2(1j * KX * np.fft.fft2(v) - 1j * KY * np.fft.fft2(u)))
    return np.fft.irfft2(np.fft.rfft2(w) * b.mask, s=(n, n))


def random_start(n, k0=6, seed=1):
    """Decaying 2D turbulence: random phases, energy spectrum peaked at k0 (McWilliams 1984 style),
    normalised to rms vorticity 1, dealiased."""
    rng = np.random.default_rng(seed)
    b = spectral_vorticity_box(n, 0.0)
    K = np.sqrt(b.K2)
    E = K ** 7 / (1 + (K / k0) ** 2) ** 6            # peaked near k0
    amp = np.sqrt(np.where(K > 0, E / np.maximum(K, 1e-12), 0.0)) * K   # |w_k| ~ k sqrt(E/k)
    wh = amp * np.exp(2j * np.pi * rng.random(K.shape)) * b.mask
    w = np.fft.irfft2(wh, s=(n, n))
    return w / np.sqrt(np.mean(w ** 2))


def turbulent_start(n, k0=6, seed=1, spin=20.0, nu=5e-4):
    """Decaying 2D turbulence: the random field run with a small viscosity until coherent vortices have formed
    (they do by t ~ 10 to 20 here, as in McWilliams 1984), then renormalised to rms vorticity 1."""
    box = spectral_vorticity_box(n, nu)
    dt = 0.01 * 256 / n
    _, ws = box.run(random_start(n, k0, seed), spin, dt, int(round(spin / dt)))
    w = ws[-1]
    return w / np.sqrt(np.mean(w ** 2))


# ---------- the settings of the dial: each is a map applied once per interval ----------

def coherent_hard(lam):
    def f(w):
        c = wavedec2(w, LEVELS)
        eps, _ = farge_threshold(c)
        th = lam * eps
        out = [c[0]] + [tuple(np.where(np.abs(x) >= th, x, 0.0) for x in lev) for lev in c[1:]]
        return waverec2(out)
    return f


def coherent_soft(lam):
    """Smooth dial: every detail coefficient keeps the weight c^2 / (c^2 + th^2) (a Wiener-style shrink),
    th = lam x the self-set threshold. No coefficient is ever switched; the weight moves smoothly with lam."""
    def f(w):
        c = wavedec2(w, LEVELS)
        eps, _ = farge_threshold(c)
        th2 = (lam * eps) ** 2
        out = [c[0]] + [tuple(x * x * x / (x * x + th2 + 1e-300) for x in lev) for lev in c[1:]]
        return waverec2(out)
    return f


def spectral_cut(kc, n):
    k = np.fft.fftfreq(n, 1.0 / n)
    kr = np.fft.rfftfreq(n, 1.0 / n)
    keep = (np.abs(k)[:, None] < kc) & (np.abs(kr)[None, :] < kc)
    def f(w):
        return np.fft.irfft2(np.fft.rfft2(w) * keep, s=(n, n))
    return f


def run_with(box, w0, setting, T, every, dt, keep=False):
    """Run the exact (truncated Euler) solver, applying `setting` every `every` time units, to T, turn round,
    run back. Returns back-to-start error and the per-interval drops |w - setting(w)| / |w|."""
    m = int(round(every / dt))
    w = w0.copy()
    drops, fields = [], []
    for sign in (+1, -1):
        if sign < 0:
            w = -w
        for _ in range(int(round(T / every))):
            _, ws = box.run(w, every, dt, m)
            w = ws[-1]
            if setting is not None:
                wf = setting(w)
                drops.append(rel(w, wf) if np.any(w) else 0.0)
                drops[-1] = float(np.sqrt(np.sum((w - wf) ** 2) / np.sum(w ** 2)))
                if keep:
                    fields.append((w - wf) / np.sqrt(np.sum(w ** 2)))
                w = wf
    out = dict(back=rel(-w, w0), drops=drops)
    if keep:
        out["cos"] = [float(np.sum(a * b) / np.sqrt(np.sum(a * a) * np.sum(b * b)))
                      for a, b in zip(fields[:-1], fields[1:])]
    return out


def stam_with(n, w0, T, every):
    """Stam's graphics solver run to T and back with no viscosity; its per-interval drop is its defect against
    the exact solver over that interval, started from the same state."""
    s = Stam2D(n, 0.0)
    box = spectral_vorticity_box(n, 0.0)
    dt_s = 0.5 * s.h
    dt_e = 0.01 * 256 / n
    psih = np.fft.fft2(w0)
    k = np.fft.fftfreq(n, 1.0 / n)
    KX, KY = np.meshgrid(k, k)
    K2 = KX ** 2 + KY ** 2
    K2i = np.where(K2 == 0, 0, 1 / np.where(K2 == 0, 1, K2))

    def vel(w):
        ph = np.fft.fft2(w) * K2i
        return np.real(np.fft.ifft2(1j * KY * ph)), np.real(np.fft.ifft2(-1j * KX * ph))

    u, v = vel(w0)
    u, v = s.projected(u, v)
    steps = int(round(every / dt_s))
    drops = []
    for sign in (+1, -1):
        if sign < 0:
            u, v = -u, -v
        for _ in range(int(round(T / every))):
            wa = s.vorticity(u, v)
            _, ws = box.run(wa, every, dt_e, int(round(every / dt_e)))
            for _ in range(steps):
                u, v = s.step(u, v, dt_s)
            wb = s.vorticity(u, v)
            drops.append(float(np.sqrt(np.sum((wb - ws[-1]) ** 2) / np.sum(ws[-1] ** 2))))
    w1 = s.vorticity(-u, -v)
    return dict(back=rel(w1, w0), drops=drops)


def stretch(box, w0, T, every, dt, size=1e-6, seed=7):
    """How much the exact flow stretches a small error per interval: inject a small random error at the start,
    run to T and back, and read the growth A of the error; the per-interval slope is m = A^(1/N), N intervals."""
    rng = np.random.default_rng(seed)
    d = np.fft.irfft2(np.fft.rfft2(rng.standard_normal(w0.shape)) * box.mask, s=w0.shape)
    d *= size * np.sqrt(np.sum(w0 ** 2) / np.sum(d ** 2))
    a = run_with(box, w0, None, T, every, dt)["back"]
    b = run_with(box, w0 + d, None, T, every, dt)["back"]
    A = b / size
    N = 2 * int(round(T / every))
    return dict(A=A, m=A ** (1.0 / N), exact_back=a)


def compose(drops, m):
    """The error after each interval, if each interval is the affine map e -> m e + d (slope m, intercept d):
    exactly the law's composition, a = d on dial k = (m - 1)/d. Returns the aligned (all errors add) and the
    quadrature (errors in random directions) predictions."""
    e_al, e_q2 = 0.0, 0.0
    for d in drops:
        e_al = m * e_al + d
        e_q2 = m * m * e_q2 + d * d
    return e_al, float(np.sqrt(e_q2))


def growth(box, w0, T, dt, taus, size=1e-6, kind="small", seed=7):
    """How much the reversed exact flow grows an error put in when the run still has tau to go before it is back
    at the start. Runs the exact flow to T, turns round, runs back T - tau, adds a small error, runs the last
    tau, and compares with the clean return. kind 'small': random error in the finest third of wavenumbers
    kept; 'all': random at every kept wavenumber."""
    rng = np.random.default_rng(seed)
    n = w0.shape[0]
    K = np.sqrt(box.K2)
    band = box.mask & ((K > n / 9) if kind == "small" else (K > 0))
    every = int(round(T / dt))
    _, ws = box.run(w0, T, dt, every)
    wT = -ws[-1]
    out = []
    for tau in taus:
        if tau < T:
            _, ws2 = box.run(wT, T - tau, dt, int(round((T - tau) / dt)))
            wmid = ws2[-1]
        else:
            wmid = wT
        d = np.fft.irfft2(np.fft.rfft2(rng.standard_normal(w0.shape)) * band, s=w0.shape)
        d *= size * np.sqrt(np.sum(wmid ** 2) / np.sum(d ** 2))
        if tau > 0:
            _, a = box.run(wmid, tau, dt, int(round(tau / dt)))
            _, b = box.run(wmid + d, tau, dt, int(round(tau / dt)))
            g = np.sqrt(np.sum((b[-1] - a[-1]) ** 2) / np.sum(d ** 2))
        else:
            g = 1.0
        out.append(float(g))
    return out
