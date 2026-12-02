"""Particles of the clock net on the granularity dial (6.2.9.3).

Fine grain: an L x L periodic net of cells. Each cell keeps its own clock (a turn
theta, the operation's complex level on the unit circle). There is no shared tick:
at each log step every cell updates on its own with chance P (its own turn), and an
update moves it toward its neighbours (sync, stiffness K = 1 per unit time).
Link turns are synced away (4.4.29.18): only a turn held around a loop survives,
and that kept turn is the particle (charge +1 or -1 on a plaquette).

Coarse view at setting b (odd): average e^{i theta} over b x b blocks, keep the
angle. Coarse engine at setting b: the same sync rule run on the coarse grid
(spacing b, time step scaled by b^2), started from a coarse view.
"""
import numpy as np

P, COEF, DT = 0.5, 0.2, 0.1      # own-turn chance, move per update, fine time per log step
TWO_PI = 2 * np.pi


def wrap(x):
    return (x + np.pi) % TWO_PI - np.pi


def pull(th):
    """Sum of sin(theta_y - theta_x) over the four neighbours."""
    return (np.sin(np.roll(th, 1, 0) - th) + np.sin(np.roll(th, -1, 0) - th)
            + np.sin(np.roll(th, 1, 1) - th) + np.sin(np.roll(th, -1, 1) - th))


def step(th, rng, p=P):
    """One log step: each cell takes its own turn with chance p."""
    if p >= 1:                       # every cell every step, same mean rate
        return th + COEF * P * pull(th)
    mask = rng.random(th.shape) < p
    return th + COEF * pull(th) * mask


def charges(th):
    """Kept turn on each plaquette (lower-left corner at the index), integers."""
    a = th
    b_ = np.roll(th, -1, 0)
    c = np.roll(b_, -1, 1)
    d = np.roll(th, -1, 1)
    w = wrap(b_ - a) + wrap(c - b_) + wrap(d - c) + wrap(a - d)
    return np.rint(w / TWO_PI).astype(int)


def view(th, b):
    """Coarse view: block mean of e^{i theta}; returns angle and agreement |z|."""
    if b == 1:
        return th.copy(), np.ones_like(th)
    L = th.shape[0]
    z = np.exp(1j * th).reshape(L // b, b, L // b, b).mean(axis=(1, 3))
    return np.angle(z), np.abs(z)


def enclosed(q, b):
    """Net fine charge inside each coarse plaquette (corners at block centres, odd b)."""
    if b == 1:
        return q
    c = (b - 1) // 2
    L = q.shape[0]
    qs = np.roll(q, (-c, -c), axis=(0, 1))
    return qs.reshape(L // b, b, L // b, b).sum(axis=(1, 3))


def energy(th):
    """Sync cost per cell, sum of 1 - cos over links / cells."""
    return (2 - np.cos(np.roll(th, -1, 0) - th) - np.cos(np.roll(th, -1, 1) - th)).mean()


def run_fine(L, seed, times, p=P):
    rng = np.random.default_rng(seed)
    th = rng.uniform(-np.pi, np.pi, (L, L))
    out, t, k = {}, 0.0, 0
    for T in times:
        while t < T - 1e-9:
            th = step(th, rng, p)
            t += DT
        out[T] = th.copy()
    return out


def run_engine(th0, b, t0, times, seed, p=P):
    """Sync on the coarse grid (spacing b): fine time per log step DT * b^2."""
    rng = np.random.default_rng(seed + 1000 * b)
    th, t, out = th0.copy(), t0, {}
    for T in times:
        while t < T - 1e-9:
            th = step(th, rng, p)
            t += DT * b * b
        out[T] = th.copy()
    return out


def pair(L, b, r0):
    """A +1 and a -1 kept turn r0 apart (fine units) on a grid of spacing b."""
    n = L // b
    x = (np.arange(n) + 0.5) * b
    X, Y = np.meshgrid(x, x, indexing='ij')
    c, o = L / 2, 0.37 * b               # keep the cores off grid lines
    return (np.arctan2(Y - c - o, X - (c - r0 / 2 + o))
            - np.arctan2(Y - c - o, X - (c + r0 / 2 + o)))


def meet_time(L, b, r0, tmax=40000):
    """Time for the pair to meet and vanish under sync (every cell every step).
    Returns inf if the pair stops moving (the cost no longer falls) before meeting."""
    th, t, k, e_old = pair(L, b, r0), 0.0, 0, None
    while t < tmax:
        th = step(th, None, 1)
        t += DT * b * b
        k += 1
        if not np.abs(charges(th)).any():
            return t
        if k % 2000 == 0:
            e = energy(th)
            if e_old is not None and e_old - e < 1e-11:
                return np.inf
            e_old = e
    return np.nan
