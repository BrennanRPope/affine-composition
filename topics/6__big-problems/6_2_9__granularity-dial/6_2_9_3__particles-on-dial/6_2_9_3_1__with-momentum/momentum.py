"""Sync with momentum (6.2.9.3.1). Each clock keeps a rate of turning w; sync pulls on the
rate, not on the turn: dtheta/dt = w, dw/dt = K * sum sin(theta_y - theta_x) - gamma * w.
gamma -> large with K/gamma fixed is the plain sync of 6.2.9.3. Leapfrog, DT = 0.1."""
import sys, os
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from particles import pull, charges, energy, pair, step, wrap  # noqa: E402

DT = 0.1


def cost(th, w):
    """Total sync cost plus motion cost, per cell (conserved when gamma = 0)."""
    return energy(th) + 0.5 * (w ** 2).mean()


def run(th, w, gamma, t_end, times=(), record=None, dt=DT):
    """Leapfrog (kick-drift-kick); damping applied exactly per half kick."""
    f = np.exp(-gamma * dt / 2)
    t, out = 0.0, {}
    times = sorted(times)
    k = 0
    while t < t_end - 1e-9:
        w = f * (w + 0.5 * dt * pull(th))
        th = th + dt * w
        w = f * w + 0.5 * dt * pull(th)
        t += dt
        while k < len(times) and t >= times[k] - 1e-9:
            out[times[k]] = (th.copy(), w.copy())
            if record is not None:
                record(times[k], th, w)
            k += 1
    return th, w, out


def relax(th, steps=20000):
    """Plain sync (every cell, every step) until the cost stops falling."""
    e_old = None
    for k in range(steps):
        th = step(th, None, 1)
        if k % 2000 == 1999:
            e = energy(th)
            if e_old is not None and e_old - e < 1e-11:
                break
            e_old = e
    return th


def kicked(th, v, sign=+1):
    """Rate field that moves the +1 kept turn along x at speed v: w = -v * d(theta_plus)/dx,
    read from the pair's own field near that turn (a boosted vortex, to first order)."""
    gx = wrap(np.roll(th, -1, 0) - np.roll(th, 1, 0)) / 2
    return -v * gx


def pair_parts(L, r0):
    """The +1 and -1 continuum fields of particles.pair (b = 1), separately."""
    x = np.arange(L) + 0.5
    X, Y = np.meshgrid(x, x, indexing='ij')
    c, o = L / 2, 0.37
    x1, x2, y0 = c - r0 / 2 + o, c + r0 / 2 + o, c + o
    return X, Y, x1, x2, y0


def toward(L, r0, v):
    """Rates that send the +1 toward the -1 at speed v and the -1 toward the +1 at v."""
    X, Y, x1, x2, y0 = pair_parts(L, r0)
    dxp = -(Y - y0) / ((X - x1) ** 2 + (Y - y0) ** 2)      # d/dx of atan2(Y-y0, X-x1)
    dxm = -(Y - y0) / ((X - x2) ** 2 + (Y - y0) ** 2)
    return -v * dxp - (-v) * (-dxm)                          # theta = theta_+ - theta_-


def meets(th, w, gamma, t_end, every=25):
    t = 0.0
    while t < t_end - 1e-9:
        th, w, _ = run(th, w, gamma, every)
        t += every
        if not charges(th).any():
            return t
    return np.inf


def memory_step(th, th_prev, mu, dt=DT):
    """The same rule written as the log reading its last two entries:
    theta_next = theta + mu * (theta - theta_prev) + dt^2 * pull(theta).
    mu = 1 is full momentum, mu = 0 is a plain sync step of size dt^2."""
    return th + mu * (th - th_prev) + dt * dt * pull(th)
