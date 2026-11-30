"""Helpers for 6.2.7, one polar pin per vortex.

A point vortex of strength G at pin c makes the complex velocity  u - i v = G / (2 pi i (z - c)).
Its flow turns every point around c: in c's own polar chart (log r, theta) the flow is a pure turn.
In the law's letters a turn by angle alpha about c is y = m x + b with m = e^{i alpha}, b = c (1 - m):
the element a = b on dial k = -1/c (the wall -1/k is the pin c). Numbers are complex throughout.
"""
import numpy as np

TWO_PI = 2 * np.pi

# The crowd used throughout: six vortices bunched within radius 0.45 of the origin, mixed spins.
PINS = np.array([0.30 + 0.12j, -0.26 + 0.22j, 0.06 - 0.33j, -0.18 - 0.14j, 0.38 - 0.24j, -0.05 + 0.40j])
SPINS = np.array([1.0, 1.0, -1.0, 1.0, -0.7, 0.8])


def conj_velocity(z, pins=PINS, spins=SPINS, core=0.0):
    """u - i v at points z. core > 0 gives Lamb-Oseen blobs (radius core), the viscous version."""
    z = np.asarray(z, dtype=complex)
    w = np.zeros_like(z)
    for c, g in zip(pins, spins):
        d = z - c
        f = 1.0 if core == 0 else (1 - np.exp(-np.abs(d) ** 2 / core ** 2))
        w = w + g * f / (2j * np.pi * d)
    return w


def velocity(z, **kw):
    """u + i v (the complex number pointing along the flow)."""
    return np.conj(conj_velocity(z, **kw))


def turn_fraction(z, centre, vel):
    """Share of the kinetic energy at z that is a turn about `centre` (the azimuthal part)."""
    er = (z - centre) / np.abs(z - centre)
    ut = np.imag(np.conj(er) * vel)       # azimuthal component
    return ut ** 2 / np.abs(vel) ** 2


def origin_series(z, pins=PINS, spins=SPINS, terms=16):
    """One pin at the origin: the outer multipole (Laurent) series of u - i v, valid only for |z| > max|c|."""
    z = np.asarray(z, dtype=complex)
    w = np.zeros_like(z)
    for n in range(terms):
        w = w + np.sum(spins * pins ** n) / (2j * np.pi) / z ** (n + 1)
    return w


def turn(alpha, c):
    """A turn by alpha about pin c as (m, b) for y = m x + b."""
    m = np.exp(1j * alpha)
    return m, c * (1 - m)


def law(a, b, k):
    return a + b + k * a * b


def compose(f, g):
    """(f o g)(x) = f(g(x)) for f = (m1, b1), g = (m2, b2)."""
    return f[0] * g[0], f[0] * g[1] + f[1]


def pin_of(f):
    """Fixed point of y = m x + b (None for a pure shift, m = 1: the pin at infinity, k = 0)."""
    m, b = f
    return None if abs(1 - m) < 1e-14 else b / (1 - m)


def kirchhoff_rhs(z, spins):
    """Point vortices moving in each other's flow (Kirchhoff 1876): dz_j/dt = conj(sum_l G_l / (2 pi i (z_j - z_l)))."""
    d = z[:, None] - z[None, :]
    np.fill_diagonal(d, 1.0)
    w = spins[None, :] / (2j * np.pi * d)
    np.fill_diagonal(w, 0.0)
    return np.conj(np.sum(w, axis=1))


def run(z0, spins, t, steps):
    """RK4 for the crowd. Returns the path, shape (steps+1, N)."""
    h = t / steps
    z = np.array(z0, dtype=complex)
    out = [z.copy()]
    for _ in range(steps):
        k1 = kirchhoff_rhs(z, spins); k2 = kirchhoff_rhs(z + h / 2 * k1, spins)
        k3 = kirchhoff_rhs(z + h / 2 * k2, spins); k4 = kirchhoff_rhs(z + h * k3, spins)
        z = z + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        out.append(z.copy())
    return np.array(out)


def pin_step(p, c, g, h):
    """Exact flow of ONE pin for time h on tracer points p: a turn about c by g h / (2 pi r^2)."""
    d = p - c
    return c + d * np.exp(1j * g * h / (TWO_PI * np.abs(d) ** 2))


def tracer_rk4(p, pins, spins, h):
    f = lambda q: velocity(q, pins=pins, spins=spins)
    k1 = f(p); k2 = f(p + h / 2 * k1); k3 = f(p + h / 2 * k2); k4 = f(p + h * k3)
    return p + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)


def tracer_exact(p, pins, spins, h, sub=64):
    for _ in range(sub):
        p = tracer_rk4(p, pins, spins, h / sub)
    return p


def pins_in_turn(p, pins, spins, h, order=None):
    """One step done pin by pin (Lie splitting): each pin turns the tracer about itself, one after another."""
    idx = range(len(pins)) if order is None else order
    for j in idx:
        p = pin_step(p, pins[j], spins[j], h)
    return p


def pins_strang(p, pins, spins, h):
    """Symmetric (Strang) order: half steps forward through the pins, then back."""
    n = len(pins)
    for j in range(n):
        p = pin_step(p, pins[j], spins[j], h / 2)
    for j in reversed(range(n)):
        p = pin_step(p, pins[j], spins[j], h / 2)
    return p


def group_series(z, groups, centres=None, terms=16, pins=PINS, spins=SPINS):
    """Several pins in tandem: each group of vortices gets its own multipole series about its own centre.
    groups: lists of vortex indices; centres: one per group (default: the group's mean position).
    One group holding every vortex, centred at 0, is the single-origin view; one vortex per group is
    one pin per vortex (then the series is exact after one term)."""
    z = np.asarray(z, dtype=complex)
    w = np.zeros_like(z)
    for i, G in enumerate(groups):
        p = np.mean(pins[G]) if centres is None else centres[i]
        cs, gs = pins[G] - p, spins[G]
        for n in range(terms):
            w = w + np.sum(gs * cs ** n) / (2j * np.pi) / (z - p) ** (n + 1)
    return w


GROUPINGS = {  # the tandem views compared on the page
    "1 pin (the origin)": ([list(range(6))], [0j]),
    "2 pins": ([[0, 2, 4], [1, 3, 5]], None),
    "3 pins": ([[0, 4], [2, 3], [1, 5]], None),
    "6 pins (one per vortex)": ([[i] for i in range(6)], None),
}


def numbers_needed(z, groups, centres, tol=1e-3, top=80):
    """Fewest series terms in all (terms per pin x pins) for relative error below tol at every point z;
    None if no number of terms up to `top` per pin gets there (the series does not converge there)."""
    ex = conj_velocity(z)
    with np.errstate(all="ignore"):
        for M in range(1, top + 1):
            e = np.max(np.abs(group_series(z, groups, centres, M) - ex) / np.abs(ex))
            if e < tol:
                return M * len(groups)
    return None


def inside_points(n=4000, seed=0, radius=0.45, keep_off=0.08):
    """Viewing points inside the crowd, between the vortices (at least keep_off from every pin)."""
    rng = np.random.default_rng(seed)
    z = rng.uniform(-radius, radius, n) + 1j * rng.uniform(-radius, radius, n)
    return z[(np.abs(z) < radius) & (np.min(np.abs(z[:, None] - PINS[None, :]), axis=1) > keep_off)]
