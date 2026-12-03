"""Local k on the clock net (page 4.4.29.38): the tools.

Every earlier particle test used one dial k for the whole net. Here each cell i carries
its own dial k_i. Three readings of "its own k" are tried, each on the nets of 4.4.29.35
(one row) and 4.4.29.36 (3D, rings), whose tools are reused unchanged from ring.py.

A. Static or jumping k, values read through the lift. A cell's value a_i on dial k_i has
   slope m_i = 1 + k_i a_i (axiom 1). Two cells compare by their slopes, m_j / m_i, which
   is the only rule that keeps the lift on both sides. Then k is a relabelling: moving a
   value from dial k to dial k' keeps its slope, a' = (k / k') a, and nothing the net does
   can see it (Lean: Lean_4_4_29_38__LocalK).

B. k = i*kappa sets the turn per entry: every cell writes the same entry each tick, so
   the cell's clock turns kappa_i per unit time. kappa is the cell's own clock rate.
   B1: kappa fixed by place (a field of natural rates, Kuramoto's lattice).
   B2: kappa moves with the sync current, kappa' = pull: this is axiom 5's momentum.

C. kappa is the price of a conserved amount n at the cell (C70: the price of energy at a
   place is its clock rate). Values keep a size, psi = sqrt(n) e^{i theta}; links compare
   values through the lift, Re(conj(m_i) m_j) = sqrt(n_i n_j) cos(step); the motion is
   first order (the path weight is the operation at k = i, C61), so
   i psi' = -1/2 lap psi + V'(n) psi, and kappa_i = -theta_i' is the cell's dial.
   V is a cost per cell on the amount: 'none' (V = 0), 'gp' (g/2 (n-1)^2, the borrowed
   Gross-Pitaevskii shape) or 'lift' (g/2 (ln n)^2, the lift's own size cost, C87).
"""
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '4_4_29_36__vortex-ring'))
import ring  # noqa: E402  (4.4.29.36's tools, used read-only)

TAU = 2 * np.pi
wrap = ring.wrap
pull = ring.pull
lap = ring.lap


# ---------- A: k as a relabelling ----------

def slopes(a, k):
    return 1 + k * a


def values(m, k):
    return (m - 1) / k


def transport(a, k_from, k_to):
    """Move a value to another dial keeping its slope: a' = (k_from / k_to) a."""
    return a * k_from / k_to


def lift_pull(a, k):
    """The sync pull read through the lift: sum_j Im(m_j / m_i) for unit slopes."""
    m = slopes(a, k)
    p = np.zeros(a.shape)
    for ax in range(3):
        for s in (-1, 1):
            p += np.imag(np.roll(m, s, ax) / m)
    return p


def run_x2_jumping_k(th0, dt, nsteps, rng, spread=1.0):
    """Axiom 5 momentum, with every cell's value stored on its own dial, and every dial
    redrawn at random every tick (values carried to the new dial by `transport`)."""
    k = (rng.normal(size=th0.shape) + 1j * rng.normal(size=th0.shape)) * spread + 1j
    a = values(np.exp(1j * th0), k)
    v = np.zeros(th0.shape)
    acc = lift_pull(a, k)
    for _ in range(nsteps):
        v += 0.5 * dt * acc
        m = slopes(a, k) * np.exp(1j * dt * v)       # turn each slope by dt * v
        k_new = (rng.normal(size=th0.shape) + 1j * rng.normal(size=th0.shape)) * spread + 1j
        a = values(m, k_new)                          # store it on a fresh dial
        k = k_new
        acc = lift_pull(a, k)
        v += 0.5 * dt * acc
    return np.angle(slopes(a, k))


def run_x2_plain(th0, dt, nsteps):
    th = th0.copy()
    v = np.zeros(th.shape)
    acc = pull(th)
    for _ in range(nsteps):
        v += 0.5 * dt * acc
        th += dt * v
        acc = pull(th)
        v += 0.5 * dt * acc
    return wrap(th)


def loop_transport(ks):
    """Carry a value around a closed loop of dials; return the factor it comes back with."""
    f = 1.0 + 0j
    for i in range(len(ks)):
        f *= ks[i] / ks[(i + 1) % len(ks)]
    return f


# ---------- B: k = i kappa as the cell's clock rate ----------

def run_rates(th, kappa, dt, tmax, every, ref=None, normals=(0, 1, 2)):
    """B1: theta' = kappa + pull (plain sync with a field of rates)."""
    t, rows = 0.0, []
    while True:
        if t >= every * len(rows) - 1e-9:
            n, c, r = ring.ring_shape(th, ref, normals)
            if c is not None:
                ref = c
            rows.append((round(t, 6), n, r, None if c is None else [float(q) for q in c]))
            if n == 0 or t >= tmax - 1e-9:
                break
        th += dt * (kappa + pull(th))
        t += dt
    return rows


def run_kappa_flow(th, kappa, dt, nsteps):
    """B2: each cell's rate kappa moves with the sync current, kappa' = pull, theta' = kappa.
    Stepped as velocity Verlet with kappa in place of the velocity."""
    acc = pull(th)
    for _ in range(nsteps):
        kappa += 0.5 * dt * acc
        th += dt * kappa
        acc = pull(th)
        kappa += 0.5 * dt * acc
    return th, kappa


# ---------- C: kappa as the price of a conserved amount ----------

def vprime(n, kind, g):
    if kind == 'none':
        return np.zeros_like(n)
    if kind == 'gp':
        return g * (n - 1)
    if kind == 'lift':
        return g * np.log(np.maximum(n, 1e-300)) / np.maximum(n, 1e-300)
    raise ValueError(kind)


def vcost(n, kind, g):
    if kind == 'none':
        return np.zeros_like(n)
    if kind == 'gp':
        return 0.5 * g * (n - 1) ** 2
    if kind == 'lift':
        return 0.5 * g * np.log(np.maximum(n, 1e-300)) ** 2
    raise ValueError(kind)


def lap_any(psi):
    """Laplacian on a periodic net of any dimension."""
    out = -2 * psi.ndim * psi
    for ax in range(psi.ndim):
        out = out + np.roll(psi, -1, ax) + np.roll(psi, 1, ax)
    return out


def price_rhs(psi, kind, g):
    return -1j * (-0.5 * lap_any(psi) + vprime(np.abs(psi) ** 2, kind, g) * psi)


def price_step(psi, kind, g, dt):
    k1 = price_rhs(psi, kind, g)
    k2 = price_rhs(psi + 0.5 * dt * k1, kind, g)
    k3 = price_rhs(psi + 0.5 * dt * k2, kind, g)
    k4 = price_rhs(psi + dt * k3, kind, g)
    return psi + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)


def price_energy(psi, kind, g):
    e = 0.0
    for ax in range(psi.ndim):
        e += 0.5 * float((np.abs(np.roll(psi, -1, ax) - psi) ** 2).sum())
    return e + float(vcost(np.abs(psi) ** 2, kind, g).sum())


def local_dial(psi, kind, g):
    """kappa_i = -theta_i' = the price of one more unit at cell i (k_i = i kappa_i)."""
    h = -0.5 * lap_any(psi) + vprime(np.abs(psi) ** 2, kind, g) * psi
    return np.real(np.conj(psi) * h) / np.maximum(np.abs(psi) ** 2, 1e-12)


def grey_soliton(N, v, g, x0=None):
    """The continuum grey soliton of i psi' = -1/2 psi'' + g(|psi|^2 - 1) psi on N cells:
    psi = i v/c + sqrt(1 - v^2/c^2) tanh(sqrt(g (1 - v^2/c^2)) (x - x0)), c = sqrt(g).
    A second dip, the mirror image (moving at -v), half a row away undoes the first one's
    phase step, so the row stays periodic."""
    x = np.arange(N, dtype=float)
    c = np.sqrt(g)
    b = v / c
    w = np.sqrt(g * (1 - b * b))
    x0 = N / 4 if x0 is None else x0
    s1 = 1j * b + np.sqrt(1 - b * b) * np.tanh(w * (x - x0))
    s2 = 1j * b - np.sqrt(1 - b * b) * np.tanh(w * (x - x0 - N / 2))
    return s1 * s2


def dip(psi, ref):
    """Position (sub-cell) and depth of the density dip nearest `ref` on a periodic row."""
    n = np.abs(psi) ** 2
    N = len(n)
    lo, hi = int(ref) - N // 8, int(ref) + N // 8
    idx = np.arange(lo, hi) % N
    j = idx[np.argmin(n[idx])]
    a, b, c = n[(j - 1) % N], n[j], n[(j + 1) % N]
    den = a - 2 * b + c
    off = 0.5 * (a - c) / den if den > 1e-12 else 0.0
    pos = j + off
    pos = ref + ((pos - ref + N / 2) % N - N / 2)
    return pos, float(b)
