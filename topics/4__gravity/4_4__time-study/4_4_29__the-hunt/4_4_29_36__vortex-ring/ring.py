"""Vortex rings on the 3D clock net (page 4.4.29.36): the tools.

Each cell of a periodic L x L x L cubic net carries its own clock theta (axiom 2), a unit
complex number e^{i theta} (axioms 1, 6, 7). Each of the six links costs 1 - cos(step),
the sync cost of axiom 3 (the same net as C75, C99 and 4.4.29.35).

Motion:
  x = 1 (axiom 5 off, plain sync):  theta += dt * pull          (relaxes only)
  x = 2 (flagged axiom 5, mu = 1):  theta'' = pull              (velocity Verlet, no loss)
with pull_i = sum_j sin(theta_j - theta_i) over the six neighbours.

Borrowed row, for contrast only (not from the axioms): the Gross-Pitaevskii net,
  i psi' = -1/2 lap psi + g (|psi|^2 - 1) psi,
where each cell has a complex value of any size (not a unit clock). Its healing length
xi = 1/sqrt(2 g) cells sets a core thickness.

A kept turn (vortex line) pierces a plaquette when the four clock steps around it sum to
+-2 pi. Ring size and place are read from the pierced plaquettes.
"""
import numpy as np

TAU = 2 * np.pi


def wrap(x):
    return (x + np.pi) % TAU - np.pi


def coords(L):
    a = np.arange(L, dtype=float)
    return np.meshgrid(a, a, a, indexing='ij')


def ring_phase(L, R, centre=None, n=1, line=0, zscale=1.0):
    """Phase of a vortex ring of radius R in the x-y plane, axis along z, winding n.

    theta = n [atan2(z, rho - R) - atan2(z, rho + R)]  (the ring and its mirror image, so
    the field is smooth on the axis). line != 0 adds a straight kept turn of winding
    `line` along z through the ring's centre (its partner of opposite winding sits L/2 away
    in x, so the box stays tidy): the ring is then linked with the line, one way to give
    a single clock field's ring a whole-number twist. zscale squeezes the ring along z
    (zscale = gamma for a ring sent moving along z at speed v).
    """
    X, Y, Z = coords(L)
    c = np.array(centre if centre is not None else (L / 2 + 0.31, L / 2 + 0.17, L / 2 + 0.43))
    x, y, z = X - c[0], Y - c[1], (Z - c[2]) * zscale
    rho = np.hypot(x, y)
    th = n * (np.arctan2(z, rho - R) - np.arctan2(z, rho + R))
    if line:
        th = th + line * (np.arctan2(y, x) - np.arctan2(y, x - L / 2))
    return th


def pull(th):
    p = np.zeros_like(th)
    for ax in range(3):
        p += np.sin(np.roll(th, -1, ax) - th) + np.sin(np.roll(th, 1, ax) - th)
    return p


def cost(th):
    return float(sum((1 - np.cos(np.roll(th, -1, ax) - th)).sum() for ax in range(3)))


def plaquettes(th, normals=(0, 1, 2)):
    """Pierced plaquettes whose normal is in `normals`: (centres xyz, windings).

    A ring lying in the x-y plane pierces plaquettes facing x and y; a straight line along
    z pierces plaquettes facing z, so normals=(0, 1) reads the ring apart from the line.
    """
    out = []
    for nax in normals:
        a, b = [ax for ax in range(3) if ax != nax]
        d1 = wrap(np.roll(th, -1, a) - th)
        d2 = wrap(np.roll(np.roll(th, -1, a), -1, b) - np.roll(th, -1, a))
        d3 = wrap(np.roll(th, -1, b) - np.roll(np.roll(th, -1, a), -1, b))
        d4 = wrap(th - np.roll(th, -1, b))
        w = np.rint((d1 + d2 + d3 + d4) / TAU).astype(int)
        idx = np.argwhere(w != 0)
        if len(idx):
            cen = idx.astype(float)
            cen[:, a] += 0.5
            cen[:, b] += 0.5
            out.append((cen, w[w != 0]))
    if not out:
        return np.zeros((0, 3)), np.zeros(0, int)
    return np.concatenate([o[0] for o in out]), np.concatenate([o[1] for o in out])


def ring_shape(th, ref=None, normals=(0, 1, 2)):
    """Read the ring: number of pierced plaquettes (its length in cells), centre, radius.

    Positions are unwrapped around `ref` (the previous centre) so a ring crossing the box
    edge is read whole. Radius is the root-mean-square distance from the centre within the
    ring's plane estimate (distance from the centre's z-axis line).
    """
    L = th.shape[0]
    pts, w = plaquettes(th, normals)
    if len(pts) == 0:
        return 0, None, 0.0
    if ref is None:
        ref = np.full(3, L / 2)
    d = (pts - ref + L / 2) % L - L / 2
    c = ref + d.mean(0)
    rel = d - d.mean(0)
    r = float(np.sqrt((rel[:, 0] ** 2 + rel[:, 1] ** 2).mean()))
    return len(pts), c, r


def energy_x2(th, v):
    return cost(th) + 0.5 * float((v * v).sum())


def run_x2(th, v, dt, tmax, every, ref=None, on_sample=None, normals=(0, 1, 2)):
    """Velocity Verlet for theta'' = pull (flagged axiom 5, x = 2, mu = 1)."""
    t = 0.0
    a = pull(th)
    rows = []
    while True:
        if t >= every * len(rows) - 1e-9:
            n, c, r = ring_shape(th, ref, normals)
            if c is not None:
                ref = c
            rows.append((round(t, 6), n, r, None if c is None else [float(q) for q in c], energy_x2(th, v)))
            if on_sample:
                on_sample(t, th, v)
            if n == 0 or t >= tmax - 1e-9:
                break
        v += 0.5 * dt * a
        th += dt * v
        a = pull(th)
        v += 0.5 * dt * a
        t += dt
    return rows


def run_x1(th, dt, tmax, every, ref=None, stuck_window=100.0, on_sample=None, normals=(0, 1, 2)):
    """Plain sync (x = 1): theta += dt * pull. Stops when the ring is gone, or when the
    cost falls by less than 1e-6 (relative) over `stuck_window` time units (stuck)."""
    t = 0.0
    rows = []
    last_c, last_t = cost(th), 0.0
    outcome = 'open'
    while True:
        if t >= every * len(rows) - 1e-9:
            n, c, r = ring_shape(th, ref, normals)
            if c is not None:
                ref = c
            cc = cost(th)
            rows.append((round(t, 6), n, r, None if c is None else [float(q) for q in c], cc))
            if on_sample:
                on_sample(t, th, None)
            if n == 0:
                outcome = 'gone'
                break
            if t - last_t >= stuck_window:
                if (last_c - cc) < 1e-6 * last_c:
                    outcome = 'stuck'
                    break
                last_c, last_t = cc, t
            if t >= tmax - 1e-9:
                break
        th += dt * pull(th)
        t += dt
    return rows, outcome


# ---------- borrowed row: Gross-Pitaevskii on the same net ----------

def lap(psi):
    out = -6 * psi
    for ax in range(3):
        out = out + np.roll(psi, -1, ax) + np.roll(psi, 1, ax)
    return out


def gp_start(L, R, xi, centre=None):
    """A GP vortex ring: phase as ring_phase, size from a tanh core of width xi, then
    a short relaxation in imaginary time keeps the shape and lets the core settle."""
    X, Y, Z = coords(L)
    c = np.array(centre if centre is not None else (L / 2 + 0.31, L / 2 + 0.17, L / 4 + 0.43))
    x, y, z = X - c[0], Y - c[1], Z - c[2]
    rho = np.hypot(x, y)
    s = np.hypot(rho - R, z)
    amp = np.tanh(s / (np.sqrt(2) * xi))
    th = ring_phase(L, R, centre=c)
    return amp * np.exp(1j * th)


def gp_step(psi, g, dt):
    """One split-free step: RK4 on i psi' = -1/2 lap psi + g(|psi|^2-1) psi."""
    def f(p):
        return -1j * (-0.5 * lap(p) + g * (np.abs(p) ** 2 - 1) * p)
    k1 = f(psi)
    k2 = f(psi + 0.5 * dt * k1)
    k3 = f(psi + 0.5 * dt * k2)
    k4 = f(psi + dt * k3)
    return psi + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
