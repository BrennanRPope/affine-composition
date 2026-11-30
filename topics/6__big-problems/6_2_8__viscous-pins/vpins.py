"""Helpers for 6.2.8, one polar pin per vortex in viscous Navier-Stokes.

Numbers in the plane are complex. A Lamb-Oseen vortex of circulation G and core s at pin c has vorticity
    w(r) = G / (pi s^2) exp(-r^2 / s^2),   r = |z - c|,
and turns every circle about c at the rate  W(r) = G / (2 pi r^2) (1 - exp(-r^2 / s^2)).
Viscosity nu spreads the core:  s^2(t) = s0^2 + 4 nu t.  The pin c does not move.

The solver is the standard pseudo-spectral 2D Navier-Stokes in vorticity form on the periodic box [0, 2pi)^2,
    w_t + u . grad w = nu lap w,
with 2/3 dealiasing and RK4 with the viscous term handled exactly (integrating factor).
"""
import numpy as np

TWO_PI = 2 * np.pi


# ---------- one vortex, exactly ----------

def oseen_omega(r, G, s):
    return G / (np.pi * s ** 2) * np.exp(-r ** 2 / s ** 2)


def oseen_rate(r, G, s):
    """Angular speed of the turn about the pin at radius r (finite at r = 0: G / (2 pi s^2))."""
    r = np.asarray(r, dtype=float)
    out = np.empty_like(r)
    small = r < 1e-6 * s
    out[small] = G / (TWO_PI * s ** 2)
    rr = r[~small]
    out[~small] = G / (TWO_PI * rr ** 2) * (1 - np.exp(-rr ** 2 / s ** 2))
    return out


def burgers_rate(r, G, s):
    """Burgers vortex: the same swirl profile, held steady by inflow u_r = -g r / 2 with s^2 = 4 nu / g."""
    return oseen_rate(r, G, s)


def turn_map(alpha, c, grow=0.0):
    """A turn by alpha about pin c, with radial scale e^{grow}: y = m x + b, m = e^{grow + i alpha}, b = c (1 - m)."""
    m = np.exp(grow + 1j * alpha)
    return m, c * (1 - m)


def law(a, b, k):
    return a + b + k * a * b


def compose(f, g):
    return f[0] * g[0], f[0] * g[1] + f[1]


def pin_of(f):
    m, b = f
    return None if abs(1 - m) < 1e-14 else b / (1 - m)


# ---------- the solver ----------

class Box:
    def __init__(self, n, nu):
        self.n, self.nu = n, nu
        x = np.arange(n) * TWO_PI / n
        self.X, self.Y = np.meshgrid(x, x, indexing="xy")
        kx = np.fft.fftfreq(n, 1.0 / n)
        ky = np.fft.rfftfreq(n, 1.0 / n)
        # rfft2 on an array indexed [iy, ix] transforms the last axis (x) with rfft.
        self.KX = np.broadcast_to(ky[None, :], (n, n // 2 + 1)).copy()   # x wavenumbers (rfft axis)
        self.KY = np.broadcast_to(kx[:, None], (n, n // 2 + 1)).copy()   # y wavenumbers
        self.K2 = self.KX ** 2 + self.KY ** 2
        self.K2inv = np.where(self.K2 == 0, 0.0, 1.0 / np.where(self.K2 == 0, 1, self.K2))
        kmax = n // 3
        self.mask = (np.abs(self.KX) < kmax) & (np.abs(self.KY) < kmax)

    def velocity(self, wh):
        psih = wh * self.K2inv          # lap psi = -w  ->  psi_h = w_h / k^2
        u = np.fft.irfft2(1j * self.KY * psih, s=(self.n, self.n))
        v = np.fft.irfft2(-1j * self.KX * psih, s=(self.n, self.n))
        return u, v

    def rhs(self, wh):
        u, v = self.velocity(wh)
        wx = np.fft.irfft2(1j * self.KX * wh, s=(self.n, self.n))
        wy = np.fft.irfft2(1j * self.KY * wh, s=(self.n, self.n))
        return -np.fft.rfft2(u * wx + v * wy) * self.mask

    def step(self, wh, dt):
        e = np.exp(-self.nu * self.K2 * dt / 2)
        k1 = self.rhs(wh)
        k2 = self.rhs(e * (wh + dt / 2 * k1))
        k3 = self.rhs(e * wh + dt / 2 * k2)
        k4 = self.rhs(e * e * wh + dt * e * k3)
        return e * e * wh + dt / 6 * (e * e * k1 + 2 * e * (k2 + k3) + k4)

    def blobs(self, pins, spins, s):
        """Lamb-Oseen blobs at complex pins, with periodic images (3x3)."""
        w = np.zeros_like(self.X)
        for c, g in zip(pins, spins):
            for ix in (-1, 0, 1):
                for iy in (-1, 0, 1):
                    dx = self.X - (c.real + ix * TWO_PI)
                    dy = self.Y - (c.imag + iy * TWO_PI)
                    w += oseen_omega(np.hypot(dx, dy), g, s)
        return w

    def run(self, w0, t, dt, every):
        wh = np.fft.rfft2(w0) * self.mask
        snaps, times = [np.fft.irfft2(wh, s=(self.n, self.n))], [0.0]
        steps = int(round(t / dt))
        for i in range(1, steps + 1):
            wh = self.step(wh, dt)
            if i % every == 0:
                snaps.append(np.fft.irfft2(wh, s=(self.n, self.n)))
                times.append(i * dt)
        return np.array(times), np.array(snaps)


# ---------- finding pins in a vorticity field ----------

def find_pins(box, w, sign, frac=0.25, reach=2, floor=0.02):
    """Pins of one sign: local extrema of w (over a (2 reach + 1)^2 neighbourhood) above frac of the peak.
    Every grid point of that sign goes to its nearest extremum (periodic distance); each cell gives a pin
    (vorticity-weighted centre over the part above floor x its peak), its circulation, and its core size from
    the peak, s = sqrt(G / (pi w_peak)) (exact for Lamb-Oseen, and blind to faint far-off ripples)."""
    n = box.n
    a = np.where(sign * w > 0, sign * w, 0.0)
    peak = a.max()
    nb = [np.roll(np.roll(a, i, 0), j, 1) for i in range(-reach, reach + 1) for j in range(-reach, reach + 1)
          if (i, j) != (0, 0)]
    is_max = (a >= np.max(nb, axis=0)) & (a > frac * peak)
    iy, ix = np.nonzero(is_max)
    if len(iy) == 0:
        return []
    Z = box.X + 1j * box.Y
    seeds = box.X[iy, ix] + 1j * box.Y[iy, ix]
    dist = np.array([np.abs(wrap(Z - c)) for c in seeds])
    owner = np.argmin(dist, axis=0)
    dA = (TWO_PI / n) ** 2
    out = []
    for j, c in enumerate(seeds):
        cell = np.where(owner == j, a, 0.0)
        G = cell.sum() * dA
        top = cell.max()
        core = np.where(cell > floor * top, cell, 0.0)
        dz = wrap(Z - c)
        cen = c + (core * dz).sum() / core.sum()
        s = np.sqrt(G / (np.pi * top))
        cen = complex(cen.real % TWO_PI, cen.imag % TWO_PI)
        out.append((cen, sign * G, s))
    return out


def all_pins(box, w, frac=0.25):
    return find_pins(box, w, +1, frac) + find_pins(box, w, -1, frac)


def wrap(dz):
    """Shortest periodic separation."""
    return ((dz.real + np.pi) % TWO_PI - np.pi) + 1j * ((dz.imag + np.pi) % TWO_PI - np.pi)


def pin_model(box, pins):
    """The per-pin picture: one round Lamb-Oseen turn per found pin, with its measured circulation and core."""
    return sum(box.blobs([c], [g], s) for c, g, s in pins)


def rel_error(box, w, model):
    """Relative L2 error of the velocity rebuilt from the model vorticity (velocity is what the pins claim)."""
    wh, mh = np.fft.rfft2(w), np.fft.rfft2(model)
    u1, v1 = box.velocity(wh)
    u2, v2 = box.velocity(mh)
    return np.sqrt(np.sum((u1 - u2) ** 2 + (v1 - v2) ** 2) / np.sum(u1 ** 2 + v1 ** 2))


def centre_of_vorticity(box, w, ref):
    """Circulation-weighted mean position of positive (or all) vorticity, unwrapped about ref."""
    dz = wrap((box.X + 1j * box.Y) - ref)
    return ref + np.sum(w * dz) / np.sum(w)


# ---------- chart bookkeeping: merge tree (persistence) and Morse counts ----------

def persistent_peaks(a, min_persistence):
    """Peaks of a (periodic grid) found with the superlevel-set merge tree: sweep from the top down, joining
    grid points to their 4 neighbours; when two lumps meet at a saddle, the lower peak dies with persistence
    (its height - the saddle height). Returns [(iy, ix, persistence)] for peaks whose persistence exceeds
    min_persistence; the highest peak gets persistence = its height - min(a)."""
    n0, n1 = a.shape
    flat = a.ravel()
    order = np.argsort(-flat, kind="stable")
    parent = -np.ones(flat.size, dtype=np.int64)
    peak_of = {}

    def find(i):
        r = i
        while parent[r] != r:
            r = parent[r]
        while parent[i] != r:
            parent[i], i = r, parent[i]
        return r

    out = []
    for i in order:
        parent[i] = i
        peak_of[i] = i
        y, x = divmod(int(i), n1)
        for dy, dx in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            j = ((y + dy) % n0) * n1 + (x + dx) % n1
            if parent[j] < 0:
                continue
            ri, rj = find(i), find(j)
            if ri == rj:
                continue
            pi, pj = peak_of[ri], peak_of[rj]
            hi, lo = (pi, pj) if flat[pi] >= flat[pj] else (pj, pi)
            if lo != i:   # a real peak dies here (not the point that just joined)
                pers = flat[lo] - flat[i]
                if pers > min_persistence:
                    out.append((*divmod(int(lo), n1), pers))
            parent[rj if peak_of[rj] == lo else ri] = ri if peak_of[rj] == lo else rj
            peak_of[find(i)] = hi
    top = peak_of[find(order[0])]
    out.append((*divmod(int(top), n1), flat[top] - flat.min()))
    return out


def chart_count(w, min_persistence):
    """Charts = persistent peaks of w (spinning one way) plus persistent peaks of -w (the other way)."""
    return len(persistent_peaks(w, min_persistence)), len(persistent_peaks(-w, min_persistence))


def morse_counts(f):
    """Critical points of f on the periodic grid, triangulated by the (1, 1) diagonal (Banchoff's PL Morse
    theory). Index of a vertex = 1 - (sign changes around its 6 neighbours)/2; the indices sum to the Euler
    characteristic of the torus, 0. Returns (maxima, minima, saddles counted with multiplicity)."""
    ring = [(0, 1), (1, 1), (1, 0), (0, -1), (-1, -1), (-1, 0)]  # (dy, dx) in cyclic order
    d = np.array([np.roll(np.roll(f, -dy, 0), -dx, 1) - f for dy, dx in ring])
    s = np.sign(d)
    changes = np.sum(s != np.roll(s, 1, axis=0), axis=0)
    mx = int(np.sum((changes == 0) & (s[0] < 0)))
    mn = int(np.sum((changes == 0) & (s[0] > 0)))
    sad = int(np.sum(changes // 2 - 1, where=changes >= 4, initial=0))
    return mx, mn, sad


def velocity_at(box, w, pts):
    """u + i v of the periodic flow with vorticity w, evaluated exactly (spectral sum) at complex points."""
    n = box.n
    wh = np.fft.fft2(w)
    kx = np.fft.fftfreq(n, 1.0 / n)
    KX, KY = np.meshgrid(kx, kx)
    K2 = KX ** 2 + KY ** 2
    psih = np.where(K2 == 0, 0, wh / np.where(K2 == 0, 1, K2))
    uh, vh = 1j * KY * psih, -1j * KX * psih
    out = []
    for z in np.atleast_1d(pts):
        ph = np.exp(1j * (KX * z.real + KY * z.imag)) / n ** 2
        out.append(np.real(np.sum(uh * ph)) + 1j * np.real(np.sum(vh * ph)))
    return np.array(out)


# ---------- the quantum bridges ----------

def madelung_velocity(z, pins, windings, hbar_over_m=1.0):
    """u - i v of psi = prod (z - c_j)^{n_j}: velocity (hbar/m) grad arg(psi). Each zero is a quantized vortex."""
    z = np.asarray(z, dtype=complex)
    return sum(hbar_over_m * n / (1j * (z - c)) for c, n in zip(pins, windings))


def cole_hopf_velocity(z, pins, powers, nu):
    """u - i v = -2 nu d/dz log(phi) for phi = prod (z - c_j)^{p_j} (complex powers allowed)."""
    z = np.asarray(z, dtype=complex)
    return sum(-2 * nu * p / (z - c) for c, p in zip(pins, powers))
