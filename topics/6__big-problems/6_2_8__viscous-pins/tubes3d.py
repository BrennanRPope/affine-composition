"""Round 2, 3D part of 6.2.8 (coarse; about four minutes on one core, run in parallel). Two Gaussian vortex tubes in the periodic box [0, 2pi)^3
meeting at an angle, run with a small pseudo-spectral Navier-Stokes solver (vorticity form, rotational
nonlinear term, 2/3 dealiasing, RK4 with an integrating factor). Writes tubes3d_results.json and tubes3d.npz.

Cases (N = 48, nu = 0.005 (circulation/nu = 200), run to t = 8, circulation 1 each, core 0.4, the two tubes 1.2 apart in z at the crossing):
  parallel      both along x, same spin            (the 2D merger, now in 3D)
  angle-45      x and (1, 1, 0) / sqrt 2
  orthogonal    x and y
  angle-135     x and (-1, 1, 0) / sqrt 2
  antiparallel  x and -x, bent toward each other by a sine of one box length (Crow-style)

For each tube we track the cross-section of its core where it meets the other tube: the 2x2 spread of
vorticity magnitude in the plane across the tube (an oval chart, as in 2D), and how flat it gets. For the
antiparallel pair we also track reconnection: the circulation still carried along x through the plane x = pi
(Kida and Takaoka's measure), and the same through the plane x = 0, where the bend holds the tubes farthest apart
(a control: there only plain viscous spreading acts).
"""
import json
import numpy as np

TWO_PI = 2 * np.pi


class Box3:
    def __init__(self, n, nu):
        self.n, self.nu = n, nu
        x = np.arange(n) * TWO_PI / n
        self.X, self.Y, self.Z = np.meshgrid(x, x, x, indexing="ij")
        k = np.fft.fftfreq(n, 1.0 / n)
        kz = np.fft.rfftfreq(n, 1.0 / n)
        self.K = np.array(np.meshgrid(k, k, kz, indexing="ij"))
        self.K2 = (self.K ** 2).sum(0)
        self.K2inv = np.where(self.K2 == 0, 0.0, 1.0 / np.where(self.K2 == 0, 1, self.K2))
        kmax = n // 3
        self.mask = (np.abs(self.K) < kmax).all(0)

    def fft(self, f):
        return np.fft.rfftn(f, axes=(1, 2, 3))

    def ifft(self, fh):
        return np.fft.irfftn(fh, s=(self.n,) * 3, axes=(1, 2, 3))

    def project(self, wh):
        return wh - self.K * (self.K * wh).sum(0) * self.K2inv

    def velocity_h(self, wh):
        """u_h = i k x w_h / k^2 (Biot-Savart in Fourier space)."""
        return 1j * np.cross(self.K, wh, axis=0) * self.K2inv

    def rhs(self, wh):
        u = self.ifft(self.velocity_h(wh))
        w = self.ifft(wh)
        nl = self.fft(np.cross(u, w, axis=0))
        return 1j * np.cross(self.K, nl, axis=0) * self.mask

    def step(self, wh, dt):
        e = np.exp(-self.nu * self.K2 * dt / 2)
        k1 = self.rhs(wh)
        k2 = self.rhs(e * (wh + dt / 2 * k1))
        k3 = self.rhs(e * wh + dt / 2 * k2)
        k4 = self.rhs(e * e * wh + dt * e * k3)
        return e * e * wh + dt / 6 * (e * e * k1 + 2 * e * (k2 + k3) + k4)


def tube(box, p0, t, G, s, bend=None):
    """Gaussian tube of circulation G and core s through p0 along unit t (a lattice direction, so it closes on
    itself in the box), its distance measured to the nearest periodic copy. `bend` = (amp, normal) bends it by
    amp * cos(position along t) along `normal`."""
    P = np.array([box.X, box.Y, box.Z])
    best = np.full(box.X.shape, np.inf)
    shifts = [-TWO_PI, 0, TWO_PI]
    for a in shifts:
        for b in shifts:
            for c in shifts:
                q = P - (np.array(p0) + np.array([a, b, c]))[:, None, None, None]
                along = (q * np.array(t)[:, None, None, None]).sum(0)
                if bend is not None:
                    amp, nrm = bend
                    q = q - amp * np.cos(along)[None] * np.array(nrm)[:, None, None, None]
                perp = q - along[None] * np.array(t)[:, None, None, None]
                best = np.minimum(best, (perp ** 2).sum(0))
    mag = G / (np.pi * s ** 2) * np.exp(-best / s ** 2)
    return mag[None] * np.array(t)[:, None, None, None]


CASES = {
    "parallel": ((1, 0, 0), (1, 0, 0), None),
    "angle-45": ((1, 0, 0), (1 / np.sqrt(2), 1 / np.sqrt(2), 0), None),
    "orthogonal": ((1, 0, 0), (0, 1, 0), None),
    "angle-135": ((1, 0, 0), (-1 / np.sqrt(2), 1 / np.sqrt(2), 0), None),
    "antiparallel": ((1, 0, 0), (-1, 0, 0), 0.3),
}


def cross_section(box, w, centre, t, side, gap, half=0.9, reach=0.9):
    """Oval chart of a tube's core where it meets the other: the spread of |w along t| in the slab
    |position along t - centre| < half, within `reach` of its axis and on its own side of the mid-plane between the
    tubes (side = +1 when the other tube lies at +z from this one, -1 when at -z), over the part above 0.3 of that peak, in the plane across t.
    Returns (axis ratio, angle of the long axis against the z axis in degrees, peak)."""
    P = np.array([box.X, box.Y, box.Z]) - np.array(centre)[:, None, None, None]
    P = (P + np.pi) % TWO_PI - np.pi
    t = np.array(t)
    along = (P * t[:, None, None, None]).sum(0)
    wt = (w * t[:, None, None, None]).sum(0)
    e2 = np.array([0.0, 0.0, 1.0])
    e1 = np.cross(e2, t)
    e1 /= np.linalg.norm(e1)
    u1 = (P * e1[:, None, None, None]).sum(0)
    u2 = (P * e2[:, None, None, None]).sum(0)
    # its own core only: within `reach` of its own axis, on its own side of the mid-plane between the tubes
    sel = (np.abs(along) < half) & (wt > 0) & (u1 ** 2 + u2 ** 2 < reach ** 2) & (side * u2 < gap / 2)
    a = np.where(sel, wt, 0.0)
    a = np.where(a > 0.3 * a.max(), a, 0.0)
    W = a.sum()
    m1, m2 = (a * u1).sum() / W, (a * u2).sum() / W
    S = np.array([[(a * (u1 - m1) ** 2).sum(), (a * (u1 - m1) * (u2 - m2)).sum()],
                  [(a * (u1 - m1) * (u2 - m2)).sum(), (a * (u2 - m2) ** 2).sum()]]) / W
    ev, V = np.linalg.eigh(S)
    v = V[:, 1]
    ang = np.degrees(np.arctan2(abs(v[0]), abs(v[1])))   # 0 = long axis along z (toward the other tube)
    return float(np.sqrt(ev[1] / ev[0])), float(ang), float(a.max())


def run(name, n=48, nu=0.005, T=8.0, dt=0.02, every=25, G=1.0, s=0.4, gap=1.2):
    box = Box3(n, nu)
    t1, t2, bend = CASES[name]
    c = np.array([np.pi, np.pi, np.pi])
    p1, p2 = c - [0, 0, gap / 2], c + [0, 0, gap / 2]
    b1 = (bend, (0, 0, 1)) if bend else None
    b2 = (bend, (0, 0, -1)) if bend else None
    w = tube(box, p1, t1, G, s, b1) + tube(box, p2, t2, G, s, b2)
    wh = box.project(box.fft(w)) * box.mask
    dV = (TWO_PI / n) ** 3
    out, snaps = [], []
    steps = int(round(T / dt))
    for i in range(steps + 1):
        if i % every == 0:
            w = box.ifft(wh)
            r1 = cross_section(box, w, p1, t1, +1, gap)     # tube 2 lies above tube 1
            r2 = cross_section(box, w, p2, t2, -1, gap)
            ens = float(0.5 * (w ** 2).sum() * dV)
            rec = dict(t=i * dt, ens=ens, tube1=r1, tube2=r2)
            if name == "antiparallel":
                k = n // 2           # the plane x = pi, through the crests of the bend
                half = w[0, k, :, : n // 2]     # z < pi: tube 1's half of the plane
                rec["circ_x"] = float(half[half > 0].sum() * (TWO_PI / n) ** 2)
                far = w[0, 0, :, : n // 2]      # the plane x = 0, where the bend holds the tubes farthest apart
                rec["circ_x0"] = float(far[far > 0].sum() * (TWO_PI / n) ** 2)
            out.append(rec)
            if i in (0, steps // 2, steps):
                snaps.append(np.sqrt((w ** 2).sum(0)).astype(np.float16))
        if i < steps:
            wh = box.step(wh, dt)
    return out, np.array(snaps)


def _one(name):
    out, snaps = run(name)
    return name, out, snaps


if __name__ == "__main__":
    from multiprocessing import Pool
    res, npz = {}, {}
    with Pool(min(4, len(CASES))) as pool:
        for name, out, snaps in pool.imap(_one, list(CASES)):
            res[name] = out
            npz[name] = snaps
            print(name, "flattest", round(max(max(r["tube1"][0], r["tube2"][0]) for r in out), 2))
    with open("tubes3d_results.json", "w") as f:
        json.dump(res, f, indent=0)
    np.savez_compressed("tubes3d.npz", **npz)
