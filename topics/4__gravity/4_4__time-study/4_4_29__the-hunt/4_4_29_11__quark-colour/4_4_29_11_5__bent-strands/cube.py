"""Full 3D grid for the three-coil crowd of 4.4.29.11.4: three equal coils (lam = 1), one shared link turn (charge 1),
cell h = 0.5, periodic along z, frozen rim at radius R across x and y. A strand's path is given slice by slice
(its x, y at each z). Strands are pinned by holes: the wound coil is kept at zero on the cells within one cell of the
path, so the winding can't leave (a vortex can't cross a hole without the phase round the hole changing).
Energy per site: h sum_a,mu |psi_a(x+mu) - U psi_a(x)|^2 + h^3 sum_a (lam/8)(|psi_a|^2 - 1)^2 + (1/h) sum (1 - cos plaq)."""
import numpy as np
h, LAM = 0.5, 1.0

class Box:
    def __init__(s, R, Lz):
        s.R = R; s.N = int(2 * R / h) + 9; s.Nz = int(round(Lz / h))
        c = (s.N - 1) / 2; x = (np.arange(s.N) - c) * h
        s.X, s.Y = np.meshgrid(x, x, indexing="ij"); s.Z = np.arange(s.Nz) * h
        r = np.hypot(s.X, s.Y)
        s.free = np.broadcast_to((r < R)[:, :, None], (s.N, s.N, s.Nz))
        s.meas = np.broadcast_to((r < R + 1.5)[:, :, None], (s.N, s.N, s.Nz))

    def ansatz(s, strands, wind=True):
        """strands: list of (windings (n1, n2, n3), path) with path(z) -> (x, y). Returns psi, theta, holes.
        wind=False makes the same holes with no winding (the reference that the holes' own cost is taken from)."""
        psi = np.ones((3, s.N, s.N, s.Nz), complex); th = np.zeros((3, s.N, s.N, s.Nz)); holes = np.zeros(psi.shape, bool)
        for ns, path in strands:
            P = np.array([path(z) for z in s.Z])                    # (Nz, 2)
            dx = s.X[:, :, None] - P[None, None, :, 0]; dy = s.Y[:, :, None] - P[None, None, :, 1]
            rr = np.hypot(dx, dy); ang = np.arctan2(dy, dx)
            for a, n in enumerate(ns):
                if n:
                    holes[a] |= rr < 0.6
                    if wind: psi[a] *= np.tanh(rr) ** abs(n) * np.exp(1j * n * ang)
            f = sum(ns) / 3 if wind else 0.0
            for mu in (0, 1):                                       # shared link turn takes the average winding
                e = np.zeros(2); e[mu] = h
                xm, ym = dx + e[0] / 2, dy + e[1] / 2; r2 = xm ** 2 + ym ** 2 + 1e-12
                th[mu] += f * (-ym * e[0] + xm * e[1]) / r2 * (1 - np.exp(-r2))
        psi[holes] = 0
        return psi, th, holes

    def parts(s, psi, th, grad=False):
        U = np.exp(1j * th); e = 0.0; gp = np.zeros_like(psi); gt = np.zeros_like(th)
        dens = np.zeros(psi.shape[1:])
        for mu in range(3):
            w = np.roll(psi, -1, axis=mu + 1); v = U[mu] * psi; d = w - v
            dens += h * np.sum(abs(d) ** 2, axis=0)
            if grad:
                gp += h * np.roll(d, 1, axis=mu + 1) - h * np.conj(U[mu]) * d
                gt[mu] += 2 * h * np.sum(np.imag(np.conj(w) * v), axis=0)
        m2 = abs(psi) ** 2
        dens += h ** 3 * LAM / 8 * np.sum((m2 - 1) ** 2, axis=0)
        if grad: gp += h ** 3 * LAM / 4 * (m2 - 1) * psi
        for mu in range(3):
            for nu in range(mu + 1, 3):
                p = th[mu] + np.roll(th[nu], -1, axis=mu) - np.roll(th[mu], -1, axis=nu) - th[nu]
                dens += (1 - np.cos(p)) / h
                if grad:
                    sn = np.sin(p) / h
                    gt[mu] += sn; gt[nu] += np.roll(sn, 1, axis=mu); gt[mu] -= np.roll(sn, 1, axis=nu); gt[nu] -= sn
        return float(np.sum(dens[s.meas])), gp, gt

    def energy(s, psi, th):
        return s.parts(psi, th)[0]

    def relax(s, psi, th, holes, steps, lr=0.5):
        psi, th = psi.copy(), th.copy(); fr = s.free[None]
        for _ in range(steps):
            _, gp, gt = s.parts(psi, th, True)
            psi -= lr / (12 * h + 0.5) * gp * fr; th -= lr / (6 * h + 4 / h) * gt * fr
            psi[holes] = 0
        return psi, th

def run(R, Lz, strands, steps=1500, wind=True):
    B = Box(R, Lz); psi, th, holes = B.ansatz(strands, wind)
    psi, th = B.relax(psi, th, holes, steps)
    return B.energy(psi, th), (B, psi, th)

def separation(xs, R=12, steps=4000):
    """cost per unit length of a straight red strand held x from a straight green + blue pair (box length one cell
    pair, so this is the flat case), minus its holes-only reference, relative to x = 0"""
    on = lambda z: (0.0, 0.0); out = []
    for x in xs:
        st = [((1, 0, 0), lambda z, x=x: (x, 0.0)), ((0, 1, 1), on)]
        out.append(run(R, 1.0, st, steps)[0] - run(R, 1.0, st, steps // 3, False)[0])
    return [v - out[0] for v in out] if xs[0] == 0 else out

def predicted(d, xs, S, Lp=6.0, ramp=3.0):
    """the flat separation cost summed along the bulge: the plateau at d plus the two ramps, by arc length"""
    z = np.linspace(0, ramp, 3001); t = z / ramp; x = d * (3 * t ** 2 - 2 * t ** 3); ds = np.sqrt(1 + np.gradient(x, z) ** 2)
    trap = lambda f: float(np.sum((f[1:] + f[:-1]) / 2 * np.diff(z)))
    return Lp * float(np.interp(d, xs, S)) + 2 * trap(np.interp(x, xs, S) * ds), 2 * (trap(ds) - ramp)

def bulge(d, Lp=6.0, ramp=3.0, Lz=24.0):
    """path: on the axis, out to x = d over a ramp, along at d for Lp, back over a ramp (centred in z)"""
    z0 = (Lz - Lp) / 2 - ramp
    def path(z):
        t = np.clip((z - z0) / ramp, 0, 1) - np.clip((z - z0 - ramp - Lp) / ramp, 0, 1)
        return (d * (3 * t ** 2 - 2 * t ** 3), 0.0)                # smooth ramp
    return path
