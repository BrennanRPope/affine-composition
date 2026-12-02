"""Three straight strands of the two-coil crowd, run along three directions of a cubic grid of cells.
Fields constant along the strands reduce the 3D grid exactly to a flat grid of columns:
 axis (001): square grid, 2 link kinds;  face diagonal (110): rectangular, 3;  body diagonal (111): triangular, 3.
Energy is per unit length of strand, so the three directions compare directly."""
import numpy as np, json, sys, time
h = 0.5; LAMS = np.array([8.0, 0.25])[:, None, None]
s3, s2 = np.sqrt(3), np.sqrt(2)
def lattice(kind):
    if kind == "001":
        b1, b2, links, ell = np.array([h, 0]), np.array([0, h]), [(1, 0), (0, 1)], h
        plaq = [(0, 1)]
    elif kind == "111":
        a = h * np.sqrt(2 / 3)
        b1, b2, links, ell = a * np.array([1, 0]), a * np.array([0.5, s3 / 2]), [(1, 0), (-1, 1), (0, -1)], h * s3
        plaq = [(0, 1), (1, 2), (2, 0)]
    elif kind == "110":
        b1, b2, links, ell = np.array([h / s2, 0]), np.array([0, h]), [(1, 0), (-1, 0), (0, 1)], h * s2
        plaq = [(0, 1), (1, 2), (2, 0)]
    return b1, b2, links, plaq, ell

class Grid:
    def __init__(s, kind, R=15.0):
        s.kind = kind
        s.b1, s.b2, s.links, s.plaq, ell = lattice(kind)
        s.cK, s.cB, s.cP = 0.5 * h / ell, 0.5 / (h * ell), h ** 3 / ell
        M = np.array([s.b1, s.b2]).T
        # index box big enough to hold a disk of radius R + 3
        n = int(np.ceil((R + 4) / min(abs(np.linalg.det(M)) / np.linalg.norm(s.b1), abs(np.linalg.det(M)) / np.linalg.norm(s.b2)))) + 2
        s.N = 2 * n + 1
        I, J = np.mgrid[-n:n + 1, -n:n + 1]
        s.X = I * s.b1[0] + J * s.b2[0]; s.Y = I * s.b1[1] + J * s.b2[1]
        s.free = np.hypot(s.X, s.Y) < R
        s.meas = np.hypot(s.X, s.Y) < R + 1.5
        s.vec = [o[0] * s.b1 + o[1] * s.b2 for o in s.links]
    def sh(s, f, o, sign=1):  # value at s + sign*o
        return np.roll(f, (-sign * o[0], -sign * o[1]), axis=(-2, -1))
    def theta(s, ph, m, n):
        om = s.links[m]
        return ph[m] + s.sh(ph[n], om) - s.sh(ph[m], s.links[n]) - ph[n]
    def ansatz(s, cores):
        psi = np.ones((2, s.N, s.N), complex); ph = np.zeros((len(s.links), s.N, s.N))
        for (n1, n2), (px, py) in cores:
            x, y = s.X - px, s.Y - py; r = np.hypot(x, y); th = np.arctan2(y, x)
            for a, nn in enumerate((n1, n2)): psi[a] *= np.tanh(r) ** abs(nn) * np.exp(1j * nn * th)
            f = (n1 + n2) / 2
            for m, v in enumerate(s.vec):
                xm, ym = x + v[0] / 2, y + v[1] / 2; r2 = xm ** 2 + ym ** 2 + 1e-12
                ph[m] += f * (-ym * v[0] + xm * v[1]) / r2 * (1 - np.exp(-r2))
        return psi, ph
    def energy_terms(s, psi, ph):
        e = np.zeros((s.N, s.N))
        for m, o in enumerate(s.links):
            e += s.cK * (abs(s.sh(psi, o) * np.exp(-1j * ph[m]) - psi) ** 2).sum(0)
        for m, n in s.plaq: e += s.cB * s.theta(ph, m, n) ** 2
        e += s.cP * (LAMS / 8 * (abs(psi) ** 2 - 1) ** 2).sum(0)
        return e
    def energy(s, psi, ph): return float(s.energy_terms(psi, ph)[s.meas].sum())
    def relax(s, psi, ph, steps, lr=0.1):
        psi, ph = psi.copy(), ph.copy(); k = 0.5 / s.cK
        fr = s.free[None]
        for t in range(steps):
            g = np.zeros_like(psi); gp = np.zeros_like(ph)
            for m, o in enumerate(s.links):
                U = np.exp(-1j * ph[m])[None]
                d = s.sh(psi, o) * U - psi                     # link term at its start s
                g += -d + s.sh(np.conj(U) * d, o, -1)          # dE/dpsi* / cK
                gp[m] += -2 * np.imag(s.sh(psi, o) * U * np.conj(psi)).sum(0) * s.cK
            g = s.cK * g + s.cP * LAMS / 4 * (abs(psi) ** 2 - 1) * psi
            for m, n in s.plaq:
                th = 2 * s.cB * s.theta(ph, m, n)
                gp[m] += th; gp[n] -= th
                gp[n] += s.sh(th, s.links[m], -1)      # ph[n] at s+om enters with +
                gp[m] -= s.sh(th, s.links[n], -1)      # ph[m] at s+on enters with -
            psi = np.where(fr, psi - lr * k * 2 * g, psi)
            ph = np.where(s.free[None], ph - lr * k * h * h * gp, ph)
        return psi, ph
    def cores(s, w, count):
        """the `count` deepest separated minima of |w|, refined by a weighted centroid"""
        m = abs(w).copy(); m[~s.free] = 9; out = []
        for _ in range(count):
            i, j = np.unravel_index(np.argmin(m), m.shape)
            x0, y0 = s.X[i, j], s.Y[i, j]
            near = np.hypot(s.X - x0, s.Y - y0) < 0.8
            wt = np.clip(1 - abs(w) ** 2, 0, None) ** 4 * near
            out.append((float((wt * s.X).sum() / wt.sum()), float((wt * s.Y).sum() / wt.sum())))
            m[np.hypot(s.X - x0, s.Y - y0) < 1.5] = 9
        return out

D = 1.8
def run(kind, phi_deg, steps, G=None):
    G = G or Grid(kind); p = np.radians(phi_deg)
    cores = [((1, 1), (D * np.cos(p), D * np.sin(p))), ((0, 1), (0.0, 0.0)), ((1, 1), (-D * np.cos(p), -D * np.sin(p)))]
    psi, ph = G.ansatz(cores)
    psi, ph = G.relax(psi, ph, steps)
    full = G.cores(psi[0], 2); odd = G.cores(psi[1], 3)
    ang = float(np.degrees(np.arctan2(full[0][1] - full[1][1], full[0][0] - full[1][0])) % 180)
    mid = ((full[0][0] + full[1][0]) / 2, (full[0][1] + full[1][1]) / 2)
    return dict(kind=kind, start=phi_deg, energy=G.energy(psi, ph), angle=ang, full=full,
                sep=float(np.hypot(full[0][0] - full[1][0], full[0][1] - full[1][1])), mid=mid), G, psi, ph

if __name__ == "__main__":  # quick angle scan: python3 grain.py KIND STEPS ANGLES
    kind, steps = sys.argv[1], int(sys.argv[2]); angs = [float(a) for a in sys.argv[3].split(",")]
    G = Grid(kind); out = []
    for a in angs:
        t = time.time(); r, *_ = run(kind, a, steps, G); r["secs"] = round(time.time() - t, 1); out.append(r)
        print(json.dumps({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items() if k in ("kind", "start", "energy", "angle", "sep", "secs")}), flush=True)
    json.dump(out, open(f"grain_{kind}_{steps}.json", "w"))
