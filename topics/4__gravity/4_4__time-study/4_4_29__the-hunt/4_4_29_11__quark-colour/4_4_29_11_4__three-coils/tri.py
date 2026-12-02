"""Three equal coils sharing one link turn, straight strands along a grid axis (the cheapest direction, 4.4.29.11.2),
so the 3D grid reduces exactly to a flat square grid of columns and energies are per unit length of strand.
A strand is a winding triple (n1, n2, n3); a quark of colour a winds coil a once. config() can hold strands at their
cell and the eight around it (hold=True), but a hold can't keep a winding: it slips off just outside. So the page's runs
let strands go free (hold=False) and the box's frozen edge keeps each bunch's total winding, read on a loop near it."""
import numpy as np
import grain
from grain import Grid
LAM = 1.0                                   # one cost for all three coils (equal coils, so colours can swap)
grain.LAMS = np.full((3, 1, 1), LAM); LAMS = grain.LAMS
STEPS = 3000

def ansatz(G, strands):
    psi = np.ones((3, G.N, G.N), complex); ph = np.zeros((len(G.links), G.N, G.N))
    for ns, (px, py) in strands:
        x, y = G.X - px, G.Y - py; r = np.hypot(x, y); th = np.arctan2(y, x)
        for a, nn in enumerate(ns): psi[a] *= np.tanh(r) ** abs(nn) * np.exp(1j * nn * th)
        f = sum(ns) / 3                     # the shared link turn takes the coils' average winding
        for m, v in enumerate(G.vec):
            xm, ym = x + v[0] / 2, y + v[1] / 2; r2 = xm ** 2 + ym ** 2 + 1e-12
            ph[m] += f * (-ym * v[0] + xm * v[1]) / r2 * (1 - np.exp(-r2))
    return psi, ph

def relax_pinned(G, psi, ph, pins, steps, lr=0.1):
    psi, ph = psi.copy(), ph.copy(); k = 0.5 / G.cK; fr = G.free[None]
    hold = np.zeros(psi.shape, bool)
    for a, (i, j) in pins: hold[a, i, j] = True
    fix = psi.copy()
    for t in range(steps):
        g = np.zeros_like(psi); gp = np.zeros_like(ph)
        for m, o in enumerate(G.links):
            U = np.exp(-1j * ph[m])[None]
            d = G.sh(psi, o) * U - psi
            g += -d + G.sh(np.conj(U) * d, o, -1)
            gp[m] += -2 * np.imag(G.sh(psi, o) * U * np.conj(psi)).sum(0) * G.cK
        g = G.cK * g + G.cP * LAMS / 4 * (abs(psi) ** 2 - 1) * psi
        for m, n in G.plaq:
            th = 2 * G.cB * G.theta(ph, m, n)
            gp[m] += th; gp[n] -= th
            gp[n] += G.sh(th, G.links[m], -1); gp[m] -= G.sh(th, G.links[n], -1)
        psi = np.where(hold, fix, np.where(fr, psi - lr * k * 2 * g, psi))
        ph = np.where(G.free[None], ph - lr * k * grain.h ** 2 * gp, ph)
    return psi, ph

def cell(G, x, y):
    i, j = np.unravel_index(np.argmin(np.hypot(G.X - x, G.Y - y)), G.X.shape)
    return (int(i), int(j)), (float(G.X[i, j]), float(G.Y[i, j]))

def winds(G, psi, centres, r=0.75):
    out = []
    for x0, y0 in centres:
        t = np.linspace(0, 2 * np.pi, 64, endpoint=False); w = []
        idx = [np.unravel_index(np.argmin(np.hypot(G.X - x0 - r * np.cos(q), G.Y - y0 - r * np.sin(q))), G.X.shape) for q in t]
        for a in range(3):
            p = np.angle(np.array([psi[a][i] for i in idx])); w.append(int(round(np.sum(np.angle(np.exp(1j * np.diff(np.r_[p, p[0]])))) / (2 * np.pi))))
        out.append(tuple(w))
    return out

def config(R, strands, steps=None, hold=True, out=False):
    """strands: list of ((n1, n2, n3), (x, y)). Returns (energy per unit length, windings read back, flux).
    hold=False lets every strand move; the frozen edge still fixes the bunch's total winding."""
    G = Grid("001", R); cores, pins = [], []
    for ns, (x, y) in strands:
        ij, xy = cell(G, x, y); cores.append((ns, xy))
        for a, nn in enumerate(ns):
            if nn and hold: pins += [(a, (ij[0] + di, ij[1] + dj)) for di in (-1, 0, 1) for dj in (-1, 0, 1)]
    psi, ph = ansatz(G, cores)
    psi, ph = relax_pinned(G, psi, ph, pins, STEPS if steps is None else steps)
    flux = float(sum(G.theta(ph, m, n)[G.free].sum() for m, n in G.plaq) / (2 * np.pi))
    total = winds(G, psi, [(0.0, 0.0)], r=R - 2)[0]
    if out: return G, psi, ph
    return G.energy(psi, ph), total, flux

def zeros(G, psi, a, cut=0.35):
    """centres of the places where coil a nearly vanishes (inside the box)"""
    m = (abs(psi[a]) < cut) & G.free; pts = list(zip(G.X[m], G.Y[m])); out = []
    while pts:
        x0, y0 = pts[0]; grp = [p for p in pts if np.hypot(p[0] - x0, p[1] - y0) < 1.2]
        pts = [p for p in pts if p not in grp]; out.append((float(np.mean([p[0] for p in grp])), float(np.mean([p[1] for p in grp]))))
    return out

R_, G_, B_ = (1, 0, 0), (0, 1, 0), (0, 0, 1)
def bar(c): return tuple(-x for x in c)
def tri3(d):  # three strands at the corners of a triangle of side d
    return [(np.cos(a) * d / np.sqrt(3), np.sin(a) * d / np.sqrt(3)) for a in (np.pi / 2, np.pi / 2 + 2 * np.pi / 3, np.pi / 2 + 4 * np.pi / 3)]

if __name__ == "__main__":
    import time; t = time.time()
    print(config(10, [(R_, (0.0, 0.0))]), time.time() - t)
    print(config(10, list(zip((R_, G_, B_), tri3(2.0)))), time.time() - t)
