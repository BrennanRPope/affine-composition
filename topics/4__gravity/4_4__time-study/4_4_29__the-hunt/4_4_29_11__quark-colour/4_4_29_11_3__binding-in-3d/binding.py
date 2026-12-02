"""What holds a held quark together? Straight strands along a grid axis (the cheapest direction, 4.4.29.11.2), so the
3D grid reduces exactly to a flat square grid of columns and energies are per unit length of strand.
Strands are held at chosen cells: the coils a strand winds are kept at the starting values on its cell and the four
cells around it, so the strand can't slide off or unwind; everything else relaxes."""
import numpy as np, json, sys, time
import grain
from grain import Grid, LAMS

def relax_pinned(G, psi, ph, pins, steps, lr=0.1):
    """G.relax with each (coil, cell) in pins held at its starting value"""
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

def config(G, strands, steps):
    """strands: list of ((n_stiff, n_stretchy), (x, y)); each held at its nearest cell"""
    cores, pins = [], []
    for (n1, n2), (x, y) in strands:
        ij, xy = cell(G, x, y); cores.append(((n1, n2), xy))
        for a, nn in enumerate((n1, n2)):
            if nn: pins += [(a, (ij[0] + di, ij[1] + dj)) for di, dj in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1))]
    psi, ph = G.ansatz(cores)
    psi, ph = relax_pinned(G, psi, ph, pins, steps)
    return G.energy(psi, ph), winds(G, psi, [c[1] for c in cores])

def winds(G, psi, centres, r=0.75):
    """each coil's winding round a small loop about each strand, read from the relaxed field"""
    out = []
    for x0, y0 in centres:
        t = np.linspace(0, 2 * np.pi, 64, endpoint=False); w = []
        for a in range(2):
            idx = [np.unravel_index(np.argmin(np.hypot(G.X - x0 - r * np.cos(q), G.Y - y0 - r * np.sin(q))), G.X.shape) for q in t]
            p = np.angle(np.array([psi[a][i] for i in idx])); w.append(int(round(np.sum(np.angle(np.exp(1j * np.diff(np.r_[p, p[0]])))) / (2 * np.pi))))
        out.append(tuple(w))
    return out

STEPS = 3000
def lone(R, kind):  # one strand at the middle of a box of radius R
    return config(Grid("001", R), [(kind, (0.0, 0.0))], STEPS)
def pair(R, d, a, b):  # strand a at (-d/2, 0), strand b at (d/2, 0)
    return config(Grid("001", R), [(a, (-d / 2, 0.0)), (b, (d / 2, 0.0))], STEPS)
def quark(R, d, D=1.0):  # two full strands at (±D, 0), odd strand pulled out to (0, d)
    return config(Grid("001", R), [((1, 1), (-D, 0.0)), ((1, 1), (D, 0.0)), ((0, 1), (0.0, d))], STEPS)

if __name__ == "__main__":
    t = time.time()
    print(lone(10, (0, 1)), time.time() - t)
