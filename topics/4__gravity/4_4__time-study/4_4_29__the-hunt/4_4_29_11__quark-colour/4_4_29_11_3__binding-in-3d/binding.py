"""What holds a held quark together? Straight strands along a grid axis (the cheapest direction, 4.4.29.11.2), so the
3D grid reduces exactly to a flat square grid of columns and energies are per unit length of strand.
Strands are held at chosen cells: the coils a strand winds are kept at the starting values on its cell and the four
cells around it, and everything else relaxes. The hold can't stop a winding from slipping off just outside it (a quark
and antiquark held apart did that), so the windings are read back on a loop 1.5 beyond each strand, outside the hold
(strands closer than 3 are read together on one loop round the group)."""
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

def config(G, strands, steps, hold=True):
    """strands: list of ((n_stiff, n_stretchy), (x, y)); each held at its nearest cell"""
    cores, pins = [], []
    for (n1, n2), (x, y) in strands:
        ij, xy = cell(G, x, y); cores.append(((n1, n2), xy))
        for a, nn in enumerate((n1, n2)):
            if nn and hold: pins += [(a, (ij[0] + di, ij[1] + dj)) for di, dj in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1))]
    psi, ph = G.ansatz(cores)
    psi, ph = relax_pinned(G, psi, ph, pins, steps)
    gs = groups([c[1] for c in cores])
    return G.energy(psi, ph), [winds(G, psi, [c], r)[0] for c, r, _ in gs]

def groups(xy, near=3.0):
    """strands closer than `near` are read together: one loop round the group, 1.5 beyond its farthest strand
    (a loop round one strand that also went round a neighbour would count both). Returns (centre, radius, members)."""
    lab = list(range(len(xy)))
    for i in range(len(xy)):
        for j in range(i):
            if np.hypot(xy[i][0] - xy[j][0], xy[i][1] - xy[j][1]) < near:
                a, b = lab[i], lab[j]; lab = [b if l == a else l for l in lab]
    out = []
    for l in sorted(set(lab)):
        m = [i for i in range(len(xy)) if lab[i] == l]; c = tuple(np.mean([xy[i] for i in m], axis=0))
        out.append((c, 1.5 + max(np.hypot(xy[i][0] - c[0], xy[i][1] - c[1]) for i in m), m))
    return out

def winds(G, psi, centres, r=1.5):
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
