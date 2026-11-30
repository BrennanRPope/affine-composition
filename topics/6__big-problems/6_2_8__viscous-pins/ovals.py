"""Round 2 helpers for 6.2.8: charts that deform, not just turn.

A chart here is an affine map of the plane, written with complex numbers as
    y = m x + n conj(x) + b.
The law's elements are the slice n = 0 (y = m x + b, a turn and a scale). The conjugate slope n is what stretches
a circle into an ellipse (its Beltrami coefficient is mu = n / conj(m), axis ratio (|m| + |n|) / (|m| - |n|)).

Steps of the deformation ladder used on the page (called steps, not rungs, since rung is the
hyperoperation ladder's word; see NAMING-COLLISIONS.md):
    step 0  round Lamb-Oseen chart (pin, circulation, core)            -> vpins.pin_model
    step 1  elliptical Gaussian chart (pin, circulation, 2x2 spread)    -> oval_model
    step M  the cell's own vorticity kept to angular modes |m| <= M     -> mode_model
            about its pin (radial profile free, so M = 0 is the exact round profile, M = 2 adds ovals,
            M = 3 triangles, M = 4 squares and pinches, ...)
"""
import numpy as np
from vpins import TWO_PI, wrap


# ---------- the affine chart as y = m x + n conj(x) + b ----------

def mn_of_matrix(A):
    """Real 2x2 matrix [[a, b], [c, d]] -> (m, n) with A x = m x + n conj(x)."""
    a, b, c, d = A[0, 0], A[0, 1], A[1, 0], A[1, 1]
    return complex(a + d, c - b) / 2, complex(a - d, c + b) / 2


def matrix_of_mn(m, n):
    return np.array([[m.real + n.real, n.imag - m.imag], [m.imag + n.imag, m.real - n.real]])


def axis_ratio(Sigma):
    ev = np.linalg.eigvalsh(Sigma)
    return float(np.sqrt(ev[1] / ev[0]))


def major_angle(Sigma):
    ev, V = np.linalg.eigh(Sigma)
    v = V[:, 1]
    return float(np.arctan2(v[1], v[0]) % np.pi)


# ---------- measuring oval charts in a vorticity field ----------

def cells(box, w, sign, frac=0.25, reach=2):
    """Voronoi cells of one sign, as in vpins.find_pins, but with peaks above frac of the largest |w| of either
    sign (so a field of one sign doesn't turn its faint ripples of the other sign into charts).
    Returns (seed, cell-array) pairs."""
    a = np.where(sign * w > 0, sign * w, 0.0)
    peak = np.abs(w).max()
    if peak <= 0:
        return []
    nb = [np.roll(np.roll(a, i, 0), j, 1) for i in range(-reach, reach + 1) for j in range(-reach, reach + 1)
          if (i, j) != (0, 0)]
    is_max = (a >= np.max(nb, axis=0)) & (a > frac * peak)
    iy, ix = np.nonzero(is_max)
    Z = box.X + 1j * box.Y
    seeds = box.X[iy, ix] + 1j * box.Y[iy, ix]
    if len(seeds) == 0:
        return []
    owner = np.argmin(np.array([np.abs(wrap(Z - c)) for c in seeds]), axis=0)
    return [(c, np.where(owner == j, a, 0.0)) for j, c in enumerate(seeds)]


def oval_of_cell(box, seed, cell, sign, level=0.2):
    """One oval chart from a cell: pin (centre over the part above `level` x peak), circulation G (cell sum),
    and 2x2 spread Sigma. The shape of Sigma comes from the second moments of the part above `level` x peak
    (exact in shape for an elliptical Gaussian: its level sets are ellipses of the same shape); its size from
    the peak, sqrt(det Sigma) = G / (2 pi peak) (exact for an elliptical Gaussian; round Lamb-Oseen has
    Sigma = s^2/2 I)."""
    dA = (TWO_PI / box.n) ** 2
    Z = box.X + 1j * box.Y
    G = cell.sum() * dA
    top = cell.max()
    core = np.where(cell > level * top, cell, 0.0)
    dz = wrap(Z - seed)
    c = seed + (core * dz).sum() / core.sum()
    d = wrap(Z - c)
    x, y = d.real, d.imag
    M = np.array([[(core * x * x).sum(), (core * x * y).sum()], [(core * x * y).sum(), (core * y * y).sum()]])
    M = M / np.sqrt(np.linalg.det(M))
    Sigma = M * G / (2 * np.pi * top)
    c = complex(c.real % TWO_PI, c.imag % TWO_PI)
    return dict(c=c, G=sign * G, Sigma=Sigma)


def ovals(box, w, frac=0.25):
    out = []
    for sign in (+1, -1):
        out += [oval_of_cell(box, s, cell, sign) for s, cell in cells(box, w, sign, frac)]
    return out


def oval_blob(box, c, G, Sigma):
    """Elliptical Gaussian vorticity, G / (2 pi sqrt(det S)) exp(-d.S^-1.d / 2), nearest periodic image."""
    d = wrap(box.X + 1j * box.Y - c)
    x, y = d.real, d.imag
    Si = np.linalg.inv(Sigma)
    q = Si[0, 0] * x * x + 2 * Si[0, 1] * x * y + Si[1, 1] * y * y
    return G / (2 * np.pi * np.sqrt(np.linalg.det(Sigma))) * np.exp(-q / 2)


def oval_model(box, ovs):
    return sum(oval_blob(box, o["c"], o["G"], o["Sigma"]) for o in ovs)


def round_model(box, ovs):
    """Step 0 with the same pins: round Gaussians of the same circulation and the same det Sigma."""
    out = 0
    for o in ovs:
        r = np.sqrt(np.linalg.det(o["Sigma"]))
        out = out + oval_blob(box, o["c"], o["G"], r * np.eye(2))
    return out


def mode_model(box, w, modes, ring=2, frac=0.25):
    """Steps 2 and up: each cell's own vorticity kept to the angular Fourier modes in `modes` (0 = round,
    2 = oval, 1 = shift, 3 = triangle, 4 = square/pinch, ...) about its pin, with a free amplitude in every
    ring `ring` grid steps wide, linear across the ring (so modes = [0] keeps the measured round profile, modes = [0, 2] is a stack of
    ovals, one per ring). Least squares in each ring. Returns (model, parameters per chart on average)."""
    out = np.zeros_like(w)
    dr = ring * TWO_PI / box.n
    Z = box.X + 1j * box.Y
    npar, ncharts = 0, 0
    for sign in (+1, -1):
        for seed, cell in cells(box, w, sign, frac):
            o = oval_of_cell(box, seed, cell, sign)
            d = wrap(Z - o["c"])
            r, th = np.abs(d), np.angle(d)
            sel = cell > 0
            rb = np.floor(r[sel] / dr).astype(int)
            vals, ths = cell[sel], th[sel]
            ncharts += 1
            npar += 3   # pin and circulation
            def basis(t):
                cols = []
                for m_ in modes:
                    cols += [np.ones_like(t)] if m_ == 0 else [np.cos(m_ * t), np.sin(m_ * t)]
                return np.array(cols).T
            Aall = basis(ths)
            rr = r[sel]
            rec = np.zeros_like(vals)
            for b in np.unique(rb):
                k = rb == b
                x = rr[k] - rr[k].mean()
                A = np.hstack([Aall[k], Aall[k] * x[:, None]])   # each amplitude linear across the ring
                q = max(1, min(Aall.shape[1], A.shape[0] // 4))   # as many modes as the ring can fit, twice over
                if q > 1 and q % 2 == 0:
                    q -= 1                                        # keep cos and sin of a mode together
                cols = list(range(q)) + [Aall.shape[1] + c for c in range(q)]
                coef, *_ = np.linalg.lstsq(A[:, cols], vals[k], rcond=None)
                rec[k] = A[:, cols] @ coef
                npar += len(cols)
            part = np.zeros_like(w)
            part[sel] = rec
            out += sign * part
    return out, npar / max(ncharts, 1)


# ---------- reading each chart's deformation off its neighbours (moment model) ----------

def oseen_velocity(z, c, G, s):
    d = z - c
    r2 = np.abs(d) ** 2
    return G / (2 * np.pi) * (1 - np.exp(-r2 / s ** 2)) * 1j * d / r2


def gradient_at(z, others, h=1e-4):
    """Velocity gradient (2x2) at z of the round charts `others` = [(c, G, s)], by central differences."""
    def vel(p):
        return sum(oseen_velocity(p, c, G, s) for c, G, s in others)
    ux = (vel(z + h) - vel(z - h)) / (2 * h)
    uy = (vel(z + 1j * h) - vel(z - 1j * h)) / (2 * h)
    return np.array([[ux.real, uy.real], [ux.imag, uy.imag]])


def self_gradient(Sigma, G):
    """Velocity gradient inside a uniform elliptical patch with the same second moments as Sigma (Kirchhoff,
    Kida): in its principal frame, with semi-axes A (along x), B, u = (-w A/(A+B) y, w B/(A+B) x), w = G/(pi A B)
    (Lamb, Hydrodynamics, art. 159; checked against the spectral solver in checks2.py)."""
    ev, V = np.linalg.eigh(Sigma)
    B, A = 2 * np.sqrt(ev[0]), 2 * np.sqrt(ev[1])   # patch: second moment per axis = semi-axis^2 / 4
    w = G / (np.pi * A * B)
    # principal frame: x along the major axis (column 1 of V), y along the minor (column 0)
    R = np.column_stack([V[:, 1], V[:, 0]])
    Lp = np.array([[0.0, -w * A / (A + B)], [w * B / (A + B), 0.0]])
    return R @ Lp @ R.T


def moment_step(Sigma, G, Lext, nu, dt):
    """One step of Sigma' = L Sigma + Sigma L^T + 2 nu I, L = self + neighbours (RK2)."""
    def f(S):
        L = self_gradient(S, G) + Lext
        return L @ S + S @ L.T + 2 * nu * np.eye(2)
    k1 = f(Sigma)
    return Sigma + dt * f(Sigma + dt / 2 * k1)


J = np.array([[0.0, -1.0], [1.0, 0.0]])


def steady_oval(G, area, Lext, Omega):
    """The uniform elliptical patch (Moore-Saffman, Kida) that stays put in the frame turning at Omega with the
    neighbours: Sigma with sqrt(det Sigma) = area and (L - Omega J) Sigma + Sigma (L - Omega J)^T = 0,
    L = self + neighbours. Returns (axis ratio, major-axis angle) or None if there is no steady oval."""
    from scipy.optimize import fsolve

    def Sig(p):
        lam, th = np.exp(p[0]), p[1]
        R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
        return area * R @ np.diag([lam, 1 / lam]) @ R.T

    def F(p):
        S = Sig(p)
        L = self_gradient(S, G) + Lext - Omega * J
        M = L @ S + S @ L.T
        return [M[0, 0] - M[1, 1], M[0, 1]] / np.abs(S).max()

    best = None
    for th0 in np.linspace(0, np.pi, 8, endpoint=False):
        p, info, ok, _ = fsolve(F, [0.05, th0], full_output=True)
        if ok == 1 and np.max(np.abs(F(p))) < 1e-9:
            lam = np.exp(abs(p[0]))
            th = (p[1] + (0 if p[0] > 0 else np.pi / 2)) % np.pi
            if best is None or lam < best[0]:
                best = (float(lam), float(th))
    return best


def track(prev, ovs):
    """Order ovs to follow prev (nearest pin of the same sign)."""
    out = []
    left = list(ovs)
    for p in prev:
        cand = [o for o in left if np.sign(o["G"]) == np.sign(p["G"])] or left
        o = min(cand, key=lambda o: abs(wrap(o["c"] - p["c"])))
        out.append(o)
        left.remove(o)
    return out
