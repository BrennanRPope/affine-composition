"""6.2.9 The granularity dial: Navier-Stokes and the graphics fluid (Stam's stable fluids) as one system.

Two solvers on a periodic box:
  * the graphics fluid, Stam (1999) "Stable Fluids": add force, advect by tracing back along the flow and
    reading the old field there by linear interpolation (semi-Lagrangian), diffuse implicitly, project out
    the divergence. Stam solves the implicit steps by Gauss-Seidel; here the same linear systems are solved
    exactly by FFT (what Gauss-Seidel converges to), so the only coarse thing left is the grid h.
  * the reference: pseudo-spectral Navier-Stokes (2D, vorticity form) and the exact Cole-Hopf solution of
    Burgers' equation (1D Navier-Stokes without pressure).
The dial is the grid spacing h, read in the law's letters as k* = -1/(2 nu_eff(h)).
"""
import numpy as np

TWO_PI = 2 * np.pi


# ---------------------------------------------------------------- 1D: Burgers -----------------------------------

def interp1(f, x, h):
    """Periodic linear interpolation of grid values f (spacing h) at points x: (1 - a) f_j + a f_{j+1}."""
    n = f.size
    s = x / h
    j = np.floor(s).astype(int)
    a = s - j
    return (1 - a) * f[j % n] + a * f[(j + 1) % n]


def stam_burgers(u0, nu, t, dt, trace=1):
    """Stam's two steps on u_t + u u_x = nu u_xx: semi-Lagrangian advection, then implicit diffusion with the
    grid's own 3-point Laplacian (solved exactly by FFT). trace = 1 is Stam's one-step backtrace
    x_d = x - dt u(x); trace > 1 iterates x_d = x - dt u(x_d) that many times (Burgers' characteristics are
    straight, so the iteration converges on the true foot of the characteristic)."""
    n = u0.size
    h = TWO_PI / n
    x = np.arange(n) * h
    lam = (2 - 2 * np.cos(np.fft.fftfreq(n, 1.0 / n) * h)) / h ** 2   # eigenvalues of -(3-point Laplacian)
    u = u0.copy()
    for _ in range(int(round(t / dt))):
        xd = x - dt * u
        for _ in range(trace - 1):
            xd = x - dt * interp1(u, xd, h)
        u = interp1(u, xd, h)
        u = np.real(np.fft.ifft(np.fft.fft(u) / (1 + nu * dt * lam)))
    return u


def colehopf_burgers(u0_func, nu, t, x, m=4096):
    """Exact Burgers solution at points x through the lens (page 5.3.2): theta = e^{k* psi} with k* = -1/(2 nu)
    solves heat flow, and u = (ln theta)_x / k*. Written as Hopf's integral with a log-sum-exp so that no
    exponential under- or overflows at any nu: u(x) = <(x - y)/t> under the weight
    exp(k* psi0(y) - (x - y)^2 / (4 nu t)), summed over y and its periodic images."""
    y = np.arange(m) * TWO_PI / m
    ky = np.fft.fftfreq(m, 1.0 / m)
    k0 = ky.copy(); k0[0] = 1
    psi0 = np.real(np.fft.ifft(np.where(ky == 0, 0, np.fft.fft(u0_func(y)) / (1j * k0))))
    kstar = -1 / (2 * nu)
    out = np.empty(len(x))
    for i, xi in enumerate(np.atleast_1d(x)):
        d = (xi - y)[None, :] + TWO_PI * np.arange(-1, 2)[:, None]
        e = kstar * psi0[None, :] - d ** 2 / (4 * nu * t)
        w = np.exp(e - e.max())
        out[i] = np.sum(w * d) / np.sum(w) / t
    return out


def fit_nu(u_coarse, u0_func, t, lo, hi, iters=40):
    """The viscosity nu_eff whose exact Burgers solution is closest (L2) to the coarse run: the graphics run read
    as true Navier-Stokes at another setting of the dial."""
    n = u_coarse.size
    def err(nu):
        uc = colehopf_burgers(u0_func, nu, t, np.arange(n) * TWO_PI / n)
        return np.sqrt(np.mean((uc - u_coarse) ** 2))
    g = (np.sqrt(5) - 1) / 2
    a, b = np.log(lo), np.log(hi)
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = err(np.exp(c)), err(np.exp(d))
    for _ in range(iters):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a); fc = err(np.exp(c))
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a); fd = err(np.exp(d))
    nu = np.exp((a + b) / 2)
    return nu, err(nu)


# ---------------------------------------------------------------- 2D: the graphics fluid ------------------------

class Stam2D:
    """Stam's stable fluids on an n x n periodic grid, velocities on the grid points (Stam 1999, 2003)."""

    def __init__(self, n, nu):
        self.n, self.nu = n, nu
        self.h = TWO_PI / n
        g = np.arange(n) * self.h
        self.X, self.Y = np.meshgrid(g, g, indexing="xy")        # arrays indexed [iy, ix]
        k = np.fft.fftfreq(n, 1.0 / n)
        KX, KY = np.meshgrid(k, k, indexing="xy")
        h = self.h
        self.lap = ((2 - 2 * np.cos(KX * h)) + (2 - 2 * np.cos(KY * h))) / h ** 2   # -(5-point Laplacian)
        self.DX = 1j * np.sin(KX * h) / h                         # central difference, as Stam's project()
        self.DY = 1j * np.sin(KY * h) / h

    def interp(self, f, x, y):
        """Bilinear interpolation, periodic."""
        n, h = self.n, self.h
        sx, sy = x / h, y / h
        i, j = np.floor(sx).astype(int), np.floor(sy).astype(int)
        a, b = sx - i, sy - j
        i0, i1, j0, j1 = i % n, (i + 1) % n, j % n, (j + 1) % n
        return ((1 - a) * (1 - b) * f[j0, i0] + a * (1 - b) * f[j0, i1]
                + (1 - a) * b * f[j1, i0] + a * b * f[j1, i1])

    def step(self, u, v, dt):
        # advect: trace back from each grid point, read the old velocity there
        xb, yb = self.X - dt * u, self.Y - dt * v
        u, v = self.interp(u, xb, yb), self.interp(v, xb, yb)
        # diffuse: implicit, the grid's own Laplacian
        if self.nu > 0:
            f = 1 / (1 + self.nu * dt * self.lap)
            u = np.real(np.fft.ifft2(np.fft.fft2(u) * f))
            v = np.real(np.fft.ifft2(np.fft.fft2(v) * f))
        return self.projected(u, v)

    def projected(self, u, v):
        """Remove the part of (u, v) that is a central-difference gradient, so its central-difference divergence is
        zero (to round-off). Stam does this with Gauss-Seidel; FFT gives the converged answer."""
        uh, vh = np.fft.fft2(u), np.fft.fft2(v)
        div = self.DX * uh + self.DY * vh
        d2 = self.DX * self.DX + self.DY * self.DY                 # (DX^2 + DY^2) = discrete div of grad
        safe = np.abs(d2) > 1e-12
        p = np.where(safe, div / np.where(safe, d2, 1), 0)
        uh, vh = uh - self.DX * p, vh - self.DY * p
        return np.real(np.fft.ifft2(uh)), np.real(np.fft.ifft2(vh))

    def vorticity(self, u, v):
        return np.real(np.fft.ifft2(self.DX * np.fft.fft2(v) - self.DY * np.fft.fft2(u)))

    def divergence(self, u, v):
        return np.real(np.fft.ifft2(self.DX * np.fft.fft2(u) + self.DY * np.fft.fft2(v)))


# ---------------------------------------------------------------- 2D: measuring a run --------------------------

def shear_layer(X, Y, delta=np.pi / 15, eps=0.05):
    """The doubly periodic shear layer (Bell, Colella and Glaz 1989; Brown and Minion 1995): two sheets of spin
    that roll up into vortices, the births this page watches."""
    u = np.where(Y <= np.pi, np.tanh((Y - np.pi / 2) / delta), np.tanh((3 * np.pi / 2 - Y) / delta))
    v = eps * np.sin(X)
    return u, v


def energy(u, v, h):
    return 0.5 * np.sum(u * u + v * v) * h * h


def enstrophy(w, h):
    return np.sum(w * w) * h * h


def spectral_vorticity_box(n, nu):
    """The reference: pseudo-spectral Navier-Stokes in vorticity form, from page 6.2.8 (vpins.Box)."""
    import os, sys
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, os.path.join(here, "..", "6_2_8__viscous-pins"))
    from vpins import Box
    return Box(n, nu)


def coarse_grain(w, n):
    """Spectral sharp cut of a fine field down to an n x n grid (keeps |k| < n/2 in each direction)."""
    m = w.shape[0]
    wh = np.fft.fft2(w)
    k = np.fft.fftfreq(m, 1.0 / m)
    keep = np.abs(k) < n // 2
    sub = wh[np.ix_(keep, keep)] * (n / m) ** 2
    # rebuild in fftfreq order of size n
    kn = np.fft.fftfreq(n, 1.0 / n)
    out = np.zeros((n, n), complex)
    idx = {int(v): i for i, v in enumerate(kn)}
    ks = k[keep].astype(int)
    rows = [idx[v] for v in ks]
    out[np.ix_(rows, rows)] = sub
    return np.real(np.fft.ifft2(out))


# ---------------------------------------------------------------- the birth event ------------------------------

def velocity_gradient(s, u, v):
    """Grid velocity gradient (central differences, as the solver sees it): ux, uy, vx, vy."""
    U, V = np.fft.fft2(u), np.fft.fft2(v)
    d = lambda F, D: np.real(np.fft.ifft2(D * F))
    return d(U, s.DX), d(U, s.DY), d(V, s.DX), d(V, s.DY)


def turn_share(ux, uy, vx, vy):
    """det of the velocity gradient, (omega^2 - strain^2)/4 for an incompressible flow. Positive: the local
    one-step map y = m x + b (m = I + dt grad u) has complex slopes, a turn about a pin of its own (a chart).
    Negative: two real slopes, a saddle, no pin. Its sign is the Okubo-Weiss criterion (Okubo 1970, Weiss 1991)."""
    return ux * vy - uy * vx


def charts(w, det, h, floor=0.02):
    """Count charts: connected patches (periodic, 4-neighbour) where det > 0 and the spin has one sign, keeping
    patches whose circulation is above floor x the total |circulation|. Returns [(circulation, area)]."""
    n = w.shape[0]
    total = np.sum(np.abs(w)) * h * h
    mask = det > 0
    label = -np.ones(w.shape, int)
    out = []
    sgn = np.sign(w)
    for iy, ix in zip(*np.nonzero(mask)):
        if label[iy, ix] >= 0:
            continue
        lab = len(out)
        stack = [(iy, ix)]
        label[iy, ix] = lab
        cells = []
        sg = sgn[iy, ix]
        while stack:
            y, x = stack.pop()
            cells.append((y, x))
            for dy, dx in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                yy, xx = (y + dy) % n, (x + dx) % n
                if mask[yy, xx] and label[yy, xx] < 0 and sgn[yy, xx] == sg:
                    label[yy, xx] = lab
                    stack.append((yy, xx))
        cy, cx = np.array(cells).T
        G = np.sum(w[cy, cx]) * h * h
        out.append((G, len(cells) * h * h))
    return [c for c in out if abs(c[0]) > floor * total]


def confinement(s, u, v, eps):
    """Vorticity confinement (Fedkiw, Stam and Jensen 2001), the graphics fix for spin the grid smears out:
    a push eps h (N x omega) toward each vortex core, N = grad|omega| / |grad|omega||. Returned as a velocity
    increment per unit time."""
    w = s.vorticity(u, v)
    a = np.abs(w)
    A = np.fft.fft2(a)
    nx, ny = np.real(np.fft.ifft2(s.DX * A)), np.real(np.fft.ifft2(s.DY * A))
    norm = np.hypot(nx, ny) + 1e-12
    nx, ny = nx / norm, ny / norm
    # N x (omega z) = (ny omega, -nx omega)
    return eps * s.h * ny * w, -eps * s.h * nx * w


# ---------------------------------------------------------------- the dial as wavelet scale --------------------
# Farge and Schneider's coherent vortex extraction (Farge, Schneider and Kevlahan 1999; Farge, Pellegrino and
# Schneider 2001; Farge and Schneider 2001 for the simulation): take an orthogonal wavelet transform of the
# vorticity, keep the coefficients above a threshold that the field sets itself (Donoho and Johnstone's
# universal threshold, iterated as in Azzalini, Farge and Schneider 2005), and the kept part is the coherent
# vortices; the rest is incoherent, close to Gaussian noise. Here: periodic Daubechies-4 wavelets in numpy.

_S3 = np.sqrt(3.0)
_LO = np.array([1 + _S3, 3 + _S3, 3 - _S3, 1 - _S3]) / (4 * np.sqrt(2.0))
_HI = np.array([_LO[3], -_LO[2], _LO[1], -_LO[0]])


def _fwd1(a, axis):
    a = np.moveaxis(a, axis, -1)
    n = a.shape[-1]
    idx = (np.arange(0, n, 2)[:, None] + np.arange(4)[None, :]) % n
    blk = a[..., idx]
    lo, hi = blk @ _LO, blk @ _HI
    return np.moveaxis(lo, -1, axis), np.moveaxis(hi, -1, axis)


def _inv1(lo, hi, axis):
    lo, hi = np.moveaxis(lo, axis, -1), np.moveaxis(hi, axis, -1)
    m = lo.shape[-1]
    n = 2 * m
    out = np.zeros(lo.shape[:-1] + (n,))
    idx = (np.arange(0, n, 2)[:, None] + np.arange(4)[None, :]) % n
    for t in range(4):
        np.add.at(out, (..., idx[:, t]), lo * _LO[t] + hi * _HI[t])
    return np.moveaxis(out, -1, axis)


def wavedec2(f, levels):
    """Orthogonal 2D wavelet transform: [coarse, (details at the coarsest level), ..., (details at the finest)].
    Each detail level is a triple (horizontal, vertical, diagonal); level j has grain 2^j cells."""
    out = []
    a = f
    for _ in range(levels):
        L, H = _fwd1(a, 1)
        LL, LH = _fwd1(L, 0)
        HL, HH = _fwd1(H, 0)
        out.append((LH, HL, HH))
        a = LL
    return [a] + out[::-1]


def waverec2(c):
    a = c[0]
    for (LH, HL, HH) in c[1:]:
        L = _inv1(a, LH, 0)
        H = _inv1(HL, HH, 0)
        a = _inv1(L, H, 1)
    return a


def farge_threshold(c, iters=50):
    """The threshold the field sets itself: eps = sqrt(2 sigma^2 ln N), with sigma^2 the variance of the
    coefficients currently below eps, iterated from sigma^2 = variance of all detail coefficients. Returns
    (eps, history); the history converges to a fixed point."""
    d = np.concatenate([x.ravel() for lev in c[1:] for x in lev])
    N = d.size + c[0].size
    var = np.mean(d ** 2)
    hist = []
    for _ in range(iters):
        eps = np.sqrt(2 * var * np.log(N))
        hist.append(eps)
        small = d[np.abs(d) <= eps]
        new = np.mean(small ** 2)
        if abs(new - var) <= 1e-12 * var:
            break
        var = new
    return eps, hist


def split(c, eps, keep_from=None):
    """Coherent part: every coefficient at or above eps, plus every coefficient at grain coarser than the dial
    (levels before keep_from, counted from the coarse end, are kept whole). Returns coherent coefficients."""
    out = [c[0]]
    for j, lev in enumerate(c[1:]):
        if keep_from is not None and j < keep_from:
            out.append(lev)
        else:
            out.append(tuple(np.where(np.abs(x) >= eps, x, 0.0) for x in lev))
    return out
