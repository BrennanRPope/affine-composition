"""6.2.9.1.1: the arrow-from-drops rule in 3D turbulence. A small pseudo-spectral 3D Euler/Navier-Stokes solver
(velocity form, rotational nonlinearity, 2/3 dealiasing, RK4), a 3D orthogonal wavelet split (Daubechies-4,
Farge-Schneider style threshold on the vorticity vector's modulus), spectral cuts, a smooth shrink, and a 3D
version of Stam's graphics solver (semi-Lagrangian trilinear advection plus projection). numpy only."""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from grain import _fwd1, _inv1

TWO_PI = 2 * np.pi


class Box3:
    def __init__(self, n, nu=0.0):
        self.n, self.nu = n, nu
        k = np.fft.fftfreq(n, 1.0 / n)
        kr = np.fft.rfftfreq(n, 1.0 / n)
        self.KX, self.KY, self.KZ = np.meshgrid(k, k, kr, indexing="ij")
        self.K2 = self.KX ** 2 + self.KY ** 2 + self.KZ ** 2
        self.K2i = np.where(self.K2 == 0, 0, 1 / np.where(self.K2 == 0, 1, self.K2))
        km = n // 3
        self.mask = (np.abs(self.KX) < km) & (np.abs(self.KY) < km) & (np.abs(self.KZ) < km)
        self.s = (n, n, n)

    def f(self, a):
        return np.fft.rfftn(a)

    def b(self, a):
        return np.fft.irfftn(a, s=self.s)

    def proj(self, uh):
        kd = (self.KX * uh[0] + self.KY * uh[1] + self.KZ * uh[2]) * self.K2i
        return np.array([uh[0] - self.KX * kd, uh[1] - self.KY * kd, uh[2] - self.KZ * kd])

    def curl_h(self, uh):
        return 1j * np.array([self.KY * uh[2] - self.KZ * uh[1], self.KZ * uh[0] - self.KX * uh[2],
                              self.KX * uh[1] - self.KY * uh[0]])

    def uncurl_h(self, wh):
        """Velocity whose curl is the (solenoidal part of the) vorticity: u = i k x w / k^2."""
        return 1j * np.array([self.KY * wh[2] - self.KZ * wh[1], self.KZ * wh[0] - self.KX * wh[2],
                              self.KX * wh[1] - self.KY * wh[0]]) * self.K2i

    def rhs(self, uh):
        u = np.array([self.b(x) for x in uh])
        w = np.array([self.b(x) for x in self.curl_h(uh)])
        c = np.array([u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]])
        return self.proj(np.array([self.f(x) for x in c])) * self.mask

    def step(self, uh, dt):
        e = np.exp(-self.nu * self.K2 * dt / 2)
        k1 = self.rhs(uh)
        k2 = self.rhs(e * (uh + dt / 2 * k1))
        k3 = self.rhs(e * uh + dt / 2 * k2)
        k4 = self.rhs(e * e * uh + dt * e * k3)
        return e * e * uh + dt / 6 * (e * e * k1 + 2 * e * (k2 + k3) + k4)

    def run(self, u, t, dt):
        uh = np.array([self.f(x) for x in u]) * self.mask
        for _ in range(int(round(t / dt))):
            uh = self.step(uh, dt)
        return np.array([self.b(x) for x in uh])

    def vort(self, u):
        return np.array([self.b(x) for x in self.curl_h(np.array([self.f(x) for x in u]))])

    def from_vort(self, w):
        return np.array([self.b(x) for x in self.uncurl_h(np.array([self.f(x) for x in w])) * self.mask])


def rel(a, b):
    return float(np.sqrt(np.sum((a - b) ** 2) / np.sum(b ** 2)))


def start(n, k0=3, seed=1, spin=3.0, nu=0.01, dt=0.02):
    """3D decaying turbulence: random solenoidal velocity peaked at k0, run with viscosity until vortex tubes
    form, then rescaled to rms velocity 1 per component."""
    rng = np.random.default_rng(seed)
    box = Box3(n, nu)
    K = np.sqrt(box.K2)
    amp = np.where(K > 0, K ** 2 * np.exp(-(K / k0) ** 2), 0) / np.maximum(K, 1) ** 1
    uh = np.array([amp * np.exp(2j * np.pi * rng.random(K.shape)) for _ in range(3)])
    uh = box.proj(uh) * box.mask
    u = np.array([box.b(x) for x in uh])
    u /= np.sqrt(np.mean(u ** 2))
    u = box.run(u, spin, dt)
    return u / np.sqrt(np.mean(u ** 2))


# ---------- 3D wavelets ----------

def wavedec3(f, levels):
    out, a = [], f
    for _ in range(levels):
        parts = [a]
        for ax in range(3):
            parts = [p for q in parts for p in _fwd1(q, ax)]
        a = parts[0]
        out.append(tuple(parts[1:]))
    return [a] + out[::-1]


def waverec3(c):
    a = c[0]
    for det in c[1:]:
        parts = [a] + list(det)
        for ax in (2, 1, 0):
            parts = [_inv1(parts[i], parts[i + 1], ax) for i in range(0, len(parts), 2)]
        a = parts[0]
    return a


def _modulus_threshold(cs, iters=60):
    """Self-set threshold for a vector field: eps = sqrt(2 sigma^2 ln N) on the modulus of each coefficient
    triple, sigma^2 the per-component variance of the triples currently below eps, iterated to a fixed point."""
    mods = np.concatenate([np.sqrt(sum(c[j][i] ** 2 for c in cs)).ravel()
                           for j in range(1, len(cs[0])) for i in range(len(cs[0][j]))])
    N = mods.size + cs[0][0].size
    var = np.mean(mods ** 2) / 3
    for _ in range(iters):
        eps = np.sqrt(2 * var * np.log(N))
        new = np.mean(mods[mods <= eps] ** 2) / 3
        if abs(new - var) <= 1e-12 * var:
            break
        var = new
    return eps


LEVELS = 4


def vec_filter(weight):
    """Filter the vorticity vector: weight(modulus, eps) multiplies each detail triple; rebuild the velocity."""
    def f(box, u):
        w = box.vort(u)
        cs = [wavedec3(w[i], LEVELS) for i in range(3)]
        eps = _modulus_threshold(cs)
        for j in range(1, LEVELS + 1):
            for i in range(len(cs[0][j])):
                m = np.sqrt(sum(c[j][i] ** 2 for c in cs))
                wt = weight(m, eps)
                for c in cs:
                    c[j] = c[j][:i] + (c[j][i] * wt,) + c[j][i + 1:]
        wf = np.array([waverec3(c) for c in cs])
        return box.from_vort(wf)
    return f


def coherent_hard(lam):
    return vec_filter(lambda m, eps: (m >= lam * eps).astype(float))


def coherent_soft(lam):
    return vec_filter(lambda m, eps: m * m / (m * m + (lam * eps) ** 2 + 1e-300))


def spectral_cut(kc):
    def f(box, u):
        keep = (np.abs(box.KX) < kc) & (np.abs(box.KY) < kc) & (np.abs(box.KZ) < kc)
        return np.array([box.b(box.f(x) * keep) for x in u])
    return f


def drop(box, u, uf):
    w, wf = box.vort(u), box.vort(uf)
    return float(np.sqrt(np.sum((w - wf) ** 2) / np.sum(w ** 2)))


def run_with(box, u0, setting, T, every, dt):
    u = u0.copy()
    drops = []
    for sign in (1, -1):
        if sign < 0:
            u = -u
        for _ in range(int(round(T / every))):
            u = box.run(u, every, dt)
            if setting is not None:
                uf = setting(box, u)
                drops.append(drop(box, u, uf))
                u = uf
    w0 = box.vort(u0)
    return dict(back=rel(box.vort(-u), w0), drops=drops)


# ---------- Stam in 3D ----------

def trilinear(f, x, y, z, n):
    """Periodic trilinear read of f (indexed [ix, iy, iz]) at fractional cell positions."""
    i0, j0, k0 = np.floor(x).astype(int), np.floor(y).astype(int), np.floor(z).astype(int)
    a, b, c = x - i0, y - j0, z - k0
    out = 0
    for di, wa in ((0, 1 - a), (1, a)):
        for dj, wb in ((0, 1 - b), (1, b)):
            for dk, wc in ((0, 1 - c), (1, c)):
                out = out + wa * wb * wc * f[(i0 + di) % n, (j0 + dj) % n, (k0 + dk) % n]
    return out


def stam_step(box, u, dt):
    n = box.n
    h = TWO_PI / n
    I, J, K = np.meshgrid(np.arange(n), np.arange(n), np.arange(n), indexing="ij")
    x, y, z = I - dt * u[0] / h, J - dt * u[1] / h, K - dt * u[2] / h
    ua = np.array([trilinear(u[i], x, y, z, n) for i in range(3)])
    uh = box.proj(np.array([box.f(q) for q in ua]))
    return np.array([box.b(q) for q in uh])


def stam_with(box, u0, T, every, dt_e):
    h = TWO_PI / box.n
    dt_s = 0.5 * h
    m = int(round(every / dt_s))
    u = u0.copy()
    drops = []
    for sign in (1, -1):
        if sign < 0:
            u = -u
        for _ in range(int(round(T / every))):
            ue = box.run(u, every, dt_e)
            for _ in range(m):
                u = stam_step(box, u, every / m)
            drops.append(drop(box, ue, u))
    return dict(back=rel(box.vort(-u), box.vort(u0)), drops=drops)


def growth(box, u0, T, dt, taus, size=1e-6, seed=7):
    """Growth of a small random error put in when the reversed run has tau left before it is home."""
    rng = np.random.default_rng(seed)
    uT = -box.run(u0, T, dt)
    out = []
    for tau in taus:
        um = box.run(uT, T - tau, dt) if tau < T else uT
        dh = box.proj(np.array([box.f(rng.standard_normal(u0.shape[1:])) for _ in range(3)])) * box.mask
        d = np.array([box.b(x) for x in dh])
        d *= size * np.sqrt(np.sum(um ** 2) / np.sum(d ** 2))
        a, b = box.run(um, tau, dt), box.run(um + d, tau, dt)
        out.append(float(np.sqrt(np.sum((b - a) ** 2) / np.sum(d ** 2))))
    return out
