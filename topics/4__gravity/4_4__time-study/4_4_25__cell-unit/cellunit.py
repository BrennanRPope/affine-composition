"""One cell of the self-writing log as a unit: helpers for checks.py and figures.py (page 4.4.25).

The self-writing log of 4.4.20 writes each new value by the law and its undo:
    L(i, t+1) o_k L(i, t-1) = L(i-1, t) o_k L(i+1, t).
In lifts m = 1 + k*L the law is multiplication, so m(i,t+1) = m(i-1,t) m(i+1,t) / m(i,t-1),
and in psi = ln m it is the 1+1 grid wave equation at Courant number 1.
"""
import numpy as np

# ---------------------------------------------------------------- the law and the 1+1 log
def law(k, a, b):
    return a + b + k * a * b

def undo(k, c, b):
    """The x with law(k, x, b) = c (needs 1 + k*b != 0)."""
    return (c - b) / (1 + k * b)

def write_log_1d(k, row0, row1, steps):
    """Run the self-writing log on a ring of cells: L(t+1) = undo(L(i-1) o L(i+1), L(t-1))."""
    rows = [np.array(row0, float), np.array(row1, float)]
    for _ in range(steps - 1):
        prev, cur = rows[-2], rows[-1]
        rows.append(undo(k, law(k, np.roll(cur, 1), np.roll(cur, -1)), prev))
    return np.array(rows)

def dispersion_1d(kappa):
    """Frequency of a wave of wavenumber kappa (radians per cell) in the log: cos w = cos kappa."""
    return np.arccos(np.cos(kappa))

# ---------------------------------------------------------------- the cell as a patch of spacetime
def boost(t, x, eta):
    """A boost of rapidity eta (light speed 1 cell per tick)."""
    return t * np.cosh(eta) - x * np.sinh(eta), x * np.cosh(eta) - t * np.sinh(eta)

def null_coords(t, x):
    return t + x, t - x          # u, v; the interval is du*dv and the area is du*dv/2

def cell_shape(eta):
    """One cell is the diamond between events (t, x) = (-1, 0) and (1, 0); seen from a frame moving
    at rapidity eta. Returns (area, proper time tip to tip, time height, widest width at one time)."""
    # null sides in u and v: 2 each at rest, 2 e^eta and 2 e^-eta after the boost
    a, b = 2 * np.exp(eta), 2 * np.exp(-eta)
    area = a * b / 2
    tau = np.sqrt(a * b)
    height = (a + b) / 2
    width = min(a, b)
    return area, tau, height, width

def count_lattice_in_diamond(tau, eta):
    """Events of the log (cells (x, t) with x + t even) inside the causal diamond whose tips are
    the origin and the event at proper time tau along rapidity eta (closed on the lower tip only)."""
    U, V = tau * np.exp(eta), tau * np.exp(-eta)   # null extents of the diamond
    # lattice in null coords: u = t + x, v = t - x, both even integers when x + t even ... and
    # x + t even means u even; then v = u - 2x is even too
    us = np.arange(0, np.floor(U) + 1)
    vs = np.arange(0, np.floor(V) + 1)
    us = us[us % 2 == 0]
    vs = vs[vs % 2 == 0]
    return len(us) * len(vs)

def count_sprinkle_in_diamond(tau, eta, rng, density=0.5):
    """Poisson events at the same mean density (1/2 per cell-tick) in the same diamond."""
    area = tau * tau / 2
    return rng.poisson(density * area)

# ---------------------------------------------------------------- more space directions
def dispersion_nd(kvec):
    """The d-dimensional log at its stability edge: psi(t+1) + psi(t-1) = (1/d) * sum of neighbours.
    In lifts that is a d-th root of the composed neighbours (a geometric mean of their lifts).
    cos w = mean over axes of cos kappa_j."""
    kvec = np.atleast_2d(kvec)
    return np.arccos(np.mean(np.cos(kvec), axis=1))

def phase_speed(kmag, direction):
    direction = np.asarray(direction, float)
    direction = direction / np.linalg.norm(direction)
    return dispersion_nd(kmag * direction[None, :])[0] / kmag

def predicted_anisotropy(kmag, direction):
    """Second-order phase speed error relative to 1/sqrt(d): (|k|^4/d - sum k_j^4) / (24 |k|^2)."""
    direction = np.asarray(direction, float)
    n = direction / np.linalg.norm(direction)
    d = len(n)
    kv = kmag * n
    return (kmag ** 4 / d - np.sum(kv ** 4)) / (24 * kmag ** 2)

def point_source_2d(steps, size=None):
    """Integer form of the 2-D log from one disturbed cell: phi(t+1) = sum of 4 neighbours - 4 phi(t-1)
    (phi = 2^t psi). Returns the list of fields."""
    if size is None:
        size = 2 * steps + 5
    c = size // 2
    f0 = np.zeros((size, size), dtype=object)
    f1 = np.zeros((size, size), dtype=object)
    f1[c, c] = 1
    fields = [f0, f1]
    for _ in range(steps - 1):
        a, b = fields[-2], fields[-1]
        nb = np.roll(b, 1, 0) + np.roll(b, -1, 0) + np.roll(b, 1, 1) + np.roll(b, -1, 1)
        fields.append(nb - 4 * a)
    return fields, c

# ---------------------------------------------------------------- information and size
HBAR = 1.054571817e-34
G = 6.67430e-11
C = 299792458.0
L_P = np.sqrt(HBAR * G / C ** 3)
T_P = L_P / C
E_P_GEV = np.sqrt(HBAR * C ** 5 / G) / 1.602176634e-10

def free_values_ball(R, d, slices=1):
    """Independent values one value per cell gives in a ball of radius R cells in d space dimensions."""
    if d == 1:
        vol = 2 * R
    elif d == 2:
        vol = np.pi * R ** 2
    else:
        vol = 4 / 3 * np.pi * R ** 3
    return slices * vol

def black_hole_entropy(R, d):
    """Bekenstein-Hawking entropy (nats) of a horizon of radius R Planck lengths: area / 4."""
    if d == 2:
        return 2 * np.pi * R / 4        # BTZ: perimeter / 4G
    return 4 * np.pi * R ** 2 / 4

def sorkin_lambda(H0_km_s_Mpc=67.4, omega_lambda=0.685):
    """Everpresent Lambda: Lambda ~ 1/sqrt(V) in Planck units, V the past 4-volume ~ H0^-4.
    Returns (predicted ~ H0^2, observed 3*Omega_L*H0^2), both in Planck units (Lambda * l_P^2)."""
    H0 = H0_km_s_Mpc * 1000 / 3.0856775814913673e22     # per second
    H0_planck = H0 * T_P
    V = H0_planck ** -4
    return 1 / np.sqrt(V), 3 * omega_lambda * H0_planck ** 2
