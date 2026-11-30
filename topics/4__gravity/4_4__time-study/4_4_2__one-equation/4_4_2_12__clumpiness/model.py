"""DRAFT. Could clumping matter drive the rolling dial?  Timing and size.
Clumping: Press-Schechter collapsed fraction with an Eisenstein-Hu (1998, no-wiggle) power spectrum,
sigma8 0.81, n_s 0.965, h 0.68, Om 0.31, linear growth from the Lambda-CDM growth equation.
Dial: ../../../../5__fields/5_5_2__dial-potential/quintessence.py history, at the CMB-included best slope (0.545, Om 0.313)
and the earlier slope (0.818, Om 0.318)."""
import sys, os, math
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import erfc
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "5__fields", "5_5_2__dial-potential"))
import quintessence as q

Om, h, ob, ns, s8 = 0.31, 0.68, 0.0224, 0.965, 0.81
C_KMS = 299792.458
RHO_C0 = 2.775e11 * h * h            # critical density today, Msun / Mpc^3

def T_eh(k):                          # k in 1/Mpc, EH98 no-wiggle
    om, fb = Om * h * h, ob / (Om * h * h)
    s = 44.5 * math.log(9.83 / om) / math.sqrt(1 + 10 * (ob) ** 0.75)
    aG = 1 - 0.328 * math.log(431 * om) * fb + 0.38 * math.log(22.3 * om) * fb ** 2
    G = Om * h * (aG + (1 - aG) / (1 + (0.43 * k * s) ** 4))
    qq = k / h * (2.7255 / 2.7) ** 2 / G
    L0 = np.log(2 * math.e + 1.8 * qq); C0 = 14.2 + 731 / (1 + 62.5 * qq)
    return L0 / (L0 + C0 * qq * qq)

def sigma_R(R, norm=1.0):
    f = lambda lk: (math.exp(lk) ** (3 + ns)) * T_eh(math.exp(lk)) ** 2 * \
        (3 * (math.sin(math.exp(lk) * R) - math.exp(lk) * R * math.cos(math.exp(lk) * R)) / (math.exp(lk) * R) ** 3) ** 2
    return math.sqrt(norm * quad(f, math.log(1e-5), math.log(1e3), limit=400)[0] / (2 * math.pi ** 2))
NORM = (s8 / sigma_R(8 / h)) ** 2
def sigma_M(M):                       # M in Msun
    R = (3 * M / (4 * math.pi * Om * RHO_C0)) ** (1 / 3)
    return sigma_R(R, NORM)

def growth(z):                        # normalised D(0) = 1, Lambda-CDM
    def rhs(N, y):
        a = math.exp(N); E2 = Om / a ** 3 + 1 - Om; Oma = Om / a ** 3 / E2
        dlnE = -1.5 * Oma
        return [y[1], -(2 + dlnE) * y[1] + 1.5 * Oma * y[0]]
    N0 = math.log(1e-3)
    s = solve_ivp(rhs, (N0, 0), [1e-3, 1e-3], dense_output=True, rtol=1e-9, atol=1e-12)
    Dz = s.sol(-np.log1p(np.atleast_1d(z)))[0]; return Dz / s.sol(0.0)[0]

DC = 1.686
def fcoll(z, Mmin):
    return float(erfc(DC / (math.sqrt(2) * sigma_M(Mmin) * growth(z)[0])))

def binding_fraction(z, Mlo=1e8, Mhi=1e16, n=120):
    """Kinetic energy of virialised halos per unit matter rest energy: integral of (V_c/c)^2 over the
    Press-Schechter mass fraction, with V_c^2 = G M / R_200 at redshift z."""
    D = float(growth(z)[0]); Ms = np.logspace(math.log10(Mlo), math.log10(Mhi), n)
    sig = np.array([sigma_M(M) for M in Ms]) * D
    nu = DC / sig
    dfd = np.gradient(-erfc(nu / math.sqrt(2)), np.log(Ms))   # mass fraction per ln M (positive)
    E2 = Om * (1 + z) ** 3 + 1 - Om
    rho_c = RHO_C0 * E2
    R200 = (3 * Ms / (4 * math.pi * 200 * rho_c)) ** (1 / 3)
    Gn = 4.30091e-9                                           # Mpc (km/s)^2 / Msun
    Vc2 = Gn * Ms / R200
    return float(np.trapezoid(dfd * Vc2 / C_KMS ** 2, np.log(Ms)))

def dial_rho(Om_d, lam):
    E, w = q.history(Om_d, "exp", lam)
    z = q.ZG; rho = (E ** 2 - Om_d * (1 + z) ** 3) / (1 - Om_d)
    return z, rho, w
