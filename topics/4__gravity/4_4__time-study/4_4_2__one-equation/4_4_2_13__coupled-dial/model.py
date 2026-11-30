"""DRAFT. Coupled dial: the law's exponential dial V = V0 exp(-lam phi) trading energy with dark matter
(Amendola 2000): rho_c' + 3H rho_c = -beta rho_c phi',  phi'' + 3H phi' + dV/dphi = beta rho_c.
Dark-matter particle mass goes as exp(-beta phi). Baryons and radiation uncoupled. Units: 8 pi G = 1, H0 = 1.
Data and CMB distance priors as ../4_4_2_10__cmb-test/fits.py."""
import sys, os, math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "4_4_2_10__cmb-test"))
import fits as F
q = F.q
NI = math.log(1e-7)

def solve(Oc, Ob, Or, lam, beta, lnC, lnV):
    C, V0 = math.exp(lnC), math.exp(lnV)
    def rhs(N, y):
        phi, dphi = y; a = math.exp(N)
        rr, rb, rc, V = 3 * Or * a ** -4, 3 * Ob * a ** -3, C * a ** -3 * math.exp(-beta * phi), V0 * math.exp(-lam * phi)
        H2 = (rr + rb + rc + V) / (3 - dphi ** 2 / 2)
        dlnH = -(rb + rc + 4 / 3 * rr + H2 * dphi ** 2) / (2 * H2)
        return [dphi, -(3 + dlnH) * dphi - (-lam * V - beta * rc) / H2]
    s = solve_ivp(rhs, (NI, 0.0), [0.0, 0.0], method="LSODA", rtol=1e-8, atol=1e-11, dense_output=True)
    return s, C, V0

def make(Om, Ob, Or, lam, beta):
    """Shoot (C, V0) so that today H = H0 and Omega_c = Om - Ob. Returns Efun(a), extras."""
    Oc = Om - Ob
    def miss(p):
        s, C, V0 = solve(Oc, Ob, Or, lam, beta, *p)
        phi, dphi = s.y[:, -1]
        rc, V = C * math.exp(-beta * phi), V0 * math.exp(-lam * phi)
        H2 = (3 * Or + 3 * Ob + rc + V) / (3 - dphi ** 2 / 2)
        return [math.log(H2), math.log(rc / 3 / Oc)]
    p0 = [math.log(3 * Oc), math.log(3 * (1 - Om - Or))]
    p, info, ier, msg = fsolve(miss, p0, full_output=True, xtol=1e-10)
    if ier != 1 or max(abs(v) for v in miss(p)) > 1e-6: raise RuntimeError("shoot failed")
    s, C, V0 = solve(Oc, Ob, Or, lam, beta, *p)
    def E(a):
        a = np.atleast_1d(a).astype(float); N = np.log(np.clip(a, math.exp(NI), 1))
        phi, dphi = s.sol(N)
        rr, rb = 3 * Or * a ** -4, 3 * Ob * a ** -3
        rc, V = C * a ** -3 * np.exp(-beta * phi), V0 * np.exp(-lam * phi)
        return np.sqrt((rr + rb + rc + V) / (3 - dphi ** 2 / 2))
    E.sol, E.C, E.V0, E.lam, E.beta = s, C, V0, lam, beta
    def w(a):
        a = np.atleast_1d(a).astype(float); N = np.log(a); phi, dphi = s.sol(N)
        H2 = E(a) ** 2; K = H2 * dphi ** 2 / 2; V = V0 * np.exp(-lam * phi)
        return (K - V) / (K + V)
    E.w = w
    E.mass = lambda a: np.exp(-beta * s.sol(np.log(np.atleast_1d(a)))[0])   # dark-matter particle mass, relative to start
    return E

def total(v, ob_fixed=None):
    Om, h, ob, lam, beta = v
    if not (0.15 < Om < 0.5 and 0.5 < h < 0.9 and 0.018 < ob < 0.027 and 0 <= lam < 2 and 0 <= beta < 0.5): return 1e9, None
    om = Om * h * h; Or = F.Omr(Om, om); Ob = ob / h ** 2
    try:
        E = make(Om, Ob, Or, lam, beta)
    except Exception:
        return 1e9, None
    sn, bao = F.lowz(E)
    R, lA, zs = F.cmb_obs(E, Om, om, ob)
    cm = F.chi_cmb(R, lA, ob)
    t = sn + bao + cm
    return t, dict(sn=sn, bao=bao, cmb=cm, R=R, lA=lA, Om=Om, h=h, ob=ob, lam=lam, beta=beta, total=t)
