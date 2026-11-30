"""DRAFT. CMB test of the two law-based dark-energy rolls (horizon-sized dial, rolling dial) vs a cosmological constant.
Data: Planck 2018 distance priors (Chen, Huang & Wang 2019, arXiv:1808.05724, TT,TE,EE+lowE, base LCDM:
R, l_A, omega_b; n_s marginalised by dropping its row), plus Pantheon+ and DESI DR2 BAO exactly as in
../../../../5__fields/5_5_2__dial-potential/quintessence.py (SN: M and H0 marginalised; BAO: one free c/(H0 r_d)).
Approximations: radiation from z_eq = 2.5e4 omega_m (T/2.7)^-4 (photons + massless neutrinos), no neutrino mass;
the rolling field is frozen above z = 3 (it thaws from z = 10 and barely moves before z = 3).
Run: python3 -I fits.py
"""
import sys, os, math, json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "5__fields", "5_5_2__dial-potential"))
import quintessence as q

T27 = 2.7255 / 2.7
MU = np.array([1.7502, 301.471, 0.02236])
SIG = np.array([0.0046, 0.0895, 0.00015])
COR = np.array([[1.0, 0.46, -0.66], [0.46, 1.0, -0.33], [-0.66, -0.33, 1.0]])
CINV = np.linalg.inv(COR * np.outer(SIG, SIG))
ZG = q.ZG

def zstar(ob, om):   # Hu & Sugiyama 1996
    g1 = 0.0783 * ob ** -0.238 / (1 + 39.5 * ob ** 0.763)
    g2 = 0.560 / (1 + 21.1 * ob ** 1.81)
    return 1048 * (1 + 0.00124 * ob ** -0.738) * (1 + g1 * om ** g2)

def cmb_obs(Efun, Om, om, ob):
    """Efun(a) -> E. Returns (R, l_A, z*)."""
    zs = zstar(ob, om); a_s = 1 / (1 + zs)
    la = np.linspace(np.log(a_s), 0, 6000); a = np.exp(la)
    DM = np.trapezoid(1 / (a * Efun(a)), la)                       # integral da/(a^2 E) = integral dln a /(a E)
    lb = np.linspace(np.log(1e-9), np.log(a_s), 6000); b = np.exp(lb)
    cs = np.sqrt(3 * (1 + 31500 * ob * T27 ** -4 * b))
    rs = np.trapezoid(1 / (b * Efun(b) * cs), lb)
    return math.sqrt(Om) * DM, math.pi * DM / rs, zs

def chi_cmb(R, lA, ob):
    d = np.array([R, lA, ob]) - MU
    return float(d @ CINV @ d)

def Omr(Om, om):
    return Om / (1 + 2.5e4 * om * T27 ** -4)

# ---------- models: each returns Efun(a) valid at all a ----------
def E_lcdm(Om, Or):
    return lambda a: np.sqrt(Om * a ** -3 + Or * a ** -4 + 1 - Om - Or)

def E_hde(Om, Or, c):
    """Holographic dark energy (future event horizon) with radiation:
    dlnOmega/dlna = (1-Omega)(1 + 2 sqrt(Omega)/c) + Omega_r(a)."""
    def rhs(N, y):
        O = math.exp(y[0]); a = math.exp(N)
        orr = Or * a ** -4 * (1 - O) / (Om * a ** -3 + Or * a ** -4)
        return [(1 - O) * (1 + 2 * math.sqrt(O) / c) + orr]
    Nend = math.log(1e-9)
    s = solve_ivp(rhs, (0, Nend), [math.log(1 - Om - Or)], dense_output=True, rtol=1e-9, atol=1e-12)
    def E(a):
        a = np.atleast_1d(a); O = np.exp(s.sol(np.log(a))[0])
        return np.sqrt((Om * a ** -3 + Or * a ** -4) / (1 - O))
    E.w = lambda a: -1 / 3 - 2 * np.sqrt(np.exp(s.sol(np.log(a))[0])) / (3 * c)
    return E

_hist = {}
def E_roll(Om, Or, lam):
    key = (round(Om, 7), round(lam, 6))
    if key not in _hist:
        Eh, _ = q.history(Om, "exp", lam); _hist[key] = Eh
    Eh = _hist[key]
    rho = Eh ** 2 - Om * (1 + ZG) ** 3                       # field energy / critical today
    rho = rho * (1 - Om - Or) / (1 - Om)                    # make room for radiation today
    zz, rr = ZG, rho
    def E(a):
        a = np.atleast_1d(a); z = 1 / a - 1
        r = np.where(z <= zz[-1], np.interp(z, zz, rr), rr[-1])
        return np.sqrt(Om * a ** -3 + Or * a ** -4 + r)
    return E

def lowz(Efun):
    sn, bao = q.chi2s(Efun(1 / (1 + ZG)))
    return sn, bao

def total(model, v, use_cmb=True):
    Om, h, ob = v[:3]; extra = v[3:]
    if not (0.15 < Om < 0.5 and 0.5 < h < 0.9 and 0.018 < ob < 0.027): return 1e9, None
    om = Om * h * h; Or = Omr(Om, om)
    try:
        if model == "lcdm": E = E_lcdm(Om, Or)
        elif model == "hde": E = E_hde(Om, Or, extra[0])
        elif model == "roll": E = E_roll(Om, Or, extra[0])
    except Exception:
        return 1e9, None
    sn, bao = lowz(E)
    R, lA, zs = cmb_obs(E, Om, om, ob)
    cm = chi_cmb(R, lA, ob)
    t = sn + bao + (cm if use_cmb else 0)
    return t, dict(sn=sn, bao=bao, cmb=cm, R=R, lA=lA, zs=zs, Om=Om, h=h, ob=ob, extra=list(extra), total=t)

def best(model, x0s, fixed=None, use_cmb=True):
    """fixed: value of the model's extra parameter, or None to fit it."""
    def f(v):
        vv = list(v) + ([fixed] if fixed is not None else [])
        return total(model, vv, use_cmb)[0]
    rs = [minimize(f, x0, method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-4, "maxiter": 6000}) for x0 in x0s]
    r = min(rs, key=lambda r: r.fun)
    vv = list(r.x) + ([fixed] if fixed is not None else [])
    return total(model, vv, use_cmb)[1]

if __name__ == "__main__":
    out = {}
    base = [[0.31, 0.68, 0.0224], [0.29, 0.70, 0.0223]]
    out["lcdm"] = best("lcdm", [x + [] for x in base], fixed=0.0)
    out["hde_c1"] = best("hde", base, fixed=1.0)
    out["hde_free"] = best("hde", [x + [1.0] for x in base] + [x + [0.7] for x in base])
    out["roll_0818"] = best("roll", base, fixed=0.818)
    out["roll_free"] = best("roll", [x + [0.8] for x in base] + [x + [0.4] for x in base])
    for k, v in out.items():
        print(k, {kk: (round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in v.items()})
    json.dump(out, open(os.path.join(HERE, "fits.json"), "w"), indent=1)
