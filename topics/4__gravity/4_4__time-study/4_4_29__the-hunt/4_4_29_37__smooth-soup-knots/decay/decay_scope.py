"""Decay as soup hits that sometimes tear a knot: a light scoping fit.
Rate = (hit rate nu) x (tear chance P).  For the tear chance we borrow Gamow's tunnelling shape (1928),
P = exp(-2G), with G the WKB integral through the Coulomb barrier of the daughter, outside a radius
R = r0 * (A_d^(1/3) + 4^(1/3)) fm.  Two numbers are fitted: nu (one hit rate for every nucleus) and r0.
Data: measured alpha-decay energies Q and half-lives of even-even nuclei, ground state to ground state,
from Table VII of arXiv:2004.00964 (read through a summary of the page; every value agrees with standard tables
as far as checked).  The data are raw measurements (masses and half-lives), not numbers inferred with a theory."""
import numpy as np, json

# Z, A, Q (MeV), half-life (s)
DATA = [
    (60, 144, 1.90322, 7.23e22), (62, 146, 2.52876, 2.15e15), (62, 148, 1.98678, 1.99e23),
    (64, 148, 3.27129, 2.24e9), (64, 150, 2.80746, 5.65e13), (78, 190, 3.26858, 2.05e19),
    (86, 222, 5.59039, 3.30e5), (88, 216, 9.52577, 1.82e-7), (88, 218, 8.546, 2.52e-5),
    (88, 222, 6.67793, 3.36e1), (88, 224, 5.78892, 3.14e5), (88, 226, 4.8707, 5.05e10),
    (90, 218, 9.84909, 1.17e-7), (90, 228, 5.52015, 6.04e7), (90, 230, 4.76985, 2.38e12),
    (90, 232, 4.0816, 4.42e17),
]
HBARC, E2, AMU = 197.327, 1.43996, 931.494   # MeV fm, MeV fm, MeV

def gamow(Z, A, Q, r0):
    Zd, Ad = Z - 2, A - 4
    mu = AMU*4*Ad/(Ad + 4)
    b = 2*Zd*E2/Q                     # outer turning point (fm)
    R = r0*(Ad**(1/3) + 4**(1/3))     # inner edge of the barrier (fm)
    x = R/b
    k = np.sqrt(2*mu*Q)/HBARC
    return k*b*(np.arccos(np.sqrt(x)) - np.sqrt(x*(1 - x)))

def fit(r0):
    lam = np.array([np.log(2)/t for (_, _, _, t) in DATA])
    P = np.array([np.exp(-2*gamow(Z, A, Q, r0)) for (Z, A, Q, _) in DATA])
    lognu = np.mean(np.log10(lam) - np.log10(P))
    res = np.log10(lam) - (lognu + np.log10(P))
    return lognu, res, P

best = min(np.linspace(0.9, 1.8, 181), key=lambda r: np.sum(fit(r)[1]**2))
lognu, res, P = fit(best)
logT = np.log10([t for *_, t in DATA])
out = dict(r0_fm=round(float(best), 3), log10_hit_rate_per_s=round(float(lognu), 2),
           rms_residual_decades=round(float(np.sqrt(np.mean(res**2))), 2),
           max_residual_decades=round(float(np.max(np.abs(res))), 2),
           span_half_life_decades=round(float(logT.max() - logT.min()), 1),
           span_tear_chance_decades=round(float(np.log10(P).max() - np.log10(P).min()), 1),
           log10_tear_chance_range=[round(float(np.log10(P).min()), 1), round(float(np.log10(P).max()), 1)])

# What the hit rate says about the soup, IF hits come from outside (unproven reading):
# nu = n * sigma * v, v <= c, sigma = geometric cross-section of the nucleus (R ~ 7.4 fm for A ~ 220)
c = 2.998e23  # fm/s
R = best*(218**(1/3) + 4**(1/3))
sigma = np.pi*R**2
n_min = 10**lognu/(sigma*c)          # per fm^3
out['outside_hits'] = dict(R_fm=round(float(R), 2), min_density_per_fm3=float(f"{n_min:.3g}"),
                           max_spacing_fm=round(float(n_min**(-1/3)), 1))
# The inside-rattle reading (standard): nu = v/(2R) with v from the alpha's kinetic energy inside
v = c*np.sqrt(2*5.0/3727.4)   # alpha with ~5 MeV, fm/s
out['inside_rattle_log10_per_s'] = round(float(np.log10(v/(2*R))), 2)
# Clocks as hbar / energy
HBAR_eVs = 6.582e-16
out['clocks'] = {
    'entanglement_birth_232as_energy_eV': round(HBAR_eVs/232e-18, 2),
    'hit_period_s': float(f"{10**-lognu:.3g}"),
    'hit_period_energy_MeV': round(HBAR_eVs*10**lognu/1e6, 3),
}
json.dump(out, open('decay_scope_results.json', 'w'), indent=1)
for k, v_ in out.items():
    print(k, v_)
np.savez('decay_scope_fit.npz', logT=logT, res=res, logP=np.log10(P), Q=[d[2] for d in DATA], Z=[d[0] for d in DATA],
         lognu=lognu)
