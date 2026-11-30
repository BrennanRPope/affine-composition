"""DRAFT checks: which values plugged into the one equation could be derived? (Nov 28, 2026)
Sort each into a unit choice (no theory can derive it), a pure number (derivable in principle), something that already follows
from what the model has, or a starting condition. CODATA 2018 values."""
import json, numpy as np
from scipy.optimize import minimize_scalar

R = {}; out = []
def report(name, ok, msg, **extra):
    R[name] = {"pass": bool(ok), "detail": msg, **extra}
    out.append(f"{name}: {'PASS' if ok else 'FAIL'}  {msg}")

hbar = 1.054571817e-34; c = 299792458.0; G = 6.67430e-11; e = 1.602176634e-19; eps0 = 8.8541878128e-12
me = 9.1093837015e-31; mp = 1.67262192369e-27
def pure(hb, cc, GG, ee2, me_, mp_):
    """pure numbers: fine structure, gravity's weakness, mass ratio (ee2 = e^2/(4 pi eps0) in the unit system)"""
    return np.array([ee2/(hb*cc), GG*mp_**2/(hb*cc), me_/mp_])
ee2 = e**2/(4*np.pi*eps0)
base = pure(hbar, c, G, ee2, me, mp)

# U1 change the units of length, time and mass: the sizes of hbar, c, G, m all change; the pure numbers don't
rng = np.random.default_rng(2)
ok1 = True; changed = 0
for _ in range(20):
    L, T, M = np.exp(rng.normal(0, 3, 3))          # one new metre = L old metres, etc.
    hb2 = hbar/(M*L**2/T); c2 = c/(L/T); G2 = G/(L**3/(M*T**2)); ee22 = ee2/(M*L**3/T**2)
    me2 = me/M; mp2 = mp/M
    changed += (abs(c2/c - 1) > 1e-3)
    ok1 &= np.allclose(pure(hb2, c2, G2, ee22, me2, mp2), base, rtol=1e-12)
report("U1", ok1 and changed == 20, f"20 random changes of units: hbar, c, G and the masses take new values every time, while "
       f"alpha = {base[0]:.9f} (1/{1/base[0]:.3f}), alpha_G = {base[1]:.3e} and m_e/m_p = {base[2]:.6e} never change. So the sizes of "
       "hbar, c, G and m are unit choices: no theory can derive them, only the pure numbers", pure=base.tolist())

# U2 in Planck units (hbar = c = G = 1) the one equation needs only pure numbers: the proton's helix turns m_p/m_Pl per Planck tick
mPl = np.sqrt(hbar*c/G); tP = np.sqrt(hbar*G/c**5)
turn_per_tick = mp*c**2*tP/hbar
ok2 = abs(turn_per_tick - mp/mPl) < 1e-30 and abs(turn_per_tick**2 - base[1]) < 1e-45
report("U2", ok2, f"with hbar = c = G = 1 the exponent E t/hbar of a resting proton is (m_p/m_Pl)(t/t_P): it turns {turn_per_tick:.3e} rad "
       "per Planck tick, and that squared is alpha_G. What the one equation really takes in is pure numbers like this one, which the "
       "G task traced to the strong coupling at the Planck scale (about 0.019)")

# U3 stable matter (energy bounded below) already follows for an atom from hbar plus the Coulomb pull: E(a) = hbar^2/(2 m a^2) - e^2/a
Eq = lambda a: hbar**2/(2*me*a**2) - ee2/a        # quantum: confinement costs energy
Ec = lambda a: -ee2/a                             # classical: no floor
r_ = minimize_scalar(lambda la: Eq(np.exp(la))/e, bounds=(np.log(1e-13), np.log(1e-8)), method="bounded", options={"xatol": 1e-12})
class _R: pass
res = _R(); res.x = np.exp(r_.x); res.fun = Eq(res.x)
a0 = hbar/(me*c*base[0]); Eground = -base[0]**2*me*c**2/2
ok3 = abs(res.x/a0 - 1) < 1e-4 and abs(res.fun/Eground - 1) < 1e-8 and Ec(1e-20) < -1e-8
report("U3", ok3, f"hydrogen: the quantum energy has a floor at a = {res.x:.4e} m (Bohr radius {a0:.4e}), E = {res.fun/e:.4f} eV "
       f"(= -alpha^2 m_e c^2/2); without hbar it falls without limit (E(1e-20 m) = {Ec(1e-20)/e:.1e} eV). So 'energy stops on one "
       "side' follows for atoms from hbar; for bulk matter it also needs electrons to avoid each other (Pauli; Dyson-Lenard 1967)")

# U4 how strongly records form is a pure number too: hydrogen 2p -> 1s emission per helix turn of the electron
Gamma = (2/3)**8*base[0]**5*me*c**2/hbar
per_turn = Gamma/(me*c**2/hbar)
ok4 = abs(Gamma/6.2649e8 - 1) < 2e-3 and abs(per_turn - (2/3)**8*base[0]**5) < 1e-30
report("U4", ok4, f"the photon record of hydrogen's 2p state forms at Gamma = (2/3)^8 alpha^5 m_e c^2/hbar = {Gamma:.4e} per second "
       f"(measured 6.2649e8). Per turn of the electron's helix that is {per_turn:.2e}, a pure number set by alpha alone. Record "
       "strength is not a new input once alpha is known")

# U5 the inventory
inv = {
 "unit choices (no theory derives them)": ["size of hbar", "size of c", "size of G", "one mass scale"],
 "pure numbers (derivable in principle, not yet)": ["alpha_s at the Planck scale ~0.019 (gravity's weakness, m_p/m_Pl)",
                                                   "alpha ~1/137 (atoms, record strength)", "mass ratios, e.g. m_e/m_p"],
 "follows from what the model has": ["stable atoms (hbar + Coulomb; bulk also needs Pauli)", "record strength (from alpha)"],
 "starting condition": ["a blank past (cosmology)"]}
report("U5", sum(len(v) for v in inv.values()) == 10, "the seven outside inputs become 10 entries: 4 unit choices, 3 pure numbers, "
       "2 that already follow, 1 starting condition", inventory=inv)

npass = sum(v["pass"] for v in R.values()); ntot = len(R)
out.append(f"\n{npass} of {ntot} pass")
print("\n".join(out))
open("checks_output.txt", "w").write("\n".join(out) + "\n")
json.dump(R, open("results.json", "w"), indent=1, default=str)
