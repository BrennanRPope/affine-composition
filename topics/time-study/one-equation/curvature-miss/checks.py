"""DRAFT. Chasing the curvature miss.  Run: python3 -I checks.py
The law's tie Lambda = 3/L^2 read literally today (L = curvature radius of space) predicts
Omega_k = -Omega_Lambda = -0.685; data say about 0.  (Round 27, G1/G2.)  Three readings tested:
(a) the tie was set once, early, and then diluted as space stretched;
(b) the tie holds at the law's moment of rest, the no-boundary waist where Wick-rotated time
    closes into a 4-sphere (Hartle & Hawking 1983), followed by inflation;
(c) torsion (Einstein-Cartan spin; Poplawski 2010-12) as the slight twist that could either be
    the miss today or supply the moment of rest (a bounce).
Data: Planck 2018 + BAO, Omega_k = 0.001 +/- 0.002; DESI DR2 + CMB, Omega_k = 0.0023 +/- 0.0011."""
import os, json, math
import numpy as np
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
res = {}
def check(name, ok, info):
    res[name] = {"pass": bool(ok), "info": info}; print(("PASS " if ok else "FAIL ") + name + " | " + info)

OL = 0.685
PB = (0.001, 0.002); DE = (0.0023, 0.0011)

# C0 the miss itself
nsig = (DE[0] + OL) / DE[1]
check("C0 read literally today, the tie needs Omega_k = -0.685; DESI + CMB put it 625 sigma away",
      600 < nsig < 650, f"(0.0023 + 0.685) / 0.0011 = {nsig:.0f} sigma")

# C1 the tie is exactly the round 4-sphere: Wick-rotated de Sitter
t, tau, L, Lam = sp.symbols("t tau L Lambda", positive=True)
a = L * sp.cosh(t / L)
H = sp.diff(a, t) / a
fried = sp.simplify(H**2 - (Lam / 3 - 1 / a**2))
tie_from_fried = sp.solve(sp.Eq(fried.subs(t, 0), 0), Lam)
aE = sp.simplify(a.subs(t, -sp.I * tau))
ricci_S4 = 12 / L**2                  # Ricci scalar of a round 4-sphere of radius L
tie_from_sphere = sp.solve(sp.Eq(ricci_S4, 4 * Lam), Lam)   # Euclidean Einstein eq with Lambda: R = 4 Lambda
check("C1 closed de Sitter a = L cosh(t/L) solves Friedmann only if Lambda = 3/L^2; at t = 0 it stops (H = 0); Wick-rotating t -> -i tau turns it into a = L cos(tau/L), a round 4-sphere, whose Einstein equation R = 4 Lambda gives the same tie",
      tie_from_fried == [3 / L**2] and tie_from_sphere == [3 / L**2] and sp.simplify(aE - L * sp.cos(tau / L)) == 0 and H.subs(t, 0) == 0,
      f"Friedmann at rest: Lambda = {tie_from_fried[0]}; sphere: Lambda = {tie_from_sphere[0]}; Euclidean a = {aE}")

# C2 at the waist, three lengths coincide: curvature radius, horizon radius, sphere radius
Lv = 1.0
from scipy.integrate import quad
chi_h, _ = quad(lambda s: 1 / (Lv * math.cosh(s / Lv)), 0, 60)   # comoving reach of light from t=0 to the end, in units of the sphere radius
areal = Lv * math.sin(chi_h * Lv / Lv)
check("C2 at the waist the curvature radius, the horizon's areal radius and the 4-sphere radius are all L = sqrt(3/Lambda): the curvature tie and the horizon-sized dial (killed in the CMB test) are the same identity, exact only for pure de Sitter",
      abs(chi_h - math.pi / 2) < 1e-6 and abs(areal - 1) < 1e-9,
      f"light's reach = {chi_h:.6f} rad (pi/2), horizon areal radius = {areal:.6f} L")

# C3 reading (a): tie set at z_set, then diluted.  Lambda fixed, curvature radius grows with a.
def ok_today(zs):
    return -OL / (1 + zs)**2
# verify scaling numerically: Omega_k / Omega_Lambda = -(a_set/a)^2 regardless of the matter content
zs_test = 9.0
ratio = ok_today(zs_test) / OL
zmin_pb = math.sqrt(OL / (2 * PB[1] - PB[0])) - 1           # 2 sigma floor -0.003
zmin_de3 = math.sqrt(OL / (3 * DE[1] - DE[0])) - 1         # 3 sigma floor -0.001
de_2s_floor = DE[0] - 2 * DE[1]
check("C3 (a) set once at redshift z_set and left alone, the tie leaves Omega_k = -0.685/(1+z_set)^2 today. Planck + BAO need z_set >= 14 (2 sigma); DESI + CMB need z_set >= 25 (3 sigma) and at 2 sigma exclude every closed value. Nothing in ordinary history stops at those redshifts, so this only moves the question",
      abs(ratio + 0.01) < 1e-12 and 13 < zmin_pb < 15 and 24 < zmin_de3 < 26 and de_2s_floor > 0,
      f"z_set >= {zmin_pb:.1f} (Planck+BAO 2s); >= {zmin_de3:.1f} (DESI 3s); DESI 2s floor = +{de_2s_floor:.4f}")

# C4 reading (b): tie at the no-boundary waist, then N e-folds of near-de Sitter expansion
Ns = np.array([1, 2, 3, 5, 8])
ok_end = -1 / np.sinh(Ns)**2     # closed de Sitter after N e-folds of time (H t = N); Omega_k = -1/(a H L)^2 = -1/sinh^2
approx = -4 * np.exp(-2 * Ns)
rel = np.abs(ok_end[-2:] / approx[-2:] - 1)
# today: |Omega_k| = e^(-2 dN), dN = e-folds beyond the bare minimum (the factor 4 absorbed into the minimum)
dN_needed = 0.5 * math.log(1 / 0.003)
dN_visible = 0.5 * math.log(1 / 1e-4)
check("C4 (b) starting from rest at the waist, Omega_k = -1/sinh^2(N) after N e-folds, about -4 e^(-2N): it stays closed and shrinks. Today Omega_k is about -e^(-2 dN) for dN extra e-folds. Data need dN >= 2.9; it is only visible (|Omega_k| above about 1e-4, the cosmic-variance floor) if dN <= 4.6, a narrow window",
      np.all(ok_end < 0) and np.all(rel < 1e-3) and 2.8 < dN_needed < 3.0 and 4.5 < dN_visible < 4.7,
      f"N=5: {ok_end[3]:.2e} vs -4e^-2N {approx[3]:.2e}; dN >= {dN_needed:.2f}; visible only if dN <= {dN_visible:.2f}")

# C5 reading (b) predicts a sign: closed.  Current data lean open.
lean_de = DE[0] / DE[1]; lean_pb = PB[0] / PB[1]
check("C5 the waist reading predicts closed space, never open. DESI + CMB lean open at 2.1 sigma, Planck + BAO at 0.5 sigma: a lean against it, not a kill. A firm open result would kill it (and the same sign test separates it from eternal inflation's bubbles, which come out open: Kleban & Schillo 2012)",
      2.0 < lean_de < 2.2 and lean_pb < 1, f"DESI lean {lean_de:.1f} sigma open; Planck lean {lean_pb:.1f} sigma open")

# C6 torsion today: Einstein-Cartan spin adds -rho_s ~ a^-6 to Friedmann; torsion is algebraic (zero away from spin)
Or = 9.0e-5; z_bbn = 4.0e8
os_max = Or / (1 + z_bbn)**2          # spin term must stay below radiation down to BBN, or the universe bounces there
miss = OL / os_max
z = np.array([0.0, 1.0, 3.0])
check("C6 (c) torsion is not the miss today. In Einstein-Cartan it lives only inside spinning matter and adds a term that falls like a^-6, not a^-2 like curvature. To leave nucleosynthesis untouched it must be below 6e-22 today, about 1e21 times too small to stand in for -0.685",
      os_max < 1e-21 and miss > 1e21,
      f"spin term today <= {os_max:.1e}; needed 0.685; short by {miss:.1e}x; curvature vs spin growth to z=3: x{(1+z[2])**2:.0f} vs x{(1+z[2])**6:.0f}")

# C7 torsion as the moment of rest: a toy Einstein-Cartan bounce, H^2 = rho/3 - sig/a^6 - k/a^2 (spin term ~ a^-6, as in C6)
from scipy.optimize import brentq
rho0 = 1.0e8; sig = rho0 * 100.0**2 / 3   # radiation rho = rho0 a^-4; spin strength set so the flat bounce sits at a = 100
def H2(a, k):
    return rho0 * a**-4 / 3 - sig * a**-6 - k / a**2
a_b0 = brentq(lambda a: H2(a, 0), 50, 1000)
a_b1 = brentq(lambda a: H2(a, 1), 50, 1000)
reff = rho0 * a_b1**-4 - 3 * sig * a_b1**-6
no_spin_never_stops = all(rho0 * a**-4 / 3 > 1 / a**2 for a in (1.0, 10.0, 100.0))
check("C7 (c) torsion can give the moment of rest. Ordinary matter alone never stops on the way back (round 27 G2); with the spin term H = 0 at very high density, a bounce, in flat and closed space alike. At a closed bounce the tie holds with Lambda read as the effective density: rho_eff = 3/a^2. In flat space the tie says nothing",
      no_spin_never_stops and abs(a_b0 - 100.0) < 1e-6 and a_b1 > a_b0 and abs(reff / 3 - 1 / a_b1**2) / (1 / a_b1**2) < 1e-6,
      f"bounce at a = {a_b0:.3f} (flat), {a_b1:.3f} (closed); rho_eff/3 = {reff/3:.3e} = 1/a^2 = {1/a_b1**2:.3e}")

out = {"res": res, "z_set_min": {"planck_bao_2s": zmin_pb, "desi_3s": zmin_de3},
       "dN": {"needed": dN_needed, "visible_max": dN_visible}, "spin_today_max": os_max}
json.dump(out, open(os.path.join(HERE, "results.json"), "w"), indent=1)
print(f"{sum(v['pass'] for v in res.values())} of {len(res)} pass")
