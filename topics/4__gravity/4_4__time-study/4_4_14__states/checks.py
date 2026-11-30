"""DRAFT. Does the law fix how many states D each step holds? If it did, would that predict G?
Units hbar = c = G = 1 (Planck) where stated. numpy + sympy."""
import json, numpy as np, sympy as sp
out = {}
def rec(name, ok, info=""):
    out[name] = {"pass": bool(ok), "info": info}; print(("PASS " if ok else "FAIL ") + name + " " + info)
law = lambda a, b, k: a + b + k*a*b

# H1: at k = 1 the law composes state counts: (D1 - 1) o (D2 - 1) = D1*D2 - 1, and its unlift ln(1 + x) adds entropies.
# It works for every D, so the counting itself prefers none.
ok1 = all(law(D1 - 1, D2 - 1, 1) == D1*D2 - 1 for D1 in range(2, 21) for D2 in range(2, 21))
ent = all(abs(np.log(1 + law(D1 - 1, D2 - 1, 1)) - (np.log(D1) + np.log(D2))) < 1e-12 for D1 in range(2, 21) for D2 in range(2, 21))
rec("H1 at k = 1 the law multiplies state counts and adds their entropies ln D, for every D from 2 to 20: no count is preferred",
    ok1 and ent, "closes on the whole numbers for all 361 pairs")

# H2: the d = +1 turn chain closes for any number of steps N; on a lattice only N in {1,2,3,4,6} fit (crystallographic restriction)
# the turn law's lift: each step tan(pi/N) is the phase (1 + i t)/(1 - i t) = e^(2 pi i/N); N steps compose by multiplying lifts
closes = [N for N in range(2, 13) if abs(((1 + 1j*np.tan(np.pi/N))/(1 - 1j*np.tan(np.pi/N)))**N - 1) < 1e-12]
lattice = [N for N in range(1, 13) if abs(2*np.cos(2*np.pi/N) - round(2*np.cos(2*np.pi/N))) < 1e-12]
ok2 = lattice == [1, 2, 3, 4, 6] and len(closes) == 11
rec("H2 the turn chain closes for every number of steps; on a lattice only 1, 2, 3, 4, 6 fit: a short menu, not one number",
    ok2, f"lattice-compatible turns: {lattice}")
out["lattice_N"] = lattice

# H3: with entropy = area/4G (made automatic by counting fields, ../4_4_9__g-dial F4), D states per step means each step's area is 4 ln D
# in Planck units. So D fixes the step in units of G, not G itself.
D, Gs, a = sp.symbols('D G a_cell', positive=True)
step_area = sp.solve(sp.Eq(a/(4*Gs), sp.log(D)), a)[0]
ok3 = sp.simplify(step_area - 4*Gs*sp.log(D)) == 0
rec("H3 with entropy = area/4G, D states per step makes each step's area 4 ln D Planck areas: D sets the step's size, G stays the unit",
    ok3, f"step area = {step_area}")

# H4: two unknowns (D, step length) and one measured number (G): every D fits G exactly with its own step, so G isn't predicted
Ds = np.arange(2, 11)
ell_over_lP = np.sqrt(4*np.log(Ds))          # square cell
G_back = (ell_over_lP**2)/(4*np.log(Ds))     # = 1 in Planck units for every D
rec("H4 every D from 2 to 10 reproduces G exactly with its own step length (1.7 to 3.0 Planck lengths), so a count alone can't predict G",
    np.allclose(G_back, 1.0), "step/l_P: " + ", ".join(f"D={d}: {v:.2f}" for d, v in zip(Ds, ell_over_lP)))
out["ell_over_lP"] = dict(zip([int(d) for d in Ds], ell_over_lP.tolist()))

# H5: but D shows up without the step: a non-spinning black hole's area changes in jumps of 4 ln D, so it only takes in or gives out
# energy in lines at omega*M = n ln D / (8 pi) (Bekenstein-Mukhanov 1995). M = mass, Planck units.
M, nn = sp.symbols('M n', positive=True)
Aof = 16*sp.pi*M**2
dM = (4*sp.log(D)*nn) / sp.diff(Aof, M)     # first order
ok5 = sp.simplify(dM*M - nn*sp.log(D)/(8*sp.pi)) == 0
lines = {d: float(np.log(d)/(8*np.pi)) for d in [2, 3, 4, 6]}
rec("H5 D shows up in gravitational waves instead: a black hole would absorb and ring only at omega*M = n ln D/(8 pi), no step length needed",
    ok5, "first line omega*M: " + ", ".join(f"D={d}: {v:.4f}" for d, v in lines.items()))
out["line_omegaM"] = {str(d): v for d, v in lines.items()}

# H6: Hod's hint (2000): the ringing of a non-spinning black hole at very high overtones tends to omega*M = ln 3/(8 pi) (Motl 2003),
# which is exactly the D = 3 line. 3 is on the lattice menu, but nothing in the law picks it, and the match fails for spinning holes.
hod = np.log(3)/(8*np.pi)
rec("H6 Hod's hint: high-overtone black-hole ringing tends to ln 3/(8 pi), exactly the D = 3 line; 3 is on the lattice menu but the law doesn't pick it",
    abs(hod - lines[3]) < 1e-15 and 3 in lattice, f"ln3/8pi = {hod:.5f}")

# H7: the lines sit well below the main ringing tone (omega*M = 0.3737 for the l = 2 mode), so they're separate in principle;
# the first line only reaches the main tone at D ~ 1.2e4
main = 0.37367
Dcross = np.exp(8*np.pi*main)
rec("H7 for small D the lines sit far below a black hole's main ringing tone (0.374), so a detector could tell them apart; they meet only at D ~ 1e4",
    lines[2] < main/10 and Dcross > 1e4, f"D where the first line reaches the main tone: {Dcross:.2e}")

out["scorecard"] = [
    ["k = 1 counting", "any number of states works (H1)"],
    ["d = +1 turn chain", "closes for any number of steps; on a lattice a menu 1, 2, 3, 4, 6 (H2)"],
    ["t, s, q, r, p", "continuous settings; no count picked"],
    ["a fixed count D", "would set the step in Planck units, not G (H3, H4)"],
    ["where D would show", "black-hole lines at omega*M = n ln D/8pi (H5-H7)"]]
npass = sum(1 for v in out.values() if isinstance(v, dict) and v.get("pass"))
print(f"{npass} of 7 pass")
json.dump(out, open("results.json", "w"), indent=1)
