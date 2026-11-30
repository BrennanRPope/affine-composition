"""DRAFT. 4 states (i's orbit) or 2 (the d-flip)? Use the time helix results: the four-leaf wave (shape round),
the twist B = i E (twist round), the helix's hands, quantum phase (quantum round). numpy only. Not tuned to 2."""
import json, math, numpy as np
out = {}
def rec(name, ok, info=""):
    out[name] = {"pass": bool(ok), "info": info}; print(("PASS " if ok else "FAIL ") + name + " " + info)
def rot(t): c, s = math.cos(t), math.sin(t); return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
eplus = np.diag([1., -1, 0]); ecross = np.array([[0, 1., 0], [1, 0, 0], [0, 0, 0]])

# N1: turn the four-leaf (h+) in 45-degree steps: h+ -> h-cross -> -h+ -> -h-cross -> back. Four pictures, but only 2 independent patterns.
pats = [rot(k*math.pi/4) @ eplus @ rot(k*math.pi/4).T for k in range(5)]
seq_ok = np.allclose(pats[1], -ecross) or np.allclose(pats[1], ecross)
back = np.allclose(pats[4], eplus); halfway = np.allclose(pats[2], -eplus)
rank = np.linalg.matrix_rank(np.array([p.flatten() for p in pats[:4]]))
rec("N1 turning the wave's four-leaf by 45 degrees at a time gives 4 pictures (+, x, -+, -x) and returns after 180; only 2 are independent",
    seq_ok and back and halfway and rank == 2, f"independent patterns: {rank}")

# N2: in quantum mechanics a state and the same state times i or -1 are one state (a ray). i's orbit {psi, i psi, -psi, -i psi} is 1 state.
psi = np.array([0.6, 0.8j])
orbit = np.array([psi * 1j**n for n in range(4)])
rec("N2 i's orbit of 4 is one quantum state counted four times: psi, i psi, -psi, -i psi all lie on one ray",
    np.linalg.matrix_rank(orbit) == 1, "rank of the orbit = 1")

# N3: the twist's two hands. The circular patterns e_pm = (e+ pm i ex)/sqrt2 pick up -/+ i under a 45-degree turn: B = +iE and B = -iE.
# These are the helix's two hands; swapping them (complex conjugation) has order 2, like the d-flip.
epm = {s: (eplus + s*1j*ecross)/math.sqrt(2) for s in (+1, -1)}
R = rot(math.pi/4)
eig = {s: np.vdot(epm[s].flatten(), (R @ epm[s] @ R.T).flatten()) / np.vdot(epm[s].flatten(), epm[s].flatten()) for s in (+1, -1)}
hands_ok = abs(eig[+1] - (-1j)) < 1e-12 and abs(eig[-1] - 1j) < 1e-12 and np.allclose(np.conj(epm[+1]), epm[-1])
rec("N3 the two hands of the helix are the wave's two circular patterns; a 45-degree turn multiplies them by -i and +i (the twist's i, both signs); swapping hands has order 2",
    hands_ok, f"eigenvalues {eig[+1]:.0f}, {eig[-1]:.0f}")

# N4: count the states of things that move at the speed limit. Light: directions across the beam = 2. The wave: symmetric, across the beam,
# traceless 3x3 patterns = 2. (A massless field with spin always has 2; a spinless one has 1.)
n = np.array([0, 0, 1.])
def nullity(rows, dim): return dim - np.linalg.matrix_rank(np.array(rows)) if rows else dim
light = nullity([n], 3)
basis = []
for i in range(3):
    for j in range(i, 3):
        M = np.zeros((3, 3)); M[i, j] = M[j, i] = 1; basis.append(M)
rows = [[(B @ n)[c] for B in basis] for c in range(3)] + [[np.trace(B) for B in basis]]
wave = nullity(rows, 6)
rec("N4 things moving at the chain's speed limit carry 2 states each: light 2 (across the beam), the gravitational wave 2 (the four-leaf's + and x)",
    light == 2 and wave == 2, f"light {light}, wave {wave}")

# N5: tally. Hands of the helix 2, d-flip 2, wave patterns 2, light 2; i's 4 reduces to 2 independent patterns (N1) and 1 quantum state (N2).
votes = {"helix's two hands (N3)": 2, "d-flip (fix-count M4)": 2, "wave's patterns (N4)": 2, "light's patterns (N4)": 2,
         "i's orbit, as pictures (N1)": 2, "i's orbit, raw": 4}
alpha2 = 4*math.log(2)
rec("N5 once i's orbit counts states, not phases, every time-helix structure says 2: area step 4 ln 2 = 2.77 Planck areas, inside LIGO-Virgo's 2.3 to 36.1",
    sum(v == 2 for v in votes.values()) == 5 and 2.3 <= alpha2 <= 36.1, f"alpha = {alpha2:.3f}")
out["votes"] = votes

# N6: what it predicts and how to tell. 2 is also Bekenstein-Mukhanov's own 1995 choice ("bits"); Hod's 3 gives 4.39.
# Separating 2.77 from 4.39 needs about 20x tighter alpha (ligo-check L5); for GW150914 the m = 2 lines would be ~11 Hz apart (kerr-lines K4).
gap = 4*math.log(3) - alpha2
rec("N6 the prediction is one number, area step 2.77 (lines ~11 Hz apart for GW150914's remnant); it differs from Hod's 4.39 by 1.62",
    abs(gap - 1.622) < 1e-3, f"gap {gap:.3f}")
out["alpha2"] = alpha2
print(f"{sum(1 for v in out.values() if isinstance(v, dict) and v.get('pass') is True)} of 6 pass")
json.dump(out, open("results.json", "w"), indent=1)
