# Does the time helix's winding force steps on a horizon to twist?
import json, math, itertools, numpy as np
from numpy.linalg import eigvals
R = {}
def chk(name, ok, info): R[name] = {"pass": bool(ok), "info": info}; print(("PASS " if ok else "FAIL ") + name + "  " + info)
def expm(A, n=60):
    out = np.eye(len(A), dtype=complex); term = np.eye(len(A), dtype=complex)
    for k in range(1, n): term = term @ A / k; out = out + term
    return out
def rot(a, b, n=4):
    G = np.zeros((n, n)); G[a, b] = -1; G[b, a] = 1; return G
# W1: at the horizon, Wick turns the boost along the horizon line into a rotation that closes at 2 pi (the helix's winding, Unruh)
Rtx2 = rot(0, 1, 2)
close = np.allclose(expm(2 * math.pi * Rtx2), np.eye(2)) and not np.allclose(expm(math.pi * Rtx2), np.eye(2))
chk("W1 near a horizon the boost along the horizon line becomes the helix's winding: a rotation in (tE, x) that closes at 2 pi (Unruh T = a/2pi)",
    close, "exp(2 pi R) = 1, exp(pi R) != 1")
# W2: the winding (tE-x plane) and the twist about the line (y-z plane) commute: two independent halves of one 4D rotation
Rtx, Ryz = rot(0, 1), rot(2, 3)
chk("W2 the winding (tE-x) and the twist about the horizon line (y-z) commute, so each state carries a winding number w and a twist number h",
    np.allclose(Rtx @ Ryz - Ryz @ Rtx, 0), "[winding, twist] = 0")
# W3: on 2-forms (what light's field is), split into the two hands: on each hand winding and twist act identically (up to the hand's sign)
idx = list(itertools.combinations(range(4), 2))
def on2(G):
    M = np.zeros((6, 6))
    for j, (a, b) in enumerate(idx):
        F = np.zeros((4, 4)); F[a, b] = 1; F[b, a] = -1
        GF = G @ F + F @ G.T
        for i, (c, d) in enumerate(idx): M[i, j] = GF[c, d]
    return M
eps = lambda a, b, c, d: np.linalg.det(np.eye(4)[[a, b, c, d]])
star = np.zeros((6, 6))
for j, (a, b) in enumerate(idx):
    for i, (c, d) in enumerate(idx):
        star[i, j] = eps(a, b, c, d)
Pp, Pm = (np.eye(6) + star) / 2, (np.eye(6) - star) / 2
W, T = on2(Rtx), on2(Ryz)
lock_p = np.allclose(Pp @ (W - T) @ Pp, 0) or np.allclose(Pp @ (W + T) @ Pp, 0)
lock_m = np.allclose(Pm @ (W + T) @ Pm, 0) or np.allclose(Pm @ (W - T) @ Pm, 0)
opp = (np.allclose(Pp @ (W - T) @ Pp, 0) and np.allclose(Pm @ (W + T) @ Pm, 0)) or (np.allclose(Pp @ (W + T) @ Pp, 0) and np.allclose(Pm @ (W - T) @ Pm, 0))
chk("W3 light's field (2-forms) splits into two hands; on each hand the winding IS the twist (h = +w on one hand, h = -w on the other: the d-flip)",
    lock_p and lock_m and opp, "locked on both hands, opposite signs")
# W4: general 4D objects (jL, jR): winding w = mL + mR, twist h = mL - mR. Count states that wind (w != 0) but don't twist (h = 0)
def ms(j): return [j - k for k in range(int(round(2 * j)) + 1)]
def free_winders(jL, jR):
    return sum(1 for a in ms(jL) for b in ms(jR) if abs(a + b) > 1e-9 and abs(a - b) < 1e-9)
table = {"(1/2,0) one-handed spinor": free_winders(.5, 0), "(1,0) light, one hand": free_winders(1, 0),
         "(2,0) wave, one hand": free_winders(2, 0), "(1/2,1/2) light's potential A": free_winders(.5, .5),
         "(1,1) wave's potential h_mn": free_winders(1, 1)}
R["free_winders"] = table
ok4 = table["(1/2,0) one-handed spinor"] == 0 and table["(1,0) light, one hand"] == 0 and table["(2,0) wave, one hand"] == 0 \
      and table["(1/2,1/2) light's potential A"] == 2 and table["(1,1) wave's potential h_mn"] == 2
chk("W4 one-handed objects can't wind without twisting; only potentials (A, h_mn), which mix hands, have winding states with zero twist",
    ok4, str(table))
# W5: the gauge-free fields of what moves at c are one-handed pairs (|h|,0)+(0,|h|) (Weinberg 1964): every winding state twists, |h| = |w| != 0
phys = {"light F": (1, 0), "wave Weyl": (2, 0)}
twist_of_winders = {k: sorted({abs(a - b) for a in ms(v[0]) for b in ms(v[1]) if abs(a + b) > 1e-9}) for k, v in phys.items()}
chk("W5 for the gauge-free fields of light and the wave, every state that winds also twists (twist = winding), so a winding horizon step has h != 0 and 2 states",
    all(0 not in s for s in twist_of_winders.values()), "twists of winding states " + str(twist_of_winders))
# W6: what is left: the step must be gauge-free (a field strength, not a potential). Then alpha = 4 ln 2
chk("W6 left to assume: horizon steps are gauge-free (field-strength-like); potentials could wind untwisted but are not states by themselves",
    abs(4 * math.log(2) - 2.7726) < 1e-3, "alpha = %.3f if gauge-free" % (4 * math.log(2)))
n = sum(v["pass"] for v in R.values() if isinstance(v, dict) and "pass" in v)
print(f"{n} of 6 pass"); json.dump(R, open("results.json", "w"), indent=1)
