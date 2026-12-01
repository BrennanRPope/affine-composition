"""4.4.29.7 The particle list: do tangles of the law's coils give Bilson-Thompson's particles?
Checks L1-L5. Run through tools/run_checks.py. Pure numpy, about 5 s.
Helon = a strand whose coil turns t = -1, 0 or +1 whole times (charge t/3, 4.4.29.3); in the flat crowd of 4.4.29.4 a
turn is a tangle (vortex). Crowd: law misfit between neighbours plus the Ginzburg-Landau width cost, edge held.
"""
import itertools
import json
from fractions import Fraction
import numpy as np

results, passed, store = {}, [], {}


def check(name, ok, detail):
    passed.append(bool(ok))
    results[name] = {"pass": bool(ok), **detail}
    print(f"{name}: {'PASS' if ok else 'FAIL'}  {detail}")


n, XI = 81, 1.5
yy, xx = np.mgrid[0:n, 0:n] - (n - 1) / 2


def relax(u, steps, lr=0.2, every=250, rec=None):
    out = []; edge = u.copy()
    for t in range(steps):
        if rec and t % every == 0:
            out.append((t, rec(u)))
        lap = np.zeros_like(u)
        lap[1:-1, 1:-1] = u[2:, 1:-1] + u[:-2, 1:-1] + u[1:-1, 2:] + u[1:-1, :-2] - 4 * u[1:-1, 1:-1]
        u = u + lr * (lap - (abs(u) ** 2 - 1) * u / XI ** 2)
        u[0], u[-1], u[:, 0], u[:, -1] = edge[0], edge[-1], edge[:, 0], edge[:, -1]
    return u, out


def tangles(u):
    """Each plaquette the coils turn once round, with its sign and place (+1 = counter-clockwise)."""
    w = (np.angle(u[:-1, 1:] / u[:-1, :-1]) + np.angle(u[1:, 1:] / u[:-1, 1:])
         + np.angle(u[1:, :-1] / u[1:, 1:]) + np.angle(u[:-1, :-1] / u[1:, :-1])) / (2 * np.pi)
    w = np.rint(w).astype(int)
    return [(int(w[i, j]), float(xx[i, j] + 0.5), float(yy[i, j] + 0.5)) for i, j in np.argwhere(w != 0)]


def field(charges):
    return np.exp(1j * sum(s * np.arctan2(yy - py, xx - px) for s, (px, py) in charges))


# L1 The bookkeeping. Three strands, each turning t = -1, 0, +1: 27 triplets. If opposite turns cancel (L2 shows
# that tangles do), every mixed triplet decays to an unmixed one with the same charge, and the unmixed ones can't
# decay. So the survivors are exactly Bilson-Thompson's 15 states, which the 2005 paper had to assume ("no mixing").
def cancel(tr):
    t = list(tr)
    while 1 in t and -1 in t:
        t[t.index(1)] = 0; t[t.index(-1)] = 0
    return tuple(t)
all27 = list(itertools.product((-1, 0, 1), repeat=3))
unmixed = [t for t in all27 if not (1 in t and -1 in t)]
ends = {cancel(t) for t in all27}
charges = {}
for t in unmixed:
    q = Fraction(sum(t), 3); charges[str(q)] = charges.get(str(q), 0) + 1
names = {"-1": "electron", "-2/3": "anti-up (3 colours)", "-1/3": "down (3 colours)", "0": "neutrino",
         "1/3": "anti-down (3 colours)", "2/3": "up (3 colours)", "1": "positron"}
store["states"] = [{"charge": q, "count": c, "particle": names[q]} for q, c in sorted(charges.items(), key=lambda kv: Fraction(kv[0]))]
check("L1 if opposite turns cancel, the survivors are the 15 states", len(unmixed) == 15 and ends <= set(unmixed)
      and all(sum(cancel(t)) == sum(t) for t in all27) and all(cancel(t) == t for t in unmixed),
      {"triplets": 27, "mixed": 27 - len(unmixed), "survivors": len(unmixed), "charges": charges})

# L2 In the crowd, a +1 and a -1 tangle do cancel. Started 8 apart, they attract (4.4.29.4) and annihilate.
u, outPM = relax(field([(1, (-4, 0)), (-1, (4, 0))]), 1500, rec=tangles)
countsPM = [len(tg) for _, tg in outPM]
store["pm"] = {"t": [t for t, _ in outPM], "count": countsPM}
check("L2 a +1 and a -1 tangle annihilate", countsPM[0] == 2 and countsPM[-1] == 0 and len(tangles(u)) == 0,
      {"tangles_over_time": countsPM})

# L3 A mixed triplet decays. (+1, -1, +1) in a row: the -1 meets a +1, both go, one +1 is left. Charge kept, mixing gone.
u, outM = relax(field([(1, (-6, 0)), (-1, (0, 0)), (1, (6, 0))]), 1500, rec=tangles)
left = tangles(u)
store["mixed"] = {"t": [t for t, _ in outM], "count": [len(tg) for _, tg in outM]}
check("L3 a mixed triplet decays to an unmixed one, charge kept", len(left) == 1 and sum(s for s, _, _ in left) == 1,
      {"tangles_over_time": [len(tg) for _, tg in outM], "left": [s for s, _, _ in left]})

# L4 Miss: like tangles don't bind. An electron's three helons all turn the same way, and like tangles push apart
# (4.4.29.4), so three -1 tangles started close spread out. In the ribbon model the triplet is held by its joined
# ends; the crowd has nothing that joins them.
def spread(tg):
    p = np.array([(x, y) for _, x, y in tg]); return float(np.sqrt(((p - p.mean(0)) ** 2).sum(1).mean()))
start = [(-1, (3 * np.cos(a), 3 * np.sin(a))) for a in (0.3, 0.3 + 2 * np.pi / 3, 0.3 + 4 * np.pi / 3)]
u, outE = relax(field(start), 4000, every=500, rec=tangles)
spreads = [spread(tg) for _, tg in outE if len(tg) == 3]
store["electron"] = {"t": [t for t, tg in outE if len(tg) == 3], "spread": spreads,
                     "start": [(x, y) for _, x, y in tangles(relax(field(start), 1)[0])], "end": [(x, y) for _, x, y in tangles(u)]}
check("L4 miss: an electron's three like tangles fly apart", len(tangles(u)) == 3 and spreads[-1] > 1.5 * spreads[0]
      and all(b >= a - 1e-9 for a, b in zip(spreads, spreads[1:])),
      {"spread_over_time": [round(s, 2) for s in spreads]})

# L5 Colour and the electron's twist are one turn of the triplet, read by the law's moving dial (C68). Turning the
# joined ends by a third cycles the strands (s1 s2, the colour turn, 4.4.29.3); three such turns are the full twist,
# which also adds one turn to every strand (charge +1: framed braids). On Burau's dial (crossing = law step on the
# passed strand's dial) at t = e^{i pi/3} the colour turn acts as e^{-i pi/3} on one mode and -1 on the other, and
# the full twist is t^3 = -1 on both. So the law reads charge 1, the electron's whole twist, as the sign -1.
t = np.exp(1j * np.pi / 3)
s1 = np.array([[-t, 1], [0, 1]]); s2 = np.array([[1, 0], [t, -t]])
braid_ok = np.allclose(s1 @ s2 @ s1, s2 @ s1 @ s2)
c = s1 @ s2
full = np.linalg.matrix_power(c, 3)
ev = np.linalg.eigvals(c)
ev_angles = sorted(float(np.angle(e) / (2 * np.pi)) for e in ev)
check("L5 three colour turns = the electron's twist, which the law reads as -1", braid_ok and np.allclose(full, -np.eye(2)),
      {"full_twist": np.round(full, 12).real.tolist(), "colour_turn_eigen_angles_in_turns": [round(a, 4) for a in ev_angles],
       "eigen_moduli": [round(float(abs(e)), 6) for e in ev]})

json.dump({"results": results, "store": store}, open("results.json", "w"))
print(f"{sum(passed)} of {len(passed)} checks pass")
