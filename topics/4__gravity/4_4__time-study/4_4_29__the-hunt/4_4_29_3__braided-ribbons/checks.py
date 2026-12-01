"""4.4.29.3 Bilson-Thompson's braided ribbons, read through the law.

Checks B1-B7. Run through tools/run_checks.py. Pure numpy, under a second.
Sources: Bilson-Thompson, "A topological model of composite preons", hep-ph/0503213 (2005);
Bilson-Thompson, Markopoulou, Smolin, "Quantum gravity and the standard model", hep-th/0603022 (2006).
In both, a ribbon twisted through 2 pi carries charge e/3 ("helon"); a twist through pi is a "tweedle".
Maps are y = m x + b, stored as (m, b); comp(f, g) applies g first, then f.
"""
import itertools, json
import numpy as np

rng = np.random.default_rng(29_3)
results, passed = {}, []


def check(name, ok, detail):
    passed.append(bool(ok))
    results[name] = {"pass": bool(ok), **detail}
    print(f"{name}: {'PASS' if ok else 'FAIL'}  {detail}")


def law(a, b, k):
    return a + b + k * a * b


def lift(a, k):
    return 1 + k * a


# B1 A tweedle (half twist) is the law's half turn, and the lift can't see a helon's charge.
# At k = i a turn by theta is a = (e^{i theta} - 1)/k. A half turn is a = -2/k (lift -1) on every dial,
# and a half turn composed with itself is the identity 0 (lift 1). So UU (+2 pi), EE (-2 pi) and UE (0)
# all lift to 1: the lift reads a twist only mod one full turn, and a helon's charge is a full turn.
worst = 0.0
for k in [1.0, 1j, 2.5, -0.7 + 0.3j]:
    h = -2 / k
    worst = max(worst, abs(lift(h, k) + 1), abs(law(h, h, k)))
k = 1j
turn = lambda th: (np.exp(1j * th) - 1) / k
U, E = turn(np.pi), turn(-np.pi)
lifts = {name: complex(lift(law(x, y, k), k)) for name, (x, y) in {"UU": (U, U), "EE": (E, E), "UE": (U, E)}.items()}
check("B1 tweedle = half turn; the lift forgets charge", worst < 1e-12 and all(abs(v - 1) < 1e-12 for v in lifts.values()),
      {"half_turn_error": worst, "helon_lifts": {n: round(v.real, 12) for n, v in lifts.items()},
       "note": "a half turn composed with itself is the law's identity; a ribbon's 2 pi twist is invisible to the lift"})

# B2 Charge lives on the helix, not the circle. Track each step's angle (the coil unrolled, as the time
# helix's height does): composing by the law adds angles, so the total twist is the sum and charge
# (twist / 2 pi) / 3 adds and is conserved. Closing the coil at both pinned ends (lift = 1) forces the total
# twist to whole turns: that is the helon rule (tweedles pair to 0 mod 2 pi) and whole thirds of e.
steps = rng.permutation([np.pi] * 23 + [-np.pi] * 17)      # 46 half turns minus 40: three full turns
x, unrolled = 0j, 0.0
for s in steps:
    xn = law(x, turn(s), k)
    unrolled += np.angle(lift(xn, k) / lift(x, k))      # each step's own angle, no wrapping across steps
    x = xn
closes = abs(lift(x, k) - 1) < 1e-9
check("B2 charge is the unrolled twist", abs(unrolled - steps.sum()) < 1e-9 and (closes == (round(steps.sum() / np.pi) % 2 == 0)),
      {"total_twist_over_pi": round(float(unrolled / np.pi), 9), "lift_closes": bool(closes),
       "charge_in_e": round(float(unrolled / (2 * np.pi) / 3), 9)})

# B3 The reduced sector: three helons (+1, 0, -1 full twists), no + and - in one triplet.
# 27 triplets, 12 mix signs, 15 remain (the paper's 15 states per chirality). Charges by twist count / 3.
trip = [t for t in itertools.product([1, 0, -1], repeat=3) if not (1 in t and -1 in t)]
charges = {}
for t in trip:
    charges.setdefault(round(sum(t) / 3, 6), []).append(t)
counts = {q: len(v) for q, v in sorted(charges.items())}
check("B3 fifteen states, charges in thirds", len(trip) == 15 and counts == {-1.0: 1, -0.666667: 3, -0.333333: 3, 0.0: 1,
                                                                           0.333333: 3, 0.666667: 3, 1.0: 1},
      {"states": len(trip), "count_by_charge": counts,
       "note": "the 3s are one triplet with its odd strand in each of three places: the three colours"})

# B4 Colour is the triple helix's turn of a third. The braid s1 s2 permutes the strands in a 3-cycle, so it
# carries the odd strand through all three places (B, G, R); in the law's single-dial picture (C67) s1 s2 is
# exactly the helix's 120 degree turn.
def perm(word):
    p = [0, 1, 2]
    for s in word:
        i = abs(s) - 1
        p[i], p[i + 1] = p[i + 1], p[i]
    return p
w6 = np.exp(1j * np.pi / 3)
GEN = {1: (w6, 0j), 2: (w6, 1 - w6), -1: (1 / w6, 0j), -2: (1 / w6, 1 - 1 / w6)}   # 60 degree turns about 0 and 1
def comp(f, g):
    return (f[0] * g[0], f[0] * g[1] + f[1])
def image(word):                       # braid read top to bottom: first crossing applied first
    r = (1 + 0j, 0j)
    for s in word:
        r = comp(GEN[s], r)
    return r
up = (1, 1, 0)
places, t = [], list(up)
for _ in range(3):
    places.append(t.index(0)); p = perm([1, 2]); t = [t[p[j]] for j in range(3)]
check("B4 colour = the helix's third of a turn", sorted(places) == [0, 1, 2] and abs(image([1, 2])[0] - np.exp(2j * np.pi / 3)) < 1e-12,
      {"odd_strand_places": places, "s1s2_turn_degrees": round(float(np.degrees(np.angle(image([1, 2])[0]))), 9)})

# B5 The law sees the fermion plait. In the single-dial picture (slope e^{i pi/3}, the only one that braids, C67)
# the simplest plait s1 s2^-1 (the "plait" of the 2005 paper's Fig. 1, which we could not see) has no net turn
# and becomes a step on the triangular lattice. Its conjugate C (top-bottom mirror, B -> B^-1), its mirror P
# (left-right: s_i -> s_{3-i}^-1, read in the same order) and CP land on four different steps; the unbraided
# bosons land on the identity; repeating the plait n times (more crossings) walks n steps out.
def inv(word): return [-s for s in reversed(word)]
def P(word): return [-(3 - abs(s)) * (1 if s > 0 else -1) for s in word]
plait = [1, -2]
fam = {"B": plait, "C": inv(plait), "P": P(plait), "CP": inv(P(plait))}
img = {n: image(w) for n, w in fam.items()}
steps_ = {n: complex(v[1]) for n, v in img.items()}
distinct = len({(round(z.real, 9), round(z.imag, 9)) for z in steps_.values()}) == 4
pure = all(abs(v[0] - 1) < 1e-12 and abs(abs(v[1]) - 1) < 1e-12 for v in img.values())
walk = [round(float(abs(image(plait * n)[1])), 9) for n in range(1, 4)]
check("B5 the plait is a lattice step", distinct and pure and walk == [1.0, 2.0, 3.0] and image([])[1] == 0,
      {"steps": {n: [round(z.real, 6), round(z.imag, 6)] for n, z in steps_.items()}, "plait_powers_distance": walk})

# B6 Miss, kept: the single-dial picture is lossy. It keeps only a turn and a lattice step, so two braids
# whose difference is a commutator look the same. [B, P] is not the identity in B3 (reduced Burau at a generic
# t, faithful on three strands) but the law sends it to the identity; so does the full twist (s1 s2)^3.
def burau(word, t):
    S = {1: np.array([[-t, 1], [0, 1]], complex), 2: np.array([[1, 0], [t, -t]], complex)}
    M = np.eye(2, dtype=complex)
    for s in word:
        A = S[abs(s)] if s > 0 else np.linalg.inv(S[abs(s)])
        M = A @ M
    return M
tg = 0.37 + 0.21j
comm = fam["B"] + fam["P"] + inv(fam["B"]) + inv(fam["P"])
law_comm, law_full = image(comm), image([1, 2] * 3)
gap = float(np.max(np.abs(burau(comm, tg) - np.eye(2))))
check("B6 miss: the single dial can't tell all braids apart", gap > 0.1 and abs(law_comm[0] - 1) < 1e-12 and abs(law_comm[1]) < 1e-12
      and abs(law_full[0] - 1) < 1e-12 and abs(law_full[1]) < 1e-12,
      {"commutator_burau_distance_from_identity": round(gap, 6), "commutator_in_law": [round(abs(law_comm[0]), 9), round(abs(law_comm[1]), 9)]})

# B7 What lets the law braid fully: strands read each other. Burau's crossing sends strand i to
# (1 - t) x_i + t x_{i+1} and strand i+1 to x_i. As a map of x_i that is y = m x + b with m = 1 - t, b = t x_{i+1}:
# a law step on the dial k = (m - 1)/b = -1/x_{i+1}, set by the strand it passes. With that, the braid rule holds
# at every slope (not only e^{i pi/3}), the commutator of B6 is seen, and the full twist is t^3: at
# t = e^{i pi/3}, where the single dial braids, it is -1, the sign C67 lost.
def cross(xs, i, t):
    xs = list(xs); xi, xj = xs[i], xs[i + 1]
    xs[i], xs[i + 1] = (1 - t) * xi + t * xj, xi
    return xs
worst7 = 0.0
for _ in range(100):
    t = rng.normal() + 1j * rng.normal(); xs = list(rng.normal(size=3) + 1j * rng.normal(size=3))
    L = cross(cross(cross(xs, 0, t), 1, t), 0, t); R = cross(cross(cross(xs, 1, t), 0, t), 1, t)
    worst7 = max(worst7, max(abs(a - b) for a, b in zip(L, R)))
    xi, xj = xs[0], xs[1]; m, b = 1 - t, t * xj; kd = (m - 1) / b
    worst7 = max(worst7, abs(cross(xs, 0, t)[0] - ((1 + kd * b) * xi + b)), abs(kd + 1 / xj))
full = burau([1, 2] * 3, w6)
check("B7 strands reading each other braid fully; full twist -1", worst7 < 1e-9 and np.allclose(full, -np.eye(2)),
      {"braid_rule_and_dial_error": worst7, "full_twist_at_e^{i pi/3}": [[round(complex(z).real, 9) for z in row] for row in full],
       "note": "Burau is faithful on three strands (Magnus-Peluso); its full twist is t^3 times the identity"})

json.dump({"steps_B5": {n: [z.real, z.imag] for n, z in steps_.items()}, **results}, open("results.json", "w"), indent=1, default=str)
print(f"{sum(passed)} of {len(passed)} checks pass")
