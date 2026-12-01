"""4.4.29.12 Braid-word orbits of three held tangles, and kicking them out of their happy valley.

Checks B1-B5. Run through tools/run_checks.py. numpy + scipy, about 60 s.
The three tangles of 4.4.29.10's held electron are treated as three equal point bodies (mass 1; the mass only sets
the time unit) pulling on each other with the pair energy measured there, fitted by a Morse curve
V(r) = D[(1 - e^{-a(r - r_e)})^2 - 1], D = 0.144, a = 0.500, r_e = 3.745 (largest misfit 0.05 at the measured points).
Orbits are named by the same braid words as the three-body pages 6.4.1 and 6.4.2 (Li & Liao 2017): at each moment the
three line up, write the letter of the body in the middle, capital when it passes the other way. Figure-eight = aBAb.
"""
import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

results, passed = {}, []
def check(name, ok, detail):
    passed.append(bool(ok)); results[name] = {"pass": bool(ok), **detail}
    print(f"{name}: {'PASS' if ok else 'FAIL'}  {detail}")

PAIR_DATA = {1: 1.0996, 2: 0.18216, 3: -0.16601, 4: -0.17230, 5: -0.10365, 6: -0.04251, 7: 0.0}  # 4.4.29.10, H1
D, A, RE = 0.1441, 0.5003, 3.745
def V(r): e = np.exp(-A * (r - RE)); return D * ((1 - e) ** 2 - 1)
def dV(r): e = np.exp(-A * (r - RE)); return 2 * D * A * (1 - e) * e
PAIRS = ((0, 1), (0, 2), (1, 2))
def acc(q, s=1.0, G=0.5):
    """s = 1: the tangles' pull; s = 0: Newton's 1/r^2 with strength G; in between, a blend."""
    a = np.zeros_like(q)
    for i, j in PAIRS:
        d = q[..., j, :] - q[..., i, :]; r = np.linalg.norm(d, axis=-1, keepdims=True)
        f = ((1 - s) * G / r ** 2 + s * dV(r)) * d / r
        a[..., i, :] += f; a[..., j, :] -= f
    return a
def energy(q, p): return 0.5 * (p ** 2).sum((-1, -2)) + sum(V(np.linalg.norm(q[..., j, :] - q[..., i, :], axis=-1)) for i, j in PAIRS)
def start(x, v1, v2):
    """Li-Liao start: in a line at (-x,0), (x,0), (0,0); outer bodies pushed (v1, v2), the middle one twice as hard back."""
    q = np.array([[-x, 0], [x, 0], [0, 0]], float); p = np.array([[v1, v2], [v1, v2], [-2 * v1, -2 * v2]], float)
    return np.concatenate([q.ravel(), p.ravel()])
def flow(y0, T, s=1.0, dense=False):
    f = lambda t, y: np.concatenate([y[6:], acc(y[:6].reshape(3, 2), s).ravel()])
    return solve_ivp(f, (0, T), y0, method="DOP853", rtol=1e-11, atol=1e-12, dense_output=dense)
def word(qs, ignore=2):
    a = qs[:, 1] - qs[:, 0]; b = qs[:, 2] - qs[:, 0]; s = a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]; out = []
    for i in np.nonzero(np.sign(s[1:]) != np.sign(s[:-1]))[0]:
        f = s[i] / (s[i] - s[i + 1]); q = qs[i] + f * (qs[i + 1] - qs[i])
        d = (q[1] - q[0]) / np.linalg.norm(q[1] - q[0]); mid = int(np.argsort(q @ d)[1])
        if mid != ignore: out.append(("ab"[[k for k in (0, 1, 2) if k != ignore].index(mid)]).__getattribute__("lower" if s[i + 1] > s[i] else "upper")())
    return "".join(out)
def periodic(x, guess, s=1.0):
    f = lambda z: flow(start(x, *z[:2]), z[2], s).y[:, -1] - start(x, *z[:2])
    r = least_squares(f, guess, method="lm", xtol=1e-13, ftol=1e-13, max_nfev=200); return r.x, float(np.linalg.norm(r.fun))
def look(x, z, s=1.0):
    sol = flow(start(x, *z[:2]), z[2], s, True); qs = sol.sol(np.linspace(0, z[2], 8001))[:6].T.reshape(-1, 3, 2)
    return word(qs), float(min(np.linalg.norm(qs[:, j] - qs[:, i], axis=-1).min() for i, j in PAIRS)), qs
store = {}

# B1 The fit and the word reader. The Morse curve stays within 0.05 of 4.4.29.10's measured pair energies, and the
# word reader gives Newton's figure-eight its known word, aBAb.
mis = max(abs(V(d) - e) for d, e in PAIR_DATA.items())
G, X = 0.5, 3.75
z8 = np.array([0.347111 * np.sqrt(G / X), 0.532728 * np.sqrt(G / X), 6.32449 * X ** 1.5 / np.sqrt(G)])  # Li-Liao 8, rescaled
z8, res8 = periodic(X, z8, s=0.0); w8, r8, qs8 = look(X, z8, 0.0); store["eight_newton"] = qs8[::20].tolist()
check("B1 the fitted pull matches the measured pair energies and the reader gives the figure-eight aBAb",
      mis < 0.06 and w8 == "aBAb" and res8 < 1e-8, {"largest_misfit": round(float(mis), 4), "newton_eight_word": w8})

# B2 Miss: the figure-eight doesn't survive into the tangles' pull. Blending Newton's pull into the tangles' (s from 0
# to 1), the figure-eight is still there at s = 0.05, but two bodies are already nearly touching, and by s = 0.10 it
# runs into a head-on meeting and the shooting can't close it.
blend = {}
z = z8.copy()
for s in (0.05, 0.10):
    z, r = periodic(X, z, s); w, rm, qs = look(X, z, s); blend[s] = {"closes_to": r, "word": w, "closest_pair": round(rm, 3)}
    if s == 0.05: store["eight_blend"] = qs[::20].tolist()
check("B2 miss: the figure-eight dies in a head-on meeting before the pull is even 10% the tangles'",
      blend[0.05]["word"] == "aBAb" and blend[0.05]["closes_to"] < 1e-8 and blend[0.05]["closest_pair"] < 0.5
      and (blend[0.10]["closes_to"] > 1e-4 or blend[0.10]["closest_pair"] < 0.05),
      {"newton_closest_pair": round(r8, 2), **{f"s={s}": v for s, v in blend.items()}})

# B3 The orbits that do close in the tangles' pull never change order: their braid word is empty (the middle body
# stays in the middle), and they are unstable (a Floquet multiplier above 1). Past the figure-eight's death the
# blended shooting lands on the first of these (outer bodies pushed straight sideways), which carries on to s = 1.
def multipliers(x, z, eps=1e-6):
    y0 = start(x, *z[:2]); M = np.zeros((12, 12))
    for k in range(12):
        e = np.zeros(12); e[k] = eps; M[:, k] = (flow(y0 + e, z[2]).y[:, -1] - flow(y0 - e, z[2]).y[:, -1]) / (2 * eps)
    return np.abs(np.linalg.eigvals(M))
orbs = {}
for name, x, g in (("sideways", 3.75, [0.0, 0.2728, 49.87]), ("slanted", 3.75, [0.0790, 0.2608, 51.40])):
    z, r = periodic(x, np.array(g)); w, rm, qs = look(x, z); mu = multipliers(x, z)
    E = float(energy(start(x, *z[:2])[:6].reshape(3, 2), start(x, *z[:2])[6:].reshape(3, 2)))
    orbs[name] = {"v1": round(z[0], 5), "v2": round(z[1], 5), "period": round(z[2], 3), "closes_to": r, "word": w or "(empty)",
                  "largest_multiplier": round(float(mu.max()), 3), "energy": round(E, 4)}
    store.setdefault("orbits", {})[name] = qs[::20].tolist()
check("B3 the orbits that close in the tangles' pull never change order (empty word) and are unstable",
      all(o["closes_to"] < 1e-8 and o["word"] == "(empty)" and o["largest_multiplier"] > 1.05 for o in orbs.values()), orbs)

# B4 The happy valley's edge is energy, not topology. Kick the resting held electron (an equilateral triangle, side
# r_e, energy -0.432) with random pushes that add kinetic energy K. While the total stays below -D = -0.144 (one pair
# bound, the third body gone with nothing to spare), no body can ever leave: no kick of K < 0.288 breaks it, however
# it's aimed. Just above, it breaks, but only after a long wander; well above, at once.
qT = RE / np.sqrt(3) * np.array([[1, 0], [-0.5, np.sqrt(3) / 2], [-0.5, -np.sqrt(3) / 2]])
E0 = float(energy(qT, np.zeros_like(qT))); Kstar = -D - E0
rng = np.random.default_rng(1); Ks = [0.2, 0.27, 0.31, 0.4, 0.6]; kicks = {}
def verlet(q, p, dt): p = p + 0.5 * dt * acc(q); q = q + dt * p; return q, p + 0.5 * dt * acc(q)
for K in Ks:
    n = 120; dp = rng.normal(size=(n, 3, 2)); dp -= dp.mean(1, keepdims=True); dp *= np.sqrt(2 * K / (dp ** 2).sum((1, 2)))[:, None, None]
    q, p, tb = np.repeat(qT[None], n, 0), dp.copy(), np.full(n, np.inf)
    for k in range(int(2000 / 0.05)):
        q, p = verlet(q, p, 0.05)
        if k % 20 == 0:
            far = np.linalg.norm(q - q.mean(1, keepdims=True), axis=-1).max(1) > 12; tb[far & np.isinf(tb)] = k * 0.05
    br = np.isfinite(tb)
    kicks[K] = {"broke": round(float(br.mean()), 3), "median_time_to_break": round(float(np.median(tb[br])), 1) if br.any() else None}
store["kicks"] = {str(k): v for k, v in kicks.items()}
check("B4 no kick below the energy edge breaks the held electron; above it, it breaks after a wander that shortens",
      abs(Kstar - 0.288) < 0.002 and all(kicks[K]["broke"] == 0 for K in Ks if K < Kstar)
      and all(kicks[K]["broke"] > 0.5 for K in Ks if K > Kstar)
      and kicks[0.31]["median_time_to_break"] > 5 * kicks[0.6]["median_time_to_break"],
      {"rest_energy": round(E0, 4), "edge_K": round(Kstar, 4), "kicks": kicks})

# B5 Miss for "topology locks the electron": the three bodies that fly apart are each still a whole tangle. Nothing
# topological stops the held electron coming apart; what is kept is the total turn count (3), which no kick can change.
# The edge is the binding energy, small next to the tangles' own energy.
check("B5 miss: the edge is only the binding energy, a few percent of the three tangles' energy",
      0.25 < -E0 < 0.5, {"binding_energy": round(-E0, 3), "three_held_tangles_energy_4_4_29_11": 15.79,
                         "fraction": round(-E0 / 15.79, 3)})

json.dump({"store": store, **results}, open("results.json", "w"), default=str)
print(f"{sum(passed)} of {len(passed)} checks pass")
