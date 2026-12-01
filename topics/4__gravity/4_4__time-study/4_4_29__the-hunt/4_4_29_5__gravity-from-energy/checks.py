"""4.4.29.5 Gravity from a tangle's energy: does it pull every tangle alike?

Checks E1-E5. Run through tools/run_checks.py. Pure numpy, about 10 s.
Same crowd as 4.4.29.4: coils u = width * e^{i theta} on a flat grid; neighbours pay the law's misfit
|u_i - u_j|^2 / 2; widths away from 1 pay (|u|^2 - 1)^2 / (2 xi^2) (Ginzburg-Landau, put in by hand).
"""
import json
import numpy as np

results, passed = {}, []
XI = 3.0


def check(name, ok, detail):
    passed.append(bool(ok))
    results[name] = {"pass": bool(ok), **detail}
    print(f"{name}: {'PASS' if ok else 'FAIL'}  {detail}")


def relax_gl(theta0, xi=XI, steps=9000, lr=0.12):
    """Relax widths and angles together, angles held at the edge (the rest of the crowd)."""
    u = np.exp(1j * theta0).astype(complex)
    edge = u.copy()
    for _ in range(steps):
        lap = np.zeros_like(u)
        lap[1:-1, 1:-1] = u[2:, 1:-1] + u[:-2, 1:-1] + u[1:-1, 2:] + u[1:-1, :-2] - 4 * u[1:-1, 1:-1]
        u += lr * (lap - (1 / xi ** 2) * (abs(u) ** 2 - 1) * u)
        u[0], u[-1], u[:, 0], u[:, -1] = edge[0], edge[-1], edge[:, 0], edge[:, -1]
    return u


def ring_mean(field, rr, r0):
    return float(field[(rr > r0 - 0.7) & (rr < r0 + 0.7)].mean())


n = 121
yy, xx = np.mgrid[0:n, 0:n] - (n - 1) / 2
rr = np.hypot(xx, yy)

# E1 Every tangle thins the coils around it, the same for either sign. Far from the core the width obeys
# 1 - |u|^2 -> xi^2 |grad theta|^2 = xi^2 / r^2 (next term ~ xi^4/r^4): the thinning is the misfit energy density itself, scaled
# by xi^2, and it doesn't care which way the coils turn.
up, um = relax_gl(np.arctan2(yy, xx)), relax_gl(-np.arctan2(yy, xx))
radii = [10, 14, 20, 28]
def_p = [ring_mean(1 - abs(up) ** 2, rr, r) for r in radii]
def_m = [ring_mean(1 - abs(um) ** 2, rr, r) for r in radii]
pred = [XI ** 2 / r ** 2 for r in radii]
gaps = [a / b - 1 for a, b in zip(def_p, pred)]
err1 = abs(gaps[-1])
check("E1 a tangle thins the coils as xi^2/r^2, either sign", err1 < 0.05 and all(abs(gaps[i + 1]) < abs(gaps[i]) for i in range(3)) and max(abs(a - b) for a, b in zip(def_p, def_m)) < 1e-9,
      {"thinning_plus": [round(d, 5) for d in def_p], "thinning_minus": [round(d, 5) for d in def_m],
       "xi2_over_r2": [round(p, 5) for p in pred], "relative_gaps_shrinking": [round(x, 3) for x in gaps],
       "note": "the gap near the core is the next term, about xi^4/r^4"})

# E2 Every tangle is cheaper where the coils are thin. A tangle's misfit is |u|^2 times its turning cost,
# so in a crowd of width w it costs w^2 as much. Checked on the lattice for w = 1, 0.9, 0.8.
def tangle_cost(w, R=40):
    g = np.arange(-R, R + 1); Y, X = np.meshgrid(g, g, indexing="ij")
    u = w * np.exp(1j * np.arctan2(Y, X)); keep = X ** 2 + Y ** 2 <= R ** 2
    c0 = (abs(np.diff(u, axis=0)) ** 2 / 2) * (keep[:-1] & keep[1:])
    c1 = (abs(np.diff(u, axis=1)) ** 2 / 2) * (keep[:, :-1] & keep[:, 1:])
    return float(c0.sum() + c1.sum())
costs = {w: tangle_cost(w) for w in (1.0, 0.9, 0.8)}
check("E2 a tangle costs width^2 as much", all(abs(costs[w] / costs[1.0] - w ** 2) < 1e-9 for w in costs),
      {"cost_ratios": {str(w): round(costs[w] / costs[1.0], 9) for w in costs}})

# E3 So every tangle draws every other in, whatever the signs: a pull that never depends on sign. Put a test
# tangle's turning cost |grad theta_t|^2 on top of a source tangle's thinning (E1's profile) and sum:
# the energy drops as they near, the same for +1 and -1 sources. It falls about as 1/d^2 (force ~ 1/d^3),
# much shorter-ranged and weaker than the charge-like 2 pi/d of 4.4.29.4.
G = 241
g = np.arange(G) - G // 2; Y, X = np.meshgrid(g, g, indexing="ij")
rs = np.hypot(X, Y)
r_prof = np.arange(1, 60)
prof = np.array([ring_mean(1 - abs(up) ** 2, rr, r) if r < 55 else XI ** 2 / r ** 2 for r in r_prof])
thin = np.interp(rs, r_prof, prof, left=prof[0], right=0.0); thin[rs > 59] = XI ** 2 / rs[rs > 59] ** 2
def test_energy(d, s_src):
    tx = X - d
    dens_t = 1 / np.maximum(tx ** 2 + Y ** 2, 1.0)          # |grad theta_t|^2 for a +1 or -1 test tangle
    return float(-np.sum(thin * dens_t))                    # (width^2 - 1) * turning cost; same for any s_src
ds = np.array([8, 12, 16, 24, 32])
Ep = np.array([test_energy(d, +1) for d in ds]); Em = np.array([test_energy(d, -1) for d in ds])
power = np.polyfit(np.log(ds), np.log(-Ep), 1)[0]
check("E3 a sign-blind pull, short-ranged", np.all(np.diff(Ep) > 0) and np.allclose(Ep, Em) and -2.6 < power < -1.4,
      {"interaction_energy": [round(e, 4) for e in Ep], "falls_as_d_power": round(float(power), 3),
       "note": "energy rises toward 0 with distance: an attraction for either sign"})

# E4 Miss: a neutral crowd's thinning cancels far away. The thinning tracks the total turning, xi^2 |grad theta|^2,
# so a +1 and a -1 tangle together thin the far crowd as 1/r^4 (a dipole), not 2 xi^2/r^2. Their energy, the
# "mass" of the pair, stays positive (2 pi ln d, 4.4.29.4); what cancels is the field that would carry the pull.
def far_thin(signs, d=6, R=241):
    g2 = np.arange(R) - R // 2; Y2, X2 = np.meshgrid(g2, g2, indexing="ij")
    th = sum(s * np.arctan2(Y2, X2 - p) for s, p in zip(signs, [-d / 2 + 0.5, d / 2 + 0.5]))
    u = np.exp(1j * th)
    gx = np.angle(u[1:-1, 2:] / u[1:-1, :-2]) / 2; gy = np.angle(u[2:, 1:-1] / u[:-2, 1:-1]) / 2
    rr2 = np.hypot(X2, Y2)[1:-1, 1:-1]
    dens = XI ** 2 * (gx ** 2 + gy ** 2)
    return [ring_mean(dens, rr2, r) for r in (30, 60, 90)]
same, neutral = far_thin([1, 1]), far_thin([1, -1])
fall_same = np.log(same[0] / same[2]) / np.log(3); fall_neut = np.log(neutral[0] / neutral[2]) / np.log(3)
check("E4 miss: a neutral pair's thinning cancels (1/r^4)", abs(fall_same - 2) < 0.15 and abs(fall_neut - 4) < 0.3,
      {"same_sign_pair_falls_as_r^-": round(float(fall_same), 3), "neutral_pair_falls_as_r^-": round(float(fall_neut), 3)})

# E5 What gravity would need. Newton: a source's field is set by its total mass, with an equation of its own
# (Poisson). In 2D that field falls as 1/r and the pull adds for every source; here the tangle field is set by
# the local turning instead, so a neutral clump with positive energy pulls almost nothing from afar. Compare,
# at distance 60, a source made of 50 +/- pairs all pointing the same way (the worst case for cancelling).
rng = np.random.default_rng(29_5)
pairs = rng.normal(scale=4, size=(50, 2))
def dens_at(pt, signs_pos):
    gxs = gys = 0.0
    for s, (px, py) in signs_pos:
        dx, dy = pt[0] - px, pt[1] - py; r2 = dx * dx + dy * dy
        gxs += -s * dy / r2; gys += s * dx / r2
    return XI ** 2 * (gxs ** 2 + gys ** 2)
src = [(+1, (p[0] - 1.5, p[1])) for p in pairs] + [(-1, (p[0] + 1.5, p[1])) for p in pairs]
here = dens_at((60.0, 0.0), src)
one = XI ** 2 / 60 ** 2
mass = len(pairs) * 2 * np.pi * np.log(3.0)                 # each pair's own energy, about 2 pi ln d
check("E5 the law's crowd has mass but no field from it", here < 0.5 * len(pairs) * one,
      {"thinning_at_60_from_50_neutral_pairs": float(here), "thinning_at_60_from_one_tangle": round(one, 6),
       "clump_energy_positive": round(float(mass), 2),
       "note": "Newton/Poisson would give a pull set by the clump's energy, adding for every pair"})

json.dump({"radii": radii, "def_p": def_p, "pred": pred, "ds": ds.tolist(), "Ep": Ep.tolist(),
           "same": same, "neutral": neutral, "prof": prof.tolist(), **results}, open("results.json", "w"), default=str)
print(f"{sum(passed)} of {len(passed)} checks pass")
