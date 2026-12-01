"""4.4.29.4 A crowd of coils: empty space, tangles, and the pull between them.

Checks K1-K6. Run through tools/run_checks.py. Pure numpy, a few seconds.
Each coil is the law's arrow at k = i, u = width * e^{i theta}, one per site of a square grid (a 2D crowd).
Neighbouring coils pay the law's misfit 1 - Re(u_i conj(u_j)) = |u_i - u_j|^2 / 2 (unit widths): the cost of
composing one coil with the other's undo. With unit widths this is the XY model; with free widths it is
Ginzburg-Landau. All of the physics here is known (Kosterlitz-Thouless; Ginzburg-Landau; Volovik).
"""
import json
import numpy as np

rng = np.random.default_rng(29_4)
results, passed = {}, []


def check(name, ok, detail):
    passed.append(bool(ok))
    results[name] = {"pass": bool(ok), **detail}
    print(f"{name}: {'PASS' if ok else 'FAIL'}  {detail}")


def misfit(th):                        # sum over neighbour pairs of 1 - cos(theta_i - theta_j)
    return float(np.sum(1 - np.cos(np.diff(th, axis=0))) + np.sum(1 - np.cos(np.diff(th, axis=1))))


def relax(th, steps, lr=0.2, fixed_edge=True):
    th = th.copy()
    for _ in range(steps):
        f = np.zeros_like(th)
        d0 = np.sin(np.diff(th, axis=0)); d1 = np.sin(np.diff(th, axis=1))
        f[:-1] += d0; f[1:] -= d0; f[:, :-1] += d1; f[:, 1:] -= d1
        if fixed_edge:
            f[0] = f[-1] = 0; f[:, 0] = f[:, -1] = 0
        th += lr * f
    return th


def winding(th, i0, i1, j0, j1):       # turns of the coils counted round a square loop
    loop = np.concatenate([th[i0, j0:j1], th[i0:i1, j1], th[i1, j1:j0:-1], th[i1:i0:-1, j0]])
    d = np.angle(np.exp(1j * np.diff(np.append(loop, loop[0]))))
    return float(d.sum() / (2 * np.pi))


N = 64
yy, xx = np.mgrid[0:N, 0:N] - (N - 1) / 2

# K1 Aligned coils are empty space. Lining every coil up costs nothing and is the lowest state; a random
# small jiggle always costs, and a long, gentle ripple costs almost nothing (cost ~ k^2): waves can run
# through the aligned crowd without a gap.
aligned = np.full((N, N), 0.7)
jig = [misfit(aligned + 0.1 * rng.normal(size=(N, N))) for _ in range(20)]
ripple = [misfit(0.2 * np.sin(2 * np.pi * kk * xx / N)) for kk in (1, 2, 4)]
check("K1 aligned coils: lowest, uniform, waves cost ~k^2", misfit(aligned) == 0 and min(jig) > 0
      and abs(ripple[1] / ripple[0] - 4) < 0.1 and abs(ripple[2] / ripple[1] - 4) < 0.2,
      {"aligned_cost": misfit(aligned), "smallest_jiggle_cost": round(min(jig), 3),
       "ripple_cost_ratios_k2_over_k1_k4_over_k2": [round(ripple[1] / ripple[0], 3), round(ripple[2] / ripple[1], 3)]})

# K2 A misaligned spot with no net turn is not matter: it relaxes away.
bump = 2.5 * np.exp(-(xx ** 2 + yy ** 2) / 30)
b_end = relax(bump, 3000)
check("K2 an untangled spot smooths away", misfit(b_end) < 0.01 * misfit(bump) and abs(winding(b_end, 8, 55, 8, 55)) < 1e-9,
      {"cost_start": round(misfit(bump), 3), "cost_end": round(misfit(b_end), 5), "winding": round(winding(b_end, 8, 55, 8, 55), 9)})

# K3 A tangle is stuck. Coils that turn once going round a point (a vortex, winding 1) keep that turn
# under the same relaxation: the winding on any loop round the core is a whole number and can't change
# smoothly. Its cost grows as pi ln(R/a) with the crowd's size R: a long-range tail, set by the turn count
# (the same count that was charge on 4.4.29.3).
vort = np.arctan2(yy, xx)
v_end = relax(vort + 0.6 * np.exp(-(xx ** 2 + yy ** 2) / 40) * np.sin(3 * np.arctan2(yy, xx)), 3000)
w_loops = [winding(v_end, c, N - 1 - c, c, N - 1 - c) for c in (4, 16, 26)]
def disc_cost(R, n=1, a=1.0):
    g = np.arange(-R, R + 1)
    Y, X = np.meshgrid(g, g, indexing="ij")
    th = n * np.arctan2(Y, X)
    keep = (X ** 2 + Y ** 2) <= R ** 2
    c0 = (1 - np.cos(np.diff(th, axis=0))) * (keep[:-1] & keep[1:])
    c1 = (1 - np.cos(np.diff(th, axis=1))) * (keep[:, :-1] & keep[:, 1:])
    return c0.sum() + c1.sum()
Rs = np.array([20, 40, 80, 160])
cost = np.array([disc_cost(R) for R in Rs])
slope3 = np.polyfit(np.log(Rs), cost, 1)[0]
check("K3 a tangle stays; its cost grows as pi ln R", all(abs(w - 1) < 1e-9 for w in w_loops) and abs(slope3 - np.pi) < 0.05,
      {"winding_on_three_loops": [round(w, 9) for w in w_loops], "cost_vs_lnR_slope": round(float(slope3), 4), "pi": round(np.pi, 4)})

# K4 Two tangles pull or push, as 1/d. A +1 and a -1 tangle cost 2 pi ln d (plus a constant): they attract
# with force 2 pi / d. Two +1 tangles cost less the farther apart they are: they repel. In a flat crowd the
# pull falls as 1/d because the misfit spreads round a circle; that is the 2D version of 1/r^2.
G = 401
g = np.arange(G) - G // 2
Y, X = np.meshgrid(g, g, indexing="ij")
def pair_cost(d, s2):
    th = np.arctan2(Y, X - d / 2 - 0.5) + s2 * np.arctan2(Y, X + d / 2 - 0.5)
    return misfit(th)
ds = np.array([8, 16, 32, 64])
opp = np.array([pair_cost(d, -1) for d in ds]); same = np.array([pair_cost(d, +1) for d in ds])
slope4 = np.polyfit(np.log(ds), opp, 1)[0]
check("K4 opposite tangles attract, like ones repel, force ~ 1/d", abs(slope4 - 2 * np.pi) < 0.3 and np.all(np.diff(same) < 0),
      {"opposite_cost_vs_ln_d_slope": round(float(slope4), 3), "two_pi": round(2 * np.pi, 3),
       "like_pair_costs": [round(float(c), 2) for c in same]})

# K5 Gravity test, negative. The pull depends on the sign of the turn, as charges do: a far clump of 400
# tangles of one sign pulls 400 times as hard as one, but a clump of mixed signs mostly cancels, while gravity always adds.
# What every tangle shares is a positive misfit energy around it, falling as 1/r^2 with distance whatever
# its sign. If that energy pulled (as general relativity says energy does), all tangles would attract
# alike; the law's misfit alone doesn't make it pull.
Mc = 400
clump = rng.normal(scale=5, size=(Mc, 2)) + np.array([200.0, 0.0]); sgn = rng.choice([-1, 1], size=Mc)
rc = np.hypot(clump[:, 0], clump[:, 1])
pull = lambda s_: np.linalg.norm(np.sum(s_[:, None] * clump / rc[:, None] ** 2, axis=0) * 2 * np.pi)   # on a + test tangle at 0
f_same, f_mixed = pull(np.ones(Mc)), pull(sgn)
uu = np.exp(1j * vort)
gx = np.angle(uu[:, 2:] / uu[:, :-2])[1:-1] / 2; gy = np.angle(uu[2:] / uu[:-2])[:, 1:-1] / 2
dens = gx ** 2 + gy ** 2
rr = np.hypot(xx, yy)[1:-1, 1:-1]
ring = lambda r0: dens[(rr > r0 - 1) & (rr < r0 + 1)].mean()
d_ratio = ring(8) / ring(16)
check("K5 miss: the pull is charge-like, not gravity-like", f_mixed < 0.2 * f_same and abs(d_ratio - 4) < 0.4,
      {"clump_of_400_same_sign_pull": round(float(f_same), 3), "clump_of_400_mixed_sign_pull": round(float(f_mixed), 3),
       "misfit_density_ratio_r8_over_r16": round(float(d_ratio), 3), "note": "energy density ~ 1/r^2 for either sign"})

# K6 The width dial sets the tangle's size. Free the widths (u = width e^{i theta}) with cost
# |grad u|^2 + (1/(2 xi^2)) (|u|^2 - 1)^2 (Ginzburg-Landau). A coil can't point anywhere at the centre of a
# tangle, so its width must drop to zero there; it recovers over the length xi. Double xi and the core doubles.
def gl_core(xi, n=72, steps=6000, lr=0.12):
    yy2, xx2 = np.mgrid[0:n, 0:n] - (n - 1) / 2
    u = np.exp(1j * np.arctan2(yy2, xx2)).astype(complex)
    edge = u.copy()
    for _ in range(steps):
        lap = np.zeros_like(u)
        lap[1:-1, 1:-1] = u[2:, 1:-1] + u[:-2, 1:-1] + u[1:-1, 2:] + u[1:-1, :-2] - 4 * u[1:-1, 1:-1]
        u += lr * (lap - (1 / xi ** 2) * (abs(u) ** 2 - 1) * u)
        u[0], u[-1], u[:, 0], u[:, -1] = edge[0], edge[-1], edge[:, 0], edge[:, -1]
    rr2 = np.hypot(xx2, yy2)
    prof = np.array([abs(u)[(rr2 > r0 - 0.5) & (rr2 < r0 + 0.5)].mean() for r0 in range(1, 30)])
    half = 1 + np.argmax(prof > 0.5) - 1 + (0.5 - prof[np.argmax(prof > 0.5) - 1]) / (prof[np.argmax(prof > 0.5)] - prof[np.argmax(prof > 0.5) - 1])
    return float(abs(u)[n // 2 - 1:n // 2 + 1, n // 2 - 1:n // 2 + 1].mean()), float(half), prof
c2, h2, p2 = gl_core(2.0); c4, h4, p4 = gl_core(4.0)
check("K6 the width dial sets the tangle's size", c2 < 0.3 and c4 < 0.3 and 1.7 < h4 / h2 < 2.3,
      {"width_at_core_xi2_xi4": [round(c2, 3), round(c4, 3)], "half_width_radius_xi2_xi4": [round(h2, 3), round(h4, 3)],
       "ratio": round(h4 / h2, 3)})

json.dump({"vortex_relaxed": v_end.tolist(), "bump_start": bump.tolist(), "Rs": Rs.tolist(), "cost_R": cost.tolist(),
           "ds": ds.tolist(), "opp": opp.tolist(), "same": same.tolist(), "prof_xi2": p2.tolist(), "prof_xi4": p4.tolist(),
           **results}, open("results.json", "w"), default=str)
print(f"{sum(passed)} of {len(passed)} checks pass")
