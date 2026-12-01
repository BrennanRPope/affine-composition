"""Checks for page 4.4.25: can one cell of the self-writing log be the length unit?
Run through the repo's runner: python3 tools/run_checks.py (or python3 checks.py in this folder)."""
import numpy as np
import cellunit as cu

results = []
def check(name, ok, detail):
    results.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")

rng = np.random.default_rng(20261201)

# ---------------------------------------------------------------- W: the 1+1 log, waves don't see the cell
N, T, k = 64, 40, 0.7
i = np.arange(N)
f = 1 + 0.3 * rng.standard_normal(N) ** 2          # random lifts, any shape, even one cell wide
g = 1 + 0.3 * rng.standard_normal(N) ** 2
lift = lambda t: f[(i - t) % N] * g[(i + t) % N]
L = lambda t: (lift(t) - 1) / k                     # values with these lifts
rows = cu.write_log_1d(k, L(0), L(1), T)
miss = max(np.max(np.abs(1 + k * rows[t] - lift(t)) / lift(t)) for t in range(T + 1))
check("W1 the 1+1 log run by the law itself carries any shape at one cell per tick with no change, even a shape one cell wide",
      miss < 1e-9, f"lift(i, t) = f(i - t)·g(i + t) to {miss:.1e} over {T} ticks on {N} cells with random f, g (k = {k})")

kap = np.linspace(0.01, np.pi - 0.01, 400)
w = cu.dispersion_1d(kap)
check("W2 every wavelength moves at exactly one cell per tick (cos ω = cos κ), so no wave can measure the cell's size",
      np.max(np.abs(w / kap - 1)) < 1e-12, f"max |speed - 1| = {np.max(np.abs(w / kap - 1)):.0e} over κ in (0, π), down to two cells per wave")

# ---------------------------------------------------------------- P: the cell is a patch of spacetime
etas = np.linspace(-4, 4, 81)
shapes = np.array([cu.cell_shape(e) for e in etas])
area_miss = np.max(np.abs(shapes[:, 0] - 2))
tau_miss = np.max(np.abs(shapes[:, 1] - 2))
check("P1 seen from a moving frame (rapidity η), a cell keeps its spacetime area and its tip-to-tip proper time while its time height and its width change",
      area_miss < 1e-12 and tau_miss < 1e-12 and shapes[-1, 3] < 0.04 and shapes[-1, 2] > 50,
      f"area 2 to {area_miss:.0e}, proper time 2 to {tau_miss:.0e}; at η = 4 width {shapes[-1, 3]:.3f} cells, height {shapes[-1, 2]:.1f} ticks (Lean: CellUnit.patch_kept)")

tau, n = 40, 4000
def lattice_stats(eta):
    U, V = tau * np.exp(eta), tau * np.exp(-eta)
    ou, ov = rng.uniform(0, 2, n), rng.uniform(0, 2, n)
    c = (np.floor((ou + U) / 2) - np.floor(ou / 2)) * (np.floor((ov + V) / 2) - np.floor(ov / 2))
    return c.mean() / (tau * tau / 4), c.std() / (tau * tau / 4)
stats = {e: lattice_stats(e) for e in (0, 1, 2, 4, 5)}
pois = np.array([cu.count_sprinkle_in_diamond(tau, 4, rng) for _ in range(n)])
pois_scatter = pois.std() / pois.mean()
check("P2 counting cells in a causal diamond gives its spacetime area in every frame; a grid's scatter grows with the boost, random events (causal sets) scatter the same in every frame",
      all(abs(m - 1) < 4 * sd / np.sqrt(n) + 0.01 for m, sd in stats.values()) and stats[0][1] == 0 and stats[1][1] > 0.06 and stats[4][1] > 1 and abs(pois_scatter - 0.05) < 0.01,
      "mean count / area (exact on average over where the diamond sits): " + ", ".join(f"η={e}: {m:.3f}" for e, (m, _) in stats.items())
      + "; grid scatter: " + ", ".join(f"η={e}: {s:.0%}" for e, (_, s) in stats.items())
      + f"; random events at η=4: {pois_scatter:.0%} (Poisson, 1/√N = 5%)")

# ---------------------------------------------------------------- D: more space directions
dirs = {2: ([1, 0], [1, 1], [2, 1]), 3: ([1, 0, 0], [1, 1, 1], [1, 1, 0])}
lines, ok = [], True
for d, ds in dirs.items():
    c0 = 1 / np.sqrt(d)
    long = cu.phase_speed(1e-4, ds[0]) / c0 - 1
    for dv in ds:
        got = cu.phase_speed(0.3, dv) / c0 - 1
        pred = cu.predicted_anisotropy(0.3, dv)
        ok &= abs(got - pred) < 0.02 * max(abs(pred), 1e-4) or abs(got) < 1e-12
        lines.append(f"{d}D {tuple(dv)}: {got:+.2e} (predicted {pred:+.2e})")
    ok &= abs(long) < 1e-8
check("D1 with 2 or 3 space directions the log needs a d-th root of the composed neighbours; long waves move at 1/√d cell per tick, short ones at a speed that depends on direction",
      ok, "phase speed / (1/√d) - 1 at κ = 0.3 rad per cell: " + "; ".join(lines) + "; exact along the body diagonals")

fields, c = cu.point_source_2d(7)
F7 = fields[7]
axis, diag, beyond = F7[c + 6, c], F7[c + 3, c + 3], F7[c + 4, c + 4]
nz = np.argwhere(np.array(F7 != 0))
l1 = np.max(np.abs(nz - c).sum(axis=1))
light = 6 / np.sqrt(2)
check("D2 a signal on the 2-D grid fills a diamond, not a circle: along the axes it outruns long-wave light by √2, along the diagonals it stops exactly at the light circle",
      axis != 0 and diag != 0 and beyond == 0 and l1 == 6,
      f"6 ticks from one cell: value at (6, 0) = {axis}, at (3, 3) = {diag}, at (4, 4) = {beyond}; farthest |i| + |j| = {l1}; light circle radius {light:.2f} (Lean: CellUnit.reach_axis, reach_diag, stop_diag)")

E_GeV, travel_s = 31.0, 7.3e9 * 3.156e7          # GRB 090510's highest photon; lookback time near z = 0.9
dv_max = (E_GeV / cu.E_P_GEV) ** 2 * (1 - 1 / 3) / 24
even = np.max(np.abs(cu.dispersion_nd(np.array([[0.4, 0.1, -0.2]])) - cu.dispersion_nd(np.array([[-0.4, -0.1, 0.2]]))))
E_qg2 = cu.E_P_GEV * np.sqrt(24 / (1 - 1 / 3))
check("D3 at the Planck size the grid's speed error is quadratic in energy (no linear term) and far too small to see in gamma-ray bursts",
      even < 1e-15 and dv_max < 1e-36 and E_qg2 > 1e19,
      f"ω(-κ) = ω(κ) to {even:.0e}; worst speed error at {E_GeV:.0f} GeV {dv_max:.1e}, delay {dv_max * travel_s:.0e} s over {travel_s:.1e} s; quadratic scale {E_qg2:.1e} GeV (bursts bound the quadratic scale only near 1e11 GeV)")

# ---------------------------------------------------------------- I: information
cross = {}
for d, slices in ((3, 2), (2, 2), (3, 1)):
    Rs = np.linspace(0.01, 5, 50000)
    over = cu.free_values_ball(Rs, d, slices) > cu.black_hole_entropy(Rs, d)
    cross[(d, slices)] = Rs[np.argmax(over)]
check("I1 one free value per Planck cell holds more than a black hole of the same size can, for any region past a fraction of a cell",
      abs(cross[(3, 2)] - 3 / 8) < 1e-3 and abs(cross[(2, 2)] - 1 / 4) < 1e-3 and abs(cross[(3, 1)] - 3 / 4) < 1e-3,
      f"crossover radius in Planck lengths: 3+1 with the log's two starting slices {cross[(3, 2)]:.3f} (3/8), 2+1 {cross[(2, 2)]:.3f} (1/4), 3+1 one slice {cross[(3, 1)]:.3f} (3/4); a 1 m ball holds {cu.free_values_ball(1 / cu.L_P, 3, 2) / cu.black_hole_entropy(1 / cu.L_P, 3):.1e} times too many")

# ---------------------------------------------------------------- S: what fixes the size
a, b, lam = rng.standard_normal(100), rng.standard_normal(100), 3.7
dial_miss = np.max(np.abs(lam * cu.law(0.6, a, b) - cu.law(0.6 / lam, lam * a, lam * b)))
check("S1 neither the log nor the law fixes a size: the log's rule has no step in it (only cell = tick, the speed), and the dial rescales away (λ·(a ∘ₖ b) = λa ∘_{k/λ} λb)",
      dial_miss < 1e-12 and abs(cu.L_P / cu.T_P - cu.C) < 1e-6,
      f"rescale miss {dial_miss:.0e}; the size needs ħ and G: ℓ_P = √(ħG/c³) = {cu.L_P:.4e} m, t_P = {cu.T_P:.4e} s, ℓ_P/t_P = c")

pred, obs = cu.sorkin_lambda()
check("S2 if the cell is a spacetime volume, counting cells gives the cosmological constant's size (Sorkin's everpresent Λ ~ 1/√N, known)",
      0.3 < pred / obs < 3,
      f"Λ·ℓ_P² predicted ~ {pred:.2e}, observed {obs:.2e} (ratio {pred / obs:.2f}); a length unit alone gives no such count")

n_pass = sum(ok for _, ok in results)
print(f"\n{n_pass}/{len(results)} checks pass")
if n_pass != len(results):
    raise SystemExit(1)
