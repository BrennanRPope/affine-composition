"""Checks for 6.2.7, one polar pin per vortex. Every check is small (well under a second).

Groups: A the old view, one pin at the origin; B one pin per vortex; C two or three pins in tandem;
D pins in the law's letters; E pairs and the crowd's own pin; F the flow done pin by pin; G where pins stop helping.
Run through tools/run_checks.py. Numeric checks are evidence; proofs live in the Lean library.
"""
import time
import numpy as np
from pins import (PINS, SPINS, conj_velocity, velocity, turn_fraction, origin_series, turn, law, compose,
                  pin_of, run, pin_step, tracer_exact, pins_in_turn, pins_strang, GROUPINGS, numbers_needed, group_series,
                  inside_points)

results, times = [], []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


def ring(r, n=400):
    return r * np.exp(2j * np.pi * np.arange(n) / n)


def rel(a, b):
    return np.median(np.abs(a - b) / np.abs(b))


T0 = time.time()
radii = np.abs(PINS)
R_in, R_out = radii.min(), radii.max()

# ---------------- A. The old view: one pin at the origin ----------------
e_out = [rel(origin_series(ring(0.6), terms=M), conj_velocity(ring(0.6))) for M in (4, 16, 64)]
check("A1 outside the crowd (r = 0.6) the origin's series converges as terms are added",
      e_out[0] > e_out[1] > e_out[2] and e_out[2] < 1e-6, " ".join(f"{e:.1e}" for e in e_out))
e_in = [rel(origin_series(ring(0.35), terms=M), conj_velocity(ring(0.35))) for M in (4, 16, 64)]
check("A2 inside the crowd's ring (r = 0.35) the same series blows up instead: more terms, worse",
      e_in[0] < e_in[1] < e_in[2] and e_in[2] > 1e3, " ".join(f"{e:.1e}" for e in e_in))
z = ring(0.15)
taylor = np.zeros_like(z)
for n in range(40):
    taylor = taylor - np.sum(SPINS / PINS ** (n + 1)) / (2j * np.pi) * z ** n
check("A3 nearer the origin than every vortex (r = 0.15) a second, inside series is needed and works",
      rel(taylor, conj_velocity(z)) < 1e-6 and R_in > 0.15, f"{rel(taylor, conj_velocity(z)):.1e}")
check("A4 so one pin cuts the plane into rings, one more than the number of distinct vortex radii",
      len(np.unique(np.round(radii, 9))) + 1 == 7, f"radii {np.round(np.sort(radii), 3)}")
fo = np.mean(turn_fraction(ring(0.05), 0, velocity(ring(0.05))))
check("A5 near the origin, which is not a vortex, the flow is no turn about it: half its energy, by chance",
      abs(fo - 0.5) < 0.05, f"{fo:.3f}")

# ---------------- B. One pin per vortex ----------------
fr = [np.mean(turn_fraction(c + ring(0.02), c, velocity(c + ring(0.02)))) for c in PINS]
check("B1 near its own pin every vortex is a pure turn (turn share above 0.98 at distance 0.02)",
      min(fr) > 0.98, f"min {min(fr):.4f}")
fr2 = [np.mean(turn_fraction(c + ring(0.005), c, velocity(c + ring(0.005)))) for c in PINS]
check("B2 and the share goes to 1 as the pin is approached (distance 0.005)", min(fr2) > min(fr) and min(fr2) > 0.999,
      f"min {min(fr2):.5f}")
zz = np.concatenate([ring(0.35), ring(0.6), inside_points(800)])
check("B3 six pins, one number each, give the flow exactly everywhere (inside the crowd too)",
      np.max(np.abs(group_series(zz, *GROUPINGS["6 pins (one per vortex)"], terms=1) - conj_velocity(zz))
             / np.abs(conj_velocity(zz))) < 1e-12)
# viscous version: a crowd of Lamb-Oseen blobs sampled on a grid; find the pins from the data alone
core = 0.05
x = np.linspace(-0.7, 0.7, 281); X, Y = np.meshgrid(x, x, indexing="xy"); Z = X + 1j * Y
om = sum(g / (np.pi * core ** 2) * np.exp(-np.abs(Z - c) ** 2 / core ** 2) for c, g in zip(PINS, SPINS))
a = np.abs(om)
peak = (a > 0.2 * a.max())
for dx in (-1, 0, 1):
    for dy in (-1, 0, 1):
        if dx or dy:
            peak &= a >= np.roll(np.roll(a, dx, 0), dy, 1)
found = Z[peak]
err = max(np.min(np.abs(found - c)) for c in PINS)
check("B4 viscous blobs: the pins can be found from the vorticity data alone (peaks), within one grid step",
      len(found) == 6 and err <= (x[1] - x[0]), f"{len(found)} found, worst miss {err:.4f}")
spins_found = np.array([om[np.abs(Z - p) < 3 * core].sum() * (x[1] - x[0]) ** 2 for p in found])
zt = ring(0.6)
check("B5 and the found pins with their measured spins rebuild the flow outside the cores to 0.1%",
      rel(conj_velocity(zt, pins=found, spins=spins_found), conj_velocity(zt, core=core)) < 1e-3,
      f"{rel(conj_velocity(zt, pins=found, spins=spins_found), conj_velocity(zt, core=core)):.1e}")

# ---------------- C. Two or three pins in tandem ----------------
far = {k: numbers_needed(ring(1.5, 360), *v) for k, v in GROUPINGS.items()}
near = {k: numbers_needed(ring(0.6, 360), *v) for k, v in GROUPINGS.items()}
check("C1 far away (r = 1.5) every view works; one pin needs 6 numbers for 0.1%",
      all(v is not None for v in far.values()) and far["1 pin (the origin)"] == 6, str(list(far.values())))
check("C2 just outside the crowd (r = 0.6) two or three pins at group centres need MORE numbers than one",
      near["2 pins"] > near["1 pin (the origin)"] and near["3 pins"] > near["1 pin (the origin)"],
      str(list(near.values())))
check("C3 and only one pin per vortex gets there with one number per vortex", near["6 pins (one per vortex)"] == 6)
zi = inside_points(1200)
ins = {k: numbers_needed(zi, *v, top=30) for k, v in GROUPINGS.items()}
check("C4 between the vortices no grouped view converges at all; one pin per vortex is exact",
      [ins[k] is None for k in list(GROUPINGS)[:3]] == [True] * 3 and ins["6 pins (one per vortex)"] == 6,
      str(list(ins.values())))

# ---------------- D. Pins in the law's letters ----------------
c = 0.3 + 0.2j; k = -1 / c
f, g = turn(0.7, c), turn(-1.9, c)
check("D1 a turn about pin c is a law element: a = b, slope m = 1 + k·a with k = -1/c (wall = pin)",
      abs(1 + k * f[1] - f[0]) < 1e-15 and abs(pin_of(f) - (-1 / k)) < 1e-15)
check("D2 two turns about the same pin compose by the law a + b + k·ab, and the angles add",
      abs(compose(f, g)[1] - law(f[1], g[1], k)) < 1e-15 and abs(compose(f, g)[0] - np.exp(1j * (0.7 - 1.9))) < 1e-15)
c1, c2 = 0.3 + 0.1j, -0.2 + 0.25j
f, g = turn(0.4, c1), turn(1.1, c2)
gap = compose(f, g)[1] - compose(g, f)[1]
check("D3 turns about different pins don't commute; the gap is a shift (1-m1)(1-m2)(c1-c2), zero iff the pins meet",
      abs(gap - (1 - f[0]) * (1 - g[0]) * (c1 - c2)) < 1e-15 and abs(compose(f, g)[0] - compose(g, f)[0]) < 1e-15,
      f"|gap| {abs(gap):.4f}")
errs = [abs(pin_of(compose(turn(2 * e, c1), turn(e, c2))) - (2 * c1 + c2) / 3) for e in (1e-2, 1e-3, 1e-4)]
check("D4 small turns about two pins make one turn about the angle-weighted mean pin (error falls with the angle)",
      errs[0] > errs[1] > errs[2] and errs[2] < 1e-4, " ".join(f"{e:.1e}" for e in errs))
check("D5 equal and opposite turns have no pin left: a pure shift, slope 1, the law's k = 0 (plain adding)",
      pin_of(compose(turn(0.5, c1), turn(-0.5, c2))) is None)

# ---------------- E. Pairs and the crowd's own pin ----------------
z0 = np.array([0.5 + 0j, -0.5 + 0j])
P = 4 * np.pi ** 2 * 1.0 ** 2 / 2.0
path = run(z0, np.array([1.0, 1.0]), P, 400)
check("E1 a same-spin pair circles its mean pin and is back after 4π²d²/(Γ1+Γ2)",
      np.abs(path[-1] - z0).max() < 1e-7 and np.ptp(np.abs(path[:, 0] - path[:, 1])) < 1e-9,
      f"miss {np.abs(path[-1] - z0).max():.1e}")
path = run(z0, np.array([1.0, -1.0]), 1.0, 200)
v = path[-1] - path[0]
check("E2 an opposite-spin pair has its pin at infinity and travels straight at Γ/(2πd)",
      np.allclose(v, v[0]) and abs(abs(v[0]) - 1 / (2 * np.pi)) < 1e-12 and abs(v[0].real) < 1e-12)
path = run(PINS, SPINS, 3.0, 1500)
cv = path @ SPINS / SPINS.sum()
check("E3 the whole crowd's mean pin (centre of vorticity) does not move while the vortices do",
      np.abs(cv - cv[0]).max() < 1e-12 and np.abs(path[-1] - path[0]).max() > 0.1, f"drift {np.abs(cv - cv[0]).max():.1e}")

# ---------------- F. The flow done pin by pin ----------------
p0 = np.array([0.7 + 0.1j, -0.6 - 0.5j, 0.1 + 0.9j, 0.0 + 0.0j])
lie, strang = [], []
for h in (0.04, 0.02, 0.01):
    ex = tracer_exact(p0, PINS, SPINS, h, sub=32)
    lie.append(np.abs(pins_in_turn(p0, PINS, SPINS, h) - ex).max())
    strang.append(np.abs(pins_strang(p0, PINS, SPINS, h) - ex).max())
check("F1 one pin after another (each turning the tracer about itself) misses by h² per step",
      all(3.6 < lie[i] / lie[i + 1] < 4.4 for i in range(2)), " ".join(f"{e:.1e}" for e in lie))
check("F2 forward then back through the pins (Strang) misses by h³ per step",
      all(7.0 < strang[i] / strang[i + 1] < 9.0 for i in range(2)), " ".join(f"{e:.1e}" for e in strang))
p = np.array([0.7 + 0.1j]); h = 0.004
sw = pin_step(pin_step(p, PINS[1], SPINS[1], h), PINS[0], SPINS[0], h) - pin_step(pin_step(p, PINS[0], SPINS[0], h), PINS[1], SPINS[1], h)
def v1(q): return velocity(q, pins=PINS[:1], spins=SPINS[:1])
def v2(q): return velocity(q, pins=PINS[1:2], spins=SPINS[1:2])
def D(vf, q, w, e=1e-6): return (vf(q + e * w) - vf(q - e * w)) / (2 * e)
bracket = D(v1, p, v2(p)) - D(v2, p, v1(p))
check("F3 swapping two pins' order moves the tracer by h² times the bracket of their flows",
      abs(sw[0] / h ** 2 - bracket[0]) / abs(bracket[0]) < 0.01, f"{abs(sw[0] / h ** 2 - bracket[0]) / abs(bracket[0]):.4f}")
a1 = SPINS[0] * h / (2 * np.pi * abs(p[0] - PINS[0]) ** 2); a2 = SPINS[1] * h / (2 * np.pi * abs(p[0] - PINS[1]) ** 2)
rigid = (1 - np.exp(1j * a1)) * (1 - np.exp(1j * a2)) * (PINS[0] - PINS[1])
check("F4 the law-letter gap (D3, angles frozen at the tracer) carries 95-100% of that swap; the rest is shear",
      0.95 < abs(rigid) / abs(sw[0]) < 1.0, f"{abs(rigid) / abs(sw[0]):.3f}")

# ---------------- G. Where pins stop helping ----------------
eps = 1e-9
def growth(n, T=20.0, steps=4000):
    za = PINS[:n].copy(); zb = za.copy(); zb[0] += eps
    pa, pb = run(za, SPINS[:n], T, steps), run(zb, SPINS[:n], T, steps)
    return np.abs(pa[-1] - pb[-1]).max() / eps
g2, g6 = growth(2), growth(6)
check("G1 a pair's nudge grows only slowly (its pins keep it on circles)", g2 < 50, f"x{g2:.0f}")
check("G2 the six-vortex crowd's nudge grows ten-thousandfold by t = 20: pins describe each moment, not the future",
      g6 > 1e4, f"x{g6:.0f}")

print(f"\n{sum(results)} of {len(results)} checks pass")
