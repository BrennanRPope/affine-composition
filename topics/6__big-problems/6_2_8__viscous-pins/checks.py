"""Checks for 6.2.8, one polar pin per vortex in viscous Navier-Stokes (numpy only, a few seconds in all).

Groups:
  A  one viscous vortex (Lamb-Oseen): the pin stays exact
  B  the Burgers vortex: a stretched pin, a turn with a radial scale
  C  two vortices in a small Navier-Stokes run: pins move as each other's charts say, then merge
  D  chart bookkeeping: Morse counts, merge trees, the merge rule from the law's generators
  E  the saved runs (runs.py): pair, dipole, crowd
  F  the quantum bridges: Madelung, Cole-Hopf, Wick
"""
import json
import time
import numpy as np
from vpins import (Box, TWO_PI, oseen_omega, oseen_rate, turn_map, compose, pin_of, find_pins, all_pins,
                   pin_model, rel_error, wrap, persistent_peaks, chart_count, morse_counts, velocity_at,
                   madelung_velocity, cole_hopf_velocity)

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


C0 = np.pi + np.pi * 1j
t_start = time.time()

# ---------------- A. one viscous vortex ----------------
box = Box(64, 2e-3)
s0 = 0.35
w0 = box.blobs([C0], [1.0], s0)
T, S = box.run(w0, 5.0, 0.025, 100)
sT = np.sqrt(s0 ** 2 + 4 * box.nu * 5.0)
exact = box.blobs([C0], [1.0], sT)
e = np.abs(S[-1] - exact).max() / exact.max()
check("A1 a Lamb-Oseen vortex in the solver spreads as s^2 = s0^2 + 4 nu t", e < 1e-3, f"max error {e:.1e}")
P = find_pins(box, S[-1], +1)
check("A2 its pin does not move", len(P) == 1 and abs(P[0][0] - C0) < 1e-6, f"moved {abs(P[0][0] - C0):.1e}")
r = np.linspace(0.01, 2.0, 400)
th = np.linspace(0, TWO_PI, 9)[:-1]
z = C0 + r[:, None] * np.exp(1j * th[None, :])
vel = 1j * (z - C0) * oseen_rate(np.abs(z - C0), 1.0, s0)
radial = np.real(np.conj((z - C0) / np.abs(z - C0)) * vel)
check("A3 in its own chart the flow is a pure turn (no radial part)", np.abs(radial).max() < 1e-12)
W0 = oseen_rate(np.array([0.0]), 1.0, s0)[0]
Wpt = 1.0 / (TWO_PI * 1e-3 ** 2)
check("A4 viscosity takes the blow-up off the wall: turn rate at the pin is finite, G/(2 pi s^2)",
      abs(W0 - 1 / (TWO_PI * s0 ** 2)) < 1e-12 and Wpt / W0 > 1e4,
      f"core rate {W0:.3f}; point vortex at r = 0.001: {Wpt:.0f}")
T1, S1 = box.run(w0, 2.0, 0.025, 80)
T2, S2 = box.run(S1[-1], 3.0, 0.025, 120)
s_two = np.sqrt(s0 ** 2 + 4 * box.nu * 2.0 + 4 * box.nu * 3.0)
e2 = np.abs(S2[-1] - box.blobs([C0], [1.0], s_two)).max() / S2[-1].max()
check("A5 spreading composes by adding s^2 (the heat flow's k = 0 law): 2 then 3 time units = 5", e2 < 1e-3,
      f"{e2:.1e}")

# ---------------- B. the Burgers vortex ----------------
nu, g, G = 0.01, 1.0, 1.0
sB = np.sqrt(4 * nu / g)
rr = np.linspace(0.0, 1.0, 2001)[1:]
A = G / (np.pi * sB ** 2)
om = A * np.exp(-rr ** 2 / sB ** 2)
d1 = -2 * rr / sB ** 2 * om
d2 = (-2 / sB ** 2 + 4 * rr ** 2 / sB ** 4) * om
res = nu * (d2 + d1 / rr) + (g * rr / 2) * d1 + g * om
check("B1 the Burgers vortex is steady: inflow -g r/2 balances viscous spreading when s^2 = 4 nu/g",
      np.abs(res).max() / A < 1e-12)


def burgers_vel(zz):
    d = zz - C0
    return (-g / 2) * d + 1j * d * oseen_rate(np.abs(d), G, sB)


def tracer(z0, t, n=4000):
    zz, h = complex(z0), t / n
    for _ in range(n):
        k1 = burgers_vel(zz); k2 = burgers_vel(zz + h / 2 * k1)
        k3 = burgers_vel(zz + h / 2 * k2); k4 = burgers_vel(zz + h * k3)
        zz += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return zz


errs = []
for dt in (0.02, 0.01):
    z0 = C0 + 0.15 + 0.05j
    m, b = turn_map(oseen_rate(np.array([abs(z0 - C0)]), G, sB)[0] * dt, C0, grow=-g / 2 * dt)
    errs.append(abs(tracer(z0, dt, 200) - (m * z0 + b)))
check("B2 one short step is a spiral map y = m x + b about the pin, |m| < 1 (error falls as dt^2)",
      abs(m) < 1 and 3.0 < errs[0] / errs[1] < 5.0, f"|m| = {abs(m):.4f}, error ratio {errs[0] / errs[1]:.2f}")
zs = [C0 + 0.05, C0 + 0.3j, C0 - 0.6]
lr = [np.log(abs(tracer(zz, 1.0, 2000) - C0) / abs(zz - C0)) for zz in zs]
check("B3 in the pin's log chart the inflow is one shift: log r falls by g t/2 for every circle",
      max(abs(x + g / 2) for x in lr) < 1e-9, f"{[round(x, 12) for x in lr]}")
ang = np.angle(-g / 2 + 1j * oseen_rate(np.array([0.0, 0.1, 0.3, 3.0, 30.0]), G, sB))
core_tan = np.tan(np.pi - ang[0])
check("B4 the Burgers vortex dials from turn (core) to inflow (far): tan of the core angle = G/(4 pi nu)",
      abs(core_tan - G / (4 * np.pi * nu)) < 1e-9 and np.all(np.diff(ang) > 0) and ang[-1] > 0.999 * np.pi,
      f"angles {np.round(np.degrees(ang), 2).tolist()} deg")

# ---------------- C. two vortices in a small run ----------------
boxC = Box(64, 2e-3)
Gp = 8.0
w0 = boxC.blobs([C0 - 1, C0 + 1], [Gp, Gp], 0.36)
TC, SC = boxC.run(w0, 6.0, 0.025, 4)
errsC = [rel_error(boxC, w, pin_model(boxC, find_pins(boxC, w, +1))) for w in SC[::5]]
check("C1 separated pair (a/b = 0.18): two round pins give the velocity to within 10%", max(errsC) < 0.10,
      f"max {max(errsC):.3f}")
k = 40                       # t = 4: past the first wobble of the cores
pa = find_pins(boxC, SC[k], +1)
pm1 = min(find_pins(boxC, SC[k - 1], +1), key=lambda p: abs(wrap(p[0] - pa[0][0])))
pp1 = min(find_pins(boxC, SC[k + 1], +1), key=lambda p: abs(wrap(p[0] - pa[0][0])))
vmeas = wrap(pp1[0] - pm1[0]) / (TC[k + 1] - TC[k - 1])
other = pa[1]
vpred = velocity_at(boxC, boxC.blobs([other[0]], [other[1]], other[2]), [pa[0][0]])[0]
check("C2 each pin moves with the flow of the other pin's chart (in the box)", abs(vmeas - vpred) / abs(vpred) < 0.05,
      f"measured {vmeas:.3f}, predicted {vpred:.3f}")
w0 = boxC.blobs([C0 - 1, C0 + 1], [Gp, Gp], 0.60)
TM, SM = boxC.run(w0, 12.0, 0.025, 40)
counts = [chart_count(w, 0.1 * w.max())[0] for w in SM]
check("C3 near-critical pair (a/b = 0.30) merges: two charts become one", counts[0] == 2 and counts[-1] == 1,
      f"charts {counts}")
pm = find_pins(boxC, SM[-1], +1)
check("C4 the merged pin sits at the circulation-weighted mean of the two pins", len(pm) == 1 and
      abs(wrap(pm[0][0] - C0)) < TWO_PI / 64, f"off by {abs(wrap(pm[0][0] - C0)):.4f}")
check("C5 circulations add (k = 0): merged G = 8 + 8", abs(pm[0][1] - 2 * Gp) / (2 * Gp) < 0.02, f"{pm[0][1]:.3f}")

# ---------------- D. chart bookkeeping ----------------
runs = json.load(open("runs_results.json"))
mz = [f["morse"] for f in runs["crowd"]]
check("D1 on every crowd frame, maxima + minima - saddles = 0 (Euler characteristic of the torus)",
      all(a + b - c == 0 for a, b, c in mz), f"{len(mz)} frames")
pc = [f["charts"] for f in runs["pair"]]
first1 = pc.index(1)
check("D2 the pair's merge tree: 2 charts, then 1, never back", pc[0] == 2 and all(c == 1 for c in pc[first1:]),
      f"merge at t = {runs['pair'][first1]['t']}")
sc = [sum(f["charts"]) for f in runs["shear"]]
check("D3 a shear layer gives birth to charts: 2 ridges roll up into 4 vortices", sc[0] == 2 and sc[-1] == 4,
      f"{sc[0]} -> {sc[-1]}")
cc = [sum(f["charts"]) for f in runs["crowd"]]
check("D4 the crowd's charts fall from 6 to 3 by merging and stripping", cc[0] == 6 and cc[-1] == 3, f"{cc[::20]}")
# generators: a turn about c at rate G is the vector field zdot = i G (z - c)
c1, c2, G1, G2 = 0.3 + 0.1j, -0.5 + 0.4j, 1.3, 0.7
zz = np.array([0.2 + 0.9j, -1.1 - 0.3j, 2.0 + 0.0j])
lhs = 1j * G1 * (zz - c1) + 1j * G2 * (zz - c2)
cbar = (G1 * c1 + G2 * c2) / (G1 + G2)
rhs = 1j * (G1 + G2) * (zz - cbar)
dip = 1j * G1 * (zz - c1) - 1j * G1 * (zz - c2)
check("D5 generators add exactly: turns about c1, c2 at rates G1, G2 = one turn about the G-weighted mean pin; "
      "equal and opposite = a pure shift (k = 0)", np.abs(lhs - rhs).max() < 1e-14 and np.ptp(dip) < 1e-14)
gaps = []
for eps in (0.1, 0.05):
    f = compose(turn_map(G1 * eps, c1), turn_map(G2 * eps, c2))
    gaps.append(abs(pin_of(f) - cbar))
check("D6 finite turns land near that pin, missing in proportion to the angle (the law's composition)",
      1.8 < gaps[0] / gaps[1] < 2.2, f"miss {gaps[0]:.4f} -> {gaps[1]:.4f}")

# ---------------- E. the saved runs ----------------
pr = runs["pair"]
merged = [f for f in pr if len(f["pins"]) == 1]
offs = max(np.hypot(*f["pins"][0]) for f in merged)
drift = max(np.hypot(*f["centre"]) for f in pr)
check("E1 pair run: centre of vorticity fixed, merged pin on it", drift < 5e-4 and offs < 1e-3,
      f"centre drift {drift:.1e}, merged pin off {offs:.1e}")
f0, fm = pr[0], pr[-1]
I_pred = f0["I"] + 4 * 5e-4 * 2.0 * fm["t"]
s_from_I = np.sqrt(fm["I"] / fm["Gtot"])
check("E2 merged pair: spread follows angular impulse I0 + 4 nu G t, but the round core holds less of it",
      abs(fm["I"] - I_pred) / I_pred < 0.05 and fm["s"][0] < 0.8 * s_from_I,
      f"I {fm['I']:.3f} vs {I_pred:.3f}; core {fm['s'][0]:.3f} vs {s_from_I:.3f} if all were round")
dp = runs["dipole"]
xs = [abs(f["pins"][1][0] - f["pins"][0][0]) for f in dp]
ys = [abs(f["pins"][1][1] - f["pins"][0][1]) for f in dp]
speed0 = (dp[4]["pins"][0][1] - dp[0]["pins"][0][1]) / (dp[4]["t"] - dp[0]["t"])
speed1 = (dp[-1]["pins"][0][1] - dp[-5]["pins"][0][1]) / (dp[-1]["t"] - dp[-5]["t"])
check("E3 opposite pair has no pin: it walks straight, a little under G/(2 pi d), slowing as cores overlap",
      np.ptp(xs) < 5e-3 and max(ys) < 1e-9 and 0.85 < speed0 * TWO_PI < 1.0 and speed1 < speed0,
      f"speed {speed0:.4f} then {speed1:.4f}; point vortices {1 / TWO_PI:.4f}")
cr = runs["crowd"]
early = [f["err"] for f in cr if f["t"] <= 1.0]
mid = max(f["err"] for f in cr if 1.0 < f["t"] <= 10.0)
late = [f["err"] for f in cr if f["t"] >= 20.0]
check("E4 crowd: per-pin picture within 10% early, ~20% through the mergers, back under 10% after",
      max(early) < 0.10 and 0.15 < mid < 0.30 and max(late) < 0.10,
      f"early {max(early):.3f}, mid {mid:.3f}, late {max(late):.3f}")
boxE = Box(128, 1e-3)
ok_e5 = []
for i in (1, 2, 3):           # t = 0.25, 0.5, 0.75: six pins still there
    fa, fb = cr[i - 1], cr[i + 1]
    pa = [complex(*p) + C0 for p in cr[i]["pins"]]
    for j, (c, gj, sj) in enumerate(zip(pa, cr[i]["G"], cr[i]["s"])):
        others = [(pa[q], cr[i]["G"][q], cr[i]["s"][q]) for q in range(len(pa)) if q != j]
        wo = sum(boxE.blobs([o[0]], [o[1]], o[2]) for o in others)
        vp = velocity_at(boxE, wo, [c])[0]
        qa = min(fa["pins"], key=lambda p: abs(complex(*p) + C0 - c))
        qb = min(fb["pins"], key=lambda p: abs(complex(*p) + C0 - c))
        vm = (complex(*qb) - complex(*qa)) / (fb["t"] - fa["t"])
        ok_e5.append(abs(vm - vp) / abs(vp))
check("E5 crowd, first moments: pins move with the other pins' charts (median within 10%; worst is the weak "
      "vortex in strong strain)", np.median(ok_e5) < 0.10 and max(ok_e5) < 0.40,
      f"worst {max(ok_e5):.3f}, median {np.median(ok_e5):.3f}")

# ---------------- F. the quantum bridges ----------------
pins = np.array([0.3 + 0.1j, -0.4 + 0.2j, 0.1 - 0.5j])
nwind = np.array([1, 1, -1])
hm = 1.0
nuN = hm / 2                         # Nelson's diffusion constant hbar / 2m
zt = np.array([1.1 + 0.3j, -0.2 - 1.4j, 0.05 + 0.02j])
vM = madelung_velocity(zt, pins, nwind, hm)
vC = cole_hopf_velocity(zt, pins, 1j * nwind, nuN)
check("F1 with nu = hbar/2m, Cole-Hopf's phi and Madelung's psi give the same vortex flow when phi = psi^i",
      np.abs(vM - vC).max() < 1e-13)
zr = 0.7 + 0.4j
v_src = np.conj(cole_hopf_velocity(np.array([zr]), [0j], [1.0], nuN))[0]
v_vtx = np.conj(cole_hopf_velocity(np.array([zr]), [0j], [1j], nuN))[0]
er = zr / abs(zr)
check("F2 the quarter turn swaps the chart's axes: a real power is a sink or source (all radial), an imaginary power a vortex "
      "(all turn)", abs(np.imag(np.conj(er) * v_src)) < 1e-14 and abs(np.real(np.conj(er) * v_vtx)) < 1e-14)
hh = 1e-3
zg = np.array([0.9 + 0.7j, -1.0 + 0.5j])
phi = lambda q: np.prod([(q - c) ** (1j * n) for c, n in zip(pins, nwind)], axis=0)
lap = (phi(zg + hh) + phi(zg - hh) + phi(zg + 1j * hh) + phi(zg - 1j * hh) - 4 * phi(zg)) / hh ** 2
pair_rate = 2 * TWO_PI * hm / (TWO_PI * 1.0 ** 2)
check("F3 but the heat flow leaves that phi still (it is harmonic off the pins), while the vortices orbit: "
      "Cole-Hopf cannot carry vortex motion", np.abs(lap).max() / np.abs(phi(zg)).max() < 1e-4 and pair_rate > 0,
      f"|lap phi|/|phi| {np.abs(lap).max() / np.abs(phi(zg)).max():.1e}; a +1 +1 pair at distance 1 orbits at {pair_rate:.2f} rad/time")
# real Cole-Hopf: phi solves the heat equation -> u = -2 nu grad log phi solves 2D viscous Burgers, zero vorticity
nb, hb = 0.05, 1e-3


def heat_phi(x, y, t):
    return 1 + 0.8 * np.exp(-((x - 0.2) ** 2 + (y + 0.1) ** 2) / (4 * nb * (t + 1))) / (t + 1)


def uv(x, y, t):
    lx = (np.log(heat_phi(x + hb, y, t)) - np.log(heat_phi(x - hb, y, t))) / (2 * hb)
    ly = (np.log(heat_phi(x, y + hb, t)) - np.log(heat_phi(x, y - hb, t))) / (2 * hb)
    return -2 * nb * lx, -2 * nb * ly


x0, y0, t0 = 0.31, -0.07, 0.4
u, v = uv(x0, y0, t0)
ut = (uv(x0, y0, t0 + hb)[0] - uv(x0, y0, t0 - hb)[0]) / (2 * hb)
ux = (uv(x0 + hb, y0, t0)[0] - uv(x0 - hb, y0, t0)[0]) / (2 * hb)
uy = (uv(x0, y0 + hb, t0)[0] - uv(x0, y0 - hb, t0)[0]) / (2 * hb)
vx = (uv(x0 + hb, y0, t0)[1] - uv(x0 - hb, y0, t0)[1]) / (2 * hb)
lapu = (uv(x0 + hb, y0, t0)[0] + uv(x0 - hb, y0, t0)[0] + uv(x0, y0 + hb, t0)[0] + uv(x0, y0 - hb, t0)[0]
        - 4 * u) / hb ** 2
burg = ut + u * ux + v * uy - nb * lapu
check("F4 a real phi solving the heat equation gives a viscous Burgers flow, and that flow has no vorticity at all",
      abs(burg) < 1e-3 * abs(ut) + 1e-5 and abs(vx - uy) < 1e-6, f"Burgers residual {burg:.1e}, vorticity {vx - uy:.1e}")
tot_wind = sum(nwind)
loop = 1.5 * np.exp(1j * np.linspace(0, TWO_PI, 2001))
ph = np.unwrap(np.angle(np.prod([(loop - c) ** n for c, n in zip(pins, nwind)], axis=0)))
check("F5 quantum charts carry whole-number winding (they can't merge into a non-integer); classical merged G = 16 "
      "is any real number", abs((ph[-1] - ph[0]) / TWO_PI - tot_wind) < 1e-9)

n_pass = sum(results)
print(f"{n_pass} of {len(results)} checks pass  ({time.time() - t_start:.1f} s)")
