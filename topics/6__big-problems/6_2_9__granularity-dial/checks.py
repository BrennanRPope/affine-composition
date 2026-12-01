"""6.2.9 checks: the granularity dial between Navier-Stokes and the graphics fluid.
Fast live checks plus checks on the saved runs (runs.py -> runs_results.json, runs2.py -> runs2_results.json).
numpy only; every check under a second."""
import json, sys, time
import numpy as np
from grain import *

R = json.load(open("runs_results.json"))
R2 = json.load(open("runs2_results.json"))
results = []


def check(name, ok, detail):
    results.append((name, bool(ok), detail))


def timed(fn):
    t0 = time.time(); fn(); dt = time.time() - t0
    assert dt < 1.0, f"{fn.__name__} took {dt:.2f} s"


rng = np.random.default_rng(1)


def g1():
    # The grain's surplus on a parabola: (1 - a) f(x) + a f(x + h) - f(x + a h) = a (1 - a) h^2 c  (Lean: interp_parabola)
    c, d, e, x, h, a = rng.normal(size=6)
    f = lambda y: c * y * y + d * y + e
    lhs = (1 - a) * f(x) + a * f(x + h) - f(x + a * h)
    check("G1 grain surplus on a parabola is a(1-a)h^2 c", abs(lhs - a * (1 - a) * h * h * c) < 1e-12, f"{lhs:.6f}")
    # straight lines are read exactly (interp_line)
    m, b = rng.normal(size=2)
    check("G2 lines are read exactly", abs((1 - a) * (m * x + b) + a * (m * (x + h) + b) - (m * (x + a * h) + b)) < 1e-12, "")


def g3():
    # Two reads in a row: spreads add (kernel_spread), and many reads pile up a variance n a(1 - a) h^2
    n, a, steps = 64, 0.3, 20
    h = TWO_PI / n
    f = np.zeros(n); f[0] = 1.0
    x = np.arange(n) * h
    for _ in range(steps):
        f = interp1(f, (x - a * h) % TWO_PI, h)
    j = np.arange(n)
    mean = np.sum(j * f); var = np.sum(j * j * f) - mean ** 2
    check("G3 the grain's spread adds plainly (k = 0): variance = steps a(1 - a)", abs(var - steps * a * (1 - a)) < 1e-9
          and abs(mean - steps * a) < 1e-9, f"var {var:.6f} vs {steps * a * (1 - a):.6f}")
    # retention composes at k = -1 (retention_compose)
    d1, d2 = rng.uniform(size=2)
    check("G4 losses compose by the law at k = -1", abs((1 - d1) * (1 - d2) - (1 - (d1 + d2 - d1 * d2))) < 1e-15, "")


def b1():
    # Live: a coarse graphics run of Burgers is exact Burgers at a larger viscosity
    f = np.sin; n = 64; nu = 0.05; h = TWO_PI / n
    u = stam_burgers(f(np.arange(n) * h), nu, 1.5, 0.5 * h)
    x = np.arange(n) * h
    e_true = np.sqrt(np.mean((colehopf_burgers(f, nu, 1.5, x, m=1024) - u) ** 2))
    e_eff = np.sqrt(np.mean((colehopf_burgers(f, 0.068, 1.5, x, m=1024) - u) ** 2))
    check("B1 n = 64 graphics Burgers sits 2.5x closer to exact Burgers at nu_eff = 0.068 than at nu = 0.05",
          e_eff < e_true / 2.5, f"err at nu {e_true:.4f}, at nu_eff {e_eff:.4f}")


def b2():
    rows = list({(b["n"], b["nu"]): b for b in R["burgers"] if b["cfl"] == 0.5 and b["trace"] == 1}.values())
    worst = max(b["err"] for b in rows)
    check("B2 every graphics Burgers run (n 32..512, nu 0, 0.02, 0.05) is exact Burgers at some nu_eff to 1.1%",
          worst < 0.011, f"worst rms error {worst:.4f} (amplitude 1)")
    for nu in (0.05, 0.02, 0.0):
        r = sorted([b for b in rows if b["nu"] == nu], key=lambda b: b["n"])
        hs = np.array([b["h"] for b in r]); ex = np.array([b["nu_eff"] - nu for b in r])
        p = np.polyfit(np.log(hs), np.log(ex), 1)[0]
        check(f"B3 nu_eff - nu grows like h^p with p near 1 (nu = {nu})", 0.75 < p < 1.2, f"p = {p:.3f}")
    C = [(b["nu_eff"] - b["nu"]) / b["h"] for b in rows]
    check("B4 the grain's viscosity is C U h with C between 0.15 and 0.35 (U = 1)", 0.15 < min(C) and max(C) < 0.35,
          f"C from {min(C):.3f} to {max(C):.3f}")


def b5():
    # Law reading: the lens dial k* = -1/(2 nu_eff) turns toward 0 as the grain coarsens; with nu = 0 the wall is the pixel
    r = sorted({b["n"]: b for b in R["burgers"] if b["cfl"] == 0.5 and b["trace"] == 1 and b["nu"] == 0.05}.values(),
               key=lambda b: b["n"])
    ks = [-1 / (2 * b["nu_eff"]) for b in r]
    check("B5 coarser grain turns the lens dial k* toward 0 (monotone)", all(np.diff(ks) < 0), str([round(k, 2) for k in ks]))
    r0 = [b for b in R["burgers"] if b["cfl"] == 0.5 and b["trace"] == 1 and b["nu"] == 0.0]
    walls = [2 * b["nu_eff"] / b["h"] for b in r0]
    check("B6 with no viscosity the wall -1/k* = 2 nu_eff is a fixed fraction of the pixel (0.3 to 0.5 h)",
          0.3 < min(walls) and max(walls) < 0.5, str([round(w, 3) for w in walls]))


def s1():
    # Live: Stam's projection leaves no grid divergence; one step keeps it
    s = Stam2D(32, 1e-3)
    u, v = s.projected(*shear_layer(s.X, s.Y))
    u, v = s.step(u, v, 0.5 * s.h)
    check("S1 incompressibility is kept at every grain (live, n = 32)", np.abs(s.divergence(u, v)).max() < 1e-12,
          f"{np.abs(s.divergence(u, v)).max():.1e}")
    check("S2 saved runs: max divergence under 1e-13 at all seven grains",
          max(r["maxdiv"] for r in R["stam"]) < 1e-13, "")


def s3():
    st = sorted([r for r in R["stam"] if r["eps"] == 0], key=lambda r: r["n"])
    hs, ex = [], []
    for r in st:
        t = np.array(r["t"]); ne = np.array(r["nu_eff"])
        hs.append(TWO_PI / r["n"]); ex.append(np.median(ne[t > 2]) - R["NU"])
    p = np.polyfit(np.log(hs[2:]), np.log(ex[2:]), 1)[0]
    check("S3 2D: the energy budget's nu_eff falls with the grain, roughly like h (n >= 64)",
          all(np.diff(ex) < 0) and 0.7 < p < 1.3, f"p = {p:.2f}; nu_eff - nu = {[round(e, 4) for e in ex]}")
    best_better = all(min(m["errs"]) < 0.5 * m["errs"][0] for m in R["match"])
    check("S4 2D: every graphics run matches Navier-Stokes at a larger nu at least 2x better than at the true nu",
          best_better, str([(m["n"], round(min(m["errs"]), 2), round(m["errs"][0], 2)) for m in R["match"] if m["t"] == 12.0]))


def s5():
    # Bound: one viscosity is not enough: the shape picks about half the energy budget's value
    ratios = []
    for m in R["match"]:
        if m["t"] != 12.0 or m["n"] < 64:
            continue
        nu_shape = m["nus"][int(np.argmin(m["errs"]))]
        r = [x for x in R["stam"] if x["n"] == m["n"] and x["eps"] == 0][0]
        t = np.array(r["t"]); nu_energy = np.median(np.array(r["nu_eff"])[t > 2])
        ratios.append(nu_energy / nu_shape)
    check("S5 bound: energy-budget nu_eff is 1.4x to 3x the shape-matched nu (no single viscosity)",
          1.4 < min(ratios) and max(ratios) < 3.0, str([round(x, 2) for x in ratios]))


def s6():
    # Bound: vorticity confinement restores the energy but wrecks the field
    r6 = [x for x in R["stam"] if x["n"] == 64 and x["eps"] == 6.0][0]
    ref = [x for x in R["spectral"] if x["nu"] == R["NU"]][0]
    e_conf = r6["E"][-1] / r6["E"][0]; e_ref = ref["E"][-1] / ref["E"][0]
    S = np.load("snapshots.npz")
    w = S["stam_64_6.0_12.0"].astype(float); refw = coarse_grain(S["spec_0.0005_12.0"].astype(float), 64)
    err = np.sqrt(np.sum((w - refw) ** 2) / np.sum(refw ** 2))
    check("S6 bound: a per-vortex push (confinement, eps = 6) gets the energy right but the field over 100% wrong",
          abs(e_conf - e_ref) < 0.01 and err > 1.0, f"E/E0 {e_conf:.3f} vs {e_ref:.3f}; field error {err:.2f}")


def r1():
    rv = {(r["kind"], r["n"]): r["back"] for r in R["reversal"]}
    check("R1 exact solver runs back to the start (error < 1e-6)", rv[("spectral", 256)] < 1e-6 and rv[("spectral", 128)] < 1e-6,
          f"{rv[('spectral', 256)]:.1e}")
    st = [rv[("stam", n)] for n in (32, 64, 128, 256)]
    check("R2 graphics runs, no viscosity, lose 20-45% on the way back, less as the grain refines",
          all(np.diff(st) < 0) and 0.2 < min(st) and max(st) < 0.45, str([round(x, 3) for x in st]))
    c = R2["cvs_reversal"]
    check("R3 coherent-only run drops 0.02% of the enstrophy and comes back within 1%",
          c["dropped_total"] < 3e-4 and c["back"] < 0.01, f"dropped {c['dropped_total']:.1e}, back {c['back']:.4f}")


def w1():
    # Live: the wavelet transform is orthogonal (perfect rebuild, enstrophy kept)
    f = rng.normal(size=(64, 64))
    c = wavedec2(f, 4)
    e = sum(np.sum(x ** 2) for x in [c[0]] + [y for lev in c[1:] for y in lev])
    check("W1 Daubechies-4 transform is orthogonal (rebuild and sum of squares exact)",
          np.abs(waverec2(c) - f).max() < 1e-12 and abs(e - np.sum(f ** 2)) < 1e-9, "")
    # Live: on pure Gaussian noise the self-set threshold keeps almost nothing
    eps, hist = farge_threshold(c)
    d = np.concatenate([y.ravel() for lev in c[1:] for y in lev])
    check("W2 on pure noise the self-set threshold keeps under 1% of coefficients", np.mean(np.abs(d) >= eps) < 0.01,
          f"{np.mean(np.abs(d) >= eps):.4f}")


def w3():
    for tt in ("8.0", "12.0"):
        d = R2[tt]
        check(f"W3 t = {tt}: under 11% of coefficients carry over 99.8% of the enstrophy",
              d["kept_share"] < 0.11 and d["enstrophy_kept"] > 0.998, f"{d['kept_share']:.3f}, {d['enstrophy_kept']:.5f}")
        rows = {r["N"]: r for r in d["rows"]}
        check(f"W4 t = {tt}: the coherent dial is within 4% at every grain; a plain cut and the graphics run are not",
              all(rows[N]["coherent"] < 0.04 for N in (32, 64, 128)) and rows[32]["cut"] > 0.15 and rows[64]["stam"] > 0.5,
              str([(N, round(rows[N]["coherent"], 3), round(rows[N]["cut"], 3), round(rows[N]["stam"], 3)) for N in (32, 64, 128)]))
        check(f"W5 t = {tt}: the graphics run is 2.5x to 20x worse than what its grid can hold (the grain piles up in time)",
              all(rows[N]["stam"] > 2.5 * rows[N]["cut"] for N in (32, 64, 128)),
              str([round(rows[N]["stam"] / rows[N]["cut"], 1) for N in (32, 64, 128)]))
    th = R2["threshold_in_time"]
    eps = [x["eps"] for x in th]; ts = [x["t"] for x in th]
    pre = max(e for e, t in zip(eps, ts) if t <= 5.0); post = min(e for e, t in zip(eps, ts) if t >= 8.0)
    check("W6 the self-set threshold drifts up with the roll-up: over 10x from t <= 5 to t >= 8", post > 10 * pre,
          f"max before {pre:.4f}, min after {post:.4f}")


for fn in (g1, g3, b1, b2, b5, s1, s3, s5, s6, r1, w1, w3):
    timed(fn)

ok = sum(r[1] for r in results)
for name, good, detail in results:
    print(("PASS " if good else "FAIL ") + name + (f"  [{detail}]" if detail else ""))
print(f"{ok} of {len(results)} pass")
sys.exit(0 if ok == len(results) else 1)
