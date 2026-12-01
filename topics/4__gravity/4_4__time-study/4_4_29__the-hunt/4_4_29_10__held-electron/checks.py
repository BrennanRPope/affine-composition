"""4.4.29.10 A held electron: can three like tangles stay close without merging?

Checks H1-H4. Run through tools/run_checks.py. Pure numpy, about 25 s.
Same crowd as 4.4.29.8, but each site carries a PAIR of the law's coils (the qubit's two, as on 4.4.29.6),
psi_1 and psi_2, each with its own stretchiness, sharing one turn on every link (U = e^{-ihA}, a law element at
k = i of width 1). Energy, charge e = 1, grid spacing h = 0.5:
  E = sum_a sum over links |psi_a,j U - psi_a,i|^2 / 2 + sum over squares h^2 B^2 / 2 + sum_a h^2 (lam_a/8)(|psi_a|^2 - 1)^2
A tangle turns both coils once round the same point.
"""
import json
import numpy as np

results, passed, store = {}, [], {}


def check(name, ok, detail):
    passed.append(bool(ok))
    results[name] = {"pass": bool(ok), **detail}
    print(f"{name}: {'PASS' if ok else 'FAIL'}  {detail}")


N, h = 61, 0.5
c = (N - 1) / 2
I, J = np.mgrid[0:N, 0:N]; Xs, Ys = (I - c) * h, (J - c) * h
def ansatz(cores, ncomp=2):
    psi = np.ones((ncomp, N, N), complex); Ax = np.zeros((N, N)); Ay = np.zeros((N, N))
    for n, (px, py) in cores:
        x, y = Xs - px, Ys - py; r = np.hypot(x, y)
        psi *= (np.tanh(r) ** abs(n) * np.exp(1j * n * np.arctan2(y, x)))[None]
        xm, ym = x + h / 2, y; r2 = xm ** 2 + ym ** 2; Ax += n * (-ym) / r2 * (1 - np.exp(-r2))
        xm, ym = x, y + h / 2; r2 = xm ** 2 + ym ** 2; Ay += n * xm / r2 * (1 - np.exp(-r2))
    return psi, Ax, Ay
def energy(psi, Ax, Ay, lams):
    Ux, Uy = np.exp(-1j * h * Ax), np.exp(-1j * h * Ay)
    k = 0.5 * (abs(psi[:, 1:, :] * Ux[None, :-1, :] - psi[:, :-1, :]) ** 2).sum() + 0.5 * (abs(psi[:, :, 1:] * Uy[None, :, :-1] - psi[:, :, :-1]) ** 2).sum()
    B = (Ax[:-1, :-1] + Ay[1:, :-1] - Ax[:-1, 1:] - Ay[:-1, :-1]) / h
    pot = sum(h * h * l / 8 * ((abs(psi[a]) ** 2 - 1) ** 2).sum() for a, l in enumerate(lams))
    return float(k + 0.5 * h * h * (B ** 2).sum() + pot)
def relax(psi, Ax, Ay, lams, steps, lr=0.1, lrA=0.1, rec=None, every=500):
    psi, Ax, Ay, out = psi.copy(), Ax.copy(), Ay.copy(), []
    L = np.array(lams)[:, None, None]
    for t in range(steps):
        if rec and t % every == 0: out.append((t, rec(psi)))
        Ux, Uy = np.exp(-1j * h * Ax)[None], np.exp(-1j * h * Ay)[None]
        g = np.zeros_like(psi)
        g[:, :-1, :] += psi[:, 1:, :] * Ux[:, :-1, :] - psi[:, :-1, :]
        g[:, 1:, :] += psi[:, :-1, :] * np.conj(Ux[:, :-1, :]) - psi[:, 1:, :]
        g[:, :, :-1] += psi[:, :, 1:] * Uy[:, :, :-1] - psi[:, :, :-1]
        g[:, :, 1:] += psi[:, :, :-1] * np.conj(Uy[:, :, :-1]) - psi[:, :, 1:]
        g -= h * h * L / 2 * (abs(psi) ** 2 - 1) * psi
        gAx, gAy = np.zeros_like(Ax), np.zeros_like(Ay)
        gAx[:-1, :] = -h * np.imag(np.conj(psi[:, :-1, :]) * psi[:, 1:, :] * Ux[:, :-1, :]).sum(0)
        gAy[:, :-1] = -h * np.imag(np.conj(psi[:, :, :-1]) * psi[:, :, 1:] * Uy[:, :, :-1]).sum(0)
        B = (Ax[:-1, :-1] + Ay[1:, :-1] - Ax[:-1, 1:] - Ay[:-1, :-1]) / h
        gAx[:-1, :-1] += h * B; gAx[:-1, 1:] -= h * B
        gAy[1:, :-1] += h * B; gAy[:-1, :-1] -= h * B
        Ax[1:-1, 1:-1] -= lrA * gAx[1:-1, 1:-1]; Ay[1:-1, 1:-1] -= lrA * gAy[1:-1, 1:-1]
        psi[:, 1:-1, 1:-1] += lr * g[:, 1:-1, 1:-1]
    return psi, Ax, Ay, out
def minima(a, thr=0.5):
    m = np.zeros_like(a, bool); core = a[1:-1, 1:-1]
    m[1:-1, 1:-1] = (core < thr) & (core <= a[2:, 1:-1]) & (core <= a[:-2, 1:-1]) & (core <= a[1:-1, 2:]) & (core <= a[1:-1, :-2])
    return [(float(Xs[i, j]), float(Ys[i, j])) for i, j in np.argwhere(m)]
def spread(pts):
    p = np.array(pts); return float(np.sqrt(((p - p.mean(0)) ** 2).sum(1).mean())) if len(p) else 0.0


def pinned_energy(d, lams, steps=1500):
    """Two tangles at (-d/2, 0) and (d/2, 0), their cores held at zero width; everything else relaxes."""
    psi, Ax, Ay = ansatz([(1, (-d / 2, 0.0)), (1, (d / 2, 0.0))])
    i1, i2 = int(round(c - d / 2 / h)), int(round(c + d / 2 / h)); j = int(c)
    for _ in range(steps // 10):
        psi, Ax, Ay, _o = relax(psi, Ax, Ay, lams, 10)
        psi[:, i1, j] = 0; psi[:, i2, j] = 0
    return energy(psi, Ax, Ay, lams)


HELD = [8.0, 0.25]          # coil 1 stiff, coil 2 stretchy

# H1 With one stiff coil and one stretchy coil, two like tangles have a favourite distance. Far apart they attract
# (the stretchy coil's dip reaches furthest), close up they repel (the stiff coil and the link turns win), so the
# pair's energy has a dip at a finite spacing. Controls: two stiff coils only repel, two stretchy coils only attract.
ds = np.arange(1.0, 7.01, 1.0)              # cores on grid points
curves = {"stiff+stretchy": [pinned_energy(d, HELD) for d in ds]}
dsc = ds
curves["both stiff"] = [pinned_energy(d, [8.0, 8.0]) for d in dsc]
curves["both stretchy"] = [pinned_energy(d, [0.25, 0.25]) for d in dsc]
rel = {k: [e - v[-1] for e in v] for k, v in curves.items()}
held = np.array(rel["stiff+stretchy"]); dstar = float(ds[int(np.argmin(held))])
check("H1 one stiff and one stretchy coil give like tangles a favourite distance",
      held[0] > 0 and held.min() < -0.1 and 2.5 <= dstar <= 4.5 and np.all(np.diff(rel["both stiff"]) < 0)
      and int(np.argmin(rel["both stretchy"])) == 0,
      {"pair_energy_vs_spacing": {f"{d:.1f}": round(float(e), 3) for d, e in zip(ds, held)}, "favourite_spacing": dstar,
       "both_stiff": [round(e, 3) for e in rel["both stiff"]], "both_stretchy": [round(e, 3) for e in rel["both stretchy"]]})
store.update(ds=ds.tolist(), dsc=dsc.tolist(), rel=rel, dstar=dstar)

# H2 An electron's three like tangles, started close (spread 0.58) and started wide (spread 3.0). Close ones push
# out, wide ones pull in, and both settle at the same spread with three separate cores: a held cluster.
def sides(pts):
    p = np.array(pts); return sorted(float(np.hypot(*(p[a] - p[b]))) for a, b in ((0, 1), (1, 2), (0, 2)))
runs = {}
for R in (0.8, 3.0):
    start = [(1, (R * np.cos(a), R * np.sin(a))) for a in (0.2, 0.2 + 2 * np.pi / 3, 0.2 + 4 * np.pi / 3)]
    psi, Ax, Ay = ansatz(start)
    psi, Ax, Ay, out = relax(psi, Ax, Ay, HELD, 8000, rec=lambda q: minima(abs(q[0])), every=1000)
    fin = minima(abs(psi[0]))
    runs[R] = {"cores": [len(m) for _, m in out] + [len(fin)], "spread": [spread(m) for _, m in out] + [spread(fin)],
               "end": fin, "psi": psi, "A": (Ax, Ay)}
s_close, s_wide = runs[0.8]["spread"][-1], runs[3.0]["spread"][-1]
tri = sides(runs[3.0]["end"]) if len(runs[3.0]["end"]) == 3 else []
check("H2 three like tangles settle at one spread from either side, three cores kept",
      all(n == 3 for r in runs.values() for n in r["cores"]) and runs[0.8]["spread"][-1] > 3 * runs[0.8]["spread"][0]
      and s_wide < 0.8 * 3.0 and abs(s_close - s_wide) < 0.25,
      {"from_close_spread": [round(s, 2) for s in runs[0.8]["spread"]], "from_wide_spread": [round(s, 2) for s in runs[3.0]["spread"]],
       "triangle_sides": [round(s, 2) for s in tri], "pair_favourite_spacing": dstar})
store["electron"] = {str(R): {"cores": r["cores"], "spread": r["spread"], "end": r["end"]} for R, r in runs.items()}

# H3 What holds them. The stiff coil keeps three separate zero-width cores and is back to full width between them;
# the stretchy coil stays thin over the whole cluster, a shared dip round all three, like a bag. The field still
# carries exactly three whole turns.
psi, (Ax, Ay) = runs[3.0]["psi"], runs[3.0]["A"]
B = (Ax[:-1, :-1] + Ay[1:, :-1] - Ax[:-1, 1:] - Ay[:-1, :-1]) / h
flux = float(B.sum() * h * h / (2 * np.pi))
w1, w2 = abs(psi[0]), abs(psi[1]); ic = int(c)
centre1, centre2 = float(w1[ic, ic]), float(w2[ic, ic])
check("H3 the stiff coil keeps three cores, the stretchy coil stays thin over the whole cluster, flux 3 turns",
      abs(flux - 3) < 0.02 and len(minima(w1)) == 3 and centre1 > 0.9 and centre2 < 0.5,
      {"flux_in_turns": round(flux, 4), "stiff_coil_cores": len(minima(w1)), "stiff_coil_width_at_centre": round(centre1, 3),
       "stretchy_coil_width_at_centre": round(centre2, 3)})
store["maps"] = {"w1": w1[::1, ::1].round(3).tolist(), "w2": w2.round(3).tolist()}

# H4 Miss: equal stretchiness can't do it. With both coils at the balance point of 4.4.29.8 (lam = 1), the three
# tangles merge, because the shared link turns now weigh twice; equal stiff coils let them fly apart (H1's control).
psi, Ax, Ay = ansatz([(1, (3.0 * np.cos(a), 3.0 * np.sin(a))) for a in (0.2, 0.2 + 2 * np.pi / 3, 0.2 + 4 * np.pi / 3)])
psi, Ax, Ay, out = relax(psi, Ax, Ay, [1.0, 1.0], 6000, rec=lambda q: minima(abs(q[0])), every=1000)
merged = [len(m) for _, m in out] + [len(minima(abs(psi[0])))]
check("H4 miss: equal stretchiness merges or scatters; the two coils must differ", merged[-1] == 1,
      {"both_lam_1_cores_over_time": merged})

json.dump({"store": store, **results}, open("results.json", "w"), default=str)
print(f"{sum(passed)} of {len(passed)} checks pass")
