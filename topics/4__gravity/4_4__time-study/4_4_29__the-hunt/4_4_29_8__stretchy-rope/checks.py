"""4.4.29.8 A stretchy rope: does the rope's stretchiness change how tangles behave?
Checks R1-R5. Run through tools/run_checks.py. Pure numpy, about 25 s.

The rope is the crowd of the law's coils (4.4.29.4): psi = width * e^{i theta} on a flat grid (spacing h = 0.5).
Its stretchiness is how cheaply the width can change: the width cost (lam/8)(|psi|^2 - 1)^2. Large lam = stiff rope,
small lam = stretchy rope. R3-R5 also let each pair of neighbours compare through a turn of its own,
U = e^{-i h A}: a law element at k = i of width 1 sitting on the link. Composing the four link turns round a square
and paying the misfit from no turn gives (h^2 B)^2 / 2 to leading order (Wilson's lattice gauge theory; the quadratic
form is used here). Energy, in these units (charge e = 1):
  E = sum over links |psi_j U - psi_i|^2 / 2  +  sum over squares h^2 B^2 / 2  +  sum over sites h^2 (lam/8)(|psi|^2 - 1)^2
"""
import json
import numpy as np

results, passed, store = {}, [], {}
N, h = 61, 0.5
c = (N - 1) / 2
I, J = np.mgrid[0:N, 0:N]
Xs, Ys = (I - c) * h, (J - c) * h


def check(name, ok, detail):
    passed.append(bool(ok))
    results[name] = {"pass": bool(ok), **detail}
    print(f"{name}: {'PASS' if ok else 'FAIL'}  {detail}")


def ansatz(cores, gauge=True):
    psi = np.ones((N, N), complex); Ax = np.zeros((N, N)); Ay = np.zeros((N, N))
    for n, (px, py) in cores:
        x, y = Xs - px, Ys - py; r = np.hypot(x, y)
        psi *= np.tanh(r) ** abs(n) * np.exp(1j * n * np.arctan2(y, x))
        if gauge:
            xm, ym = x + h / 2, y; r2 = xm ** 2 + ym ** 2; Ax += n * (-ym) / r2 * (1 - np.exp(-r2))
            xm, ym = x, y + h / 2; r2 = xm ** 2 + ym ** 2; Ay += n * xm / r2 * (1 - np.exp(-r2))
    return psi, Ax, Ay


def energy(psi, Ax, Ay, lam):
    Ux, Uy = np.exp(-1j * h * Ax), np.exp(-1j * h * Ay)
    k = 0.5 * (abs(psi[1:, :] * Ux[:-1, :] - psi[:-1, :]) ** 2).sum() + 0.5 * (abs(psi[:, 1:] * Uy[:, :-1] - psi[:, :-1]) ** 2).sum()
    B = (Ax[:-1, :-1] + Ay[1:, :-1] - Ax[:-1, 1:] - Ay[:-1, :-1]) / h
    return float(k + 0.5 * h * h * (B ** 2).sum() + h * h * lam / 8 * ((abs(psi) ** 2 - 1) ** 2).sum())


def relax(psi, Ax, Ay, lam, steps, gauge=True, lr=0.1, lrA=0.1, rec=None, every=500):
    """Steepest descent; the edge is held (the rest of the crowd)."""
    psi, Ax, Ay, out = psi.copy(), Ax.copy(), Ay.copy(), []
    for t in range(steps):
        if rec and t % every == 0:
            out.append((t, rec(psi)))
        Ux, Uy = np.exp(-1j * h * Ax), np.exp(-1j * h * Ay)
        g = np.zeros_like(psi)
        g[:-1, :] += psi[1:, :] * Ux[:-1, :] - psi[:-1, :]
        g[1:, :] += psi[:-1, :] * np.conj(Ux[:-1, :]) - psi[1:, :]
        g[:, :-1] += psi[:, 1:] * Uy[:, :-1] - psi[:, :-1]
        g[:, 1:] += psi[:, :-1] * np.conj(Uy[:, :-1]) - psi[:, 1:]
        g -= h * h * lam / 2 * (abs(psi) ** 2 - 1) * psi
        if gauge:
            gAx, gAy = np.zeros_like(Ax), np.zeros_like(Ay)
            gAx[:-1, :] = -h * np.imag(np.conj(psi[:-1, :]) * psi[1:, :] * Ux[:-1, :])
            gAy[:, :-1] = -h * np.imag(np.conj(psi[:, :-1]) * psi[:, 1:] * Uy[:, :-1])
            B = (Ax[:-1, :-1] + Ay[1:, :-1] - Ax[:-1, 1:] - Ay[:-1, :-1]) / h
            gAx[:-1, :-1] += h * B; gAx[:-1, 1:] -= h * B
            gAy[1:, :-1] += h * B; gAy[:-1, :-1] -= h * B
            Ax[1:-1, 1:-1] -= lrA * gAx[1:-1, 1:-1]; Ay[1:-1, 1:-1] -= lrA * gAy[1:-1, 1:-1]
        psi[1:-1, 1:-1] += lr * g[1:-1, 1:-1]
    return psi, Ax, Ay, out


def core_radius(psi):
    """Radius where width^2 first reaches 1/2, along the x axis from the centre."""
    row = abs(psi[int(c):, int(c)]) ** 2; k = int(np.argmax(row >= 0.5))
    return float(h * (k - 1 + (0.5 - row[k - 1]) / (row[k] - row[k - 1])))


LAMS = [0.25, 0.5, 1.0, 2.0, 4.0]

# R1 Stretchiness sets a tangle's size. One tangle (coils turning once round a point), no link turns. The core, where
# the width dips, is wider the stretchier the rope: about 1/sqrt(lam).
rad1 = {}
for lam in LAMS:
    p, ax, ay = ansatz([(1, (0, 0))], gauge=False)
    p, *_ = relax(p, ax, ay, lam, 3000, gauge=False)
    rad1[lam] = core_radius(p)
slope1 = float(np.polyfit(np.log(LAMS), np.log([rad1[l] for l in LAMS]), 1)[0])
store["radius_plain"] = rad1
check("R1 a stretchier rope makes a bigger tangle", all(rad1[a] > rad1[b] for a, b in zip(LAMS, LAMS[1:])) and -0.65 < slope1 < -0.35,
      {"core_radius": {str(k): round(v, 3) for k, v in rad1.items()}, "falls_as_lam_power": round(slope1, 3), "expected": -0.5})

# R2 Miss: with the rope alone, stretchiness never makes like tangles stick. A double tangle costs more than two
# single ones at every stretchiness (the turning cost grows as the turn count squared), so like tangles push apart.
ratio_plain = {}
for lam in (0.25, 1.0, 4.0):
    E = {}
    for n in (1, 2):
        p, ax, ay = ansatz([(n, (0, 0))], gauge=False)
        p, ax, ay, _ = relax(p, ax, ay, lam, 3000, gauge=False)
        E[n] = energy(p, ax, ay, lam)
    ratio_plain[lam] = E[2] / (2 * E[1])
store["ratio_plain"] = ratio_plain
check("R2 miss: the rope alone never binds like tangles, at any stretchiness", all(r > 1.05 for r in ratio_plain.values()),
      {"double_over_two_singles": {str(k): round(v, 3) for k, v in ratio_plain.items()}})

# R3 With a turn on every link, stretchiness decides. Now a double tangle costs less than two single ones when the
# rope is stretchy (lam < 1: like tangles attract), more when it is stiff (lam > 1: they repel), and exactly the same
# at lam = 1, where one tangle costs exactly pi. This is the superconductor's type I / type II divide.
E1, ratio = {}, {}
for lam in LAMS:
    E = {}
    for n in (1, 2):
        p, ax, ay = ansatz([(n, (0, 0))])
        p, ax, ay, _ = relax(p, ax, ay, lam, 2000)
        E[n] = energy(p, ax, ay, lam)
    E1[lam], ratio[lam] = E[1], E[2] / (2 * E[1])
store["E1"], store["ratio"] = E1, ratio
check("R3 with link turns, a stretchy rope makes like tangles attract, a stiff one makes them repel",
      ratio[0.25] < ratio[0.5] < 1 < ratio[2.0] < ratio[4.0] and abs(ratio[1.0] - 1) < 0.005 and abs(E1[1.0] / np.pi - 1) < 0.01,
      {"double_over_two_singles": {str(k): round(v, 4) for k, v in ratio.items()},
       "one_tangle_energy_at_lam_1_over_pi": round(E1[1.0] / np.pi, 4)})

# R4 An electron's three like tangles. Started close (1.5 apart from the centre), they merge into one triple tangle
# when the rope is stretchy and fly apart when it is stiff. At lam = 1 there is no force between them (Bogomolny), and
# they drift only slowly, under a quarter as far as the stiff ones (the held edge and the grid give a small push).
def minima(psi, thr=0.5):
    """The tangle cores: grid points where the width is a local minimum below thr."""
    a = abs(psi); m = np.zeros_like(a, bool)
    core = a[1:-1, 1:-1]
    m[1:-1, 1:-1] = (core < thr) & (core <= a[2:, 1:-1]) & (core <= a[:-2, 1:-1]) & (core <= a[1:-1, 2:]) & (core <= a[1:-1, :-2])
    return [(float(Xs[i, j]), float(Ys[i, j])) for i, j in np.argwhere(m)]
def spread(pts):
    p = np.array(pts); return float(np.sqrt(((p - p.mean(0)) ** 2).sum(1).mean()))
start = [(1, (1.5 * np.cos(a), 1.5 * np.sin(a))) for a in (0.2, 0.2 + 2 * np.pi / 3, 0.2 + 4 * np.pi / 3)]
electron = {}
for lam in (0.25, 1.0, 4.0):
    p, ax, ay = ansatz(start)
    p, ax, ay, out = relax(p, ax, ay, lam, 8000, rec=lambda q: minima(q), every=1000)
    fin = minima(p)
    electron[lam] = {"cores_over_time": [len(m) for _, m in out] + [len(fin)],
                     "spread_over_time": [spread(m) for _, m in out if m] + [spread(fin)], "end": fin,
                     "core_radius_end": core_radius(p) if len(fin) == 1 else None}
s0 = electron[1.0]["spread_over_time"]
store["electron"] = electron
check("R4 a stretchy rope holds an electron's three tangles together; a stiff one doesn't",
      electron[0.25]["cores_over_time"][-1] == 1 and electron[4.0]["spread_over_time"][-1] > 2 * electron[4.0]["spread_over_time"][0]
      and (s0[-1] - s0[0]) < 0.25 * (electron[4.0]["spread_over_time"][-1] - electron[4.0]["spread_over_time"][0]),
      {"stretchy_0.25_cores": electron[0.25]["cores_over_time"], "stiff_4_spread": [round(x, 2) for x in electron[4.0]["spread_over_time"]],
       "balanced_1_spread": [round(x, 2) for x in s0]})

# R5 The merged electron has a size set by the stretchiness, and its link turns carry the whole charge: the turn
# round the edge, read off the link turns, is 3 whole turns (2 pi x 3).
p, ax, ay = ansatz([(3, (0, 0))])
rad3 = {}
for lam in (0.125, 0.25, 0.5):
    q, bx, by, _ = relax(p, ax, ay, lam, 3000)
    rad3[lam] = core_radius(q)
    if lam == 0.25:
        Bq = (bx[:-1, :-1] + by[1:, :-1] - bx[:-1, 1:] - by[:-1, :-1]) / h
        flux_turns = float((Bq * h * h).sum() / (2 * np.pi))
store["radius_triple"] = rad3
check("R5 the merged electron's size is set by stretchiness; its field holds three whole turns",
      rad3[0.125] > rad3[0.25] > rad3[0.5] and abs(flux_turns - 3) < 0.02,
      {"triple_core_radius": {str(k): round(v, 3) for k, v in rad3.items()}, "flux_in_turns": round(flux_turns, 4)})

json.dump({"results": results, "store": {k: ({str(a): b for a, b in v.items()} if isinstance(v, dict) else v) for k, v in store.items()}},
          open("results.json", "w"))
print(f"{sum(passed)} of {len(passed)} checks pass")
