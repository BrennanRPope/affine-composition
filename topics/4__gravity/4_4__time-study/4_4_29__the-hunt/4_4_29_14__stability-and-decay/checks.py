"""4.4.29.14 Why the held electron lasts, and what a decay looks like.

Checks S1-S6. Run through tools/run_checks.py. numpy + scipy, about 60 s.
Same rope as 4.4.29.10/11 (4.4.29.13 the suspect): each site carries two of the law's coils, psi_1 stiff (lam = 8)
and psi_2 stretchy (lam = 1/4), sharing a turn on every link (grid 61 x 61, spacing h = 0.5). A tangle is labelled by
its turns in each coil, (n1, n2); the held electron is three (1, 1) tangles.
S1-S4 ask whether the electron lasts because its turn counts are kept (like charge), not because of a lock.
S5-S6 use 4.4.29.12's point model (three bodies in the tangles' fitted pull) for a half-life under a small jiggle.
"""
import json
import numpy as np
from scipy import stats


results, passed, store = {}, [], {}


def check(name, ok, detail):
    passed.append(bool(ok))
    results[name] = {"pass": bool(ok), **detail}
    print(f"{name}: {'PASS' if ok else 'FAIL'}  {detail}")


N, h = 61, 0.5
c = (N - 1) / 2
I, J = np.mgrid[0:N, 0:N]; Xs, Ys = (I - c) * h, (J - c) * h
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


def ansatz2(cores):
    """cores: ((n1, n2), (px, py)); the field's first guess carries (n1 + n2)/2 turns."""
    psi = np.ones((2, N, N), complex); Ax = np.zeros((N, N)); Ay = np.zeros((N, N))
    for (n1, n2), (px, py) in cores:
        x, y = Xs - px, Ys - py; r = np.hypot(x, y); th = np.arctan2(y, x)
        for a, n in enumerate((n1, n2)):
            psi[a] *= np.tanh(r) ** abs(n) * np.exp(1j * n * th)
        f = (n1 + n2) / 2
        xm, ym = x + h / 2, y; r2 = xm ** 2 + ym ** 2 + 1e-12; Ax += f * (-ym) / r2 * (1 - np.exp(-r2))
        xm, ym = x, y + h / 2; r2 = xm ** 2 + ym ** 2 + 1e-12; Ay += f * xm / r2 * (1 - np.exp(-r2))
    return psi, Ax, Ay


def interp(w, fi, fj):
    i0 = np.clip(np.floor(fi).astype(int), 0, N - 2); j0 = np.clip(np.floor(fj).astype(int), 0, N - 2)
    a = fi - i0; b = fj - j0
    return (1-a)*(1-b)*w[i0, j0] + a*(1-b)*w[i0+1, j0] + (1-a)*b*w[i0, j0+1] + a*b*w[i0+1, j0+1]


def wind(w, i, j, rad=1.2):
    th = np.linspace(0, 2 * np.pi, 97); z = interp(w, i + rad * np.cos(th), j + rad * np.sin(th))
    return int(np.rint(np.sum(np.angle(z[1:] * np.conj(z[:-1]))) / (2 * np.pi)))


def tangles(psi):
    """Cores of either coil (width minima below 0.5), each with its turns (n1, n2) read on a small circle."""
    out = []
    for a in (0, 1):
        m = abs(psi[a]); core = m[1:-1, 1:-1]
        loc = (core < 0.5) & (core <= m[2:, 1:-1]) & (core <= m[:-2, 1:-1]) & (core <= m[1:-1, 2:]) & (core <= m[1:-1, :-2])
        for i, j in np.argwhere(loc):
            i += 1; j += 1
            if any(abs(i - p) + abs(j - q) < 3 for p, q, _ in out): continue
            q = (wind(psi[0], i, j), wind(psi[1], i, j))
            if q != (0, 0): out.append((i, j, q))
    return [(float((i - c) * h), float((j - c) * h), q) for i, j, q in out]




LAMS = [8.0, 0.25]
rng = np.random.default_rng(14)


def pinned(cores, steps=3000):
    """Relax with each tangle's core held at its place (the coil it winds in is pinned to zero there)."""
    psi, Ax, Ay = ansatz2(cores)
    pins = [(int(round(c + px / h)), int(round(c + py / h)), n) for n, (px, py) in cores]
    for _ in range(steps // 10):
        psi, Ax, Ay, _o = relax(psi, Ax, Ay, LAMS, 10)
        for i, j, (n1, n2) in pins:
            if n1: psi[0, i, j] = 0
            if n2: psi[1, i, j] = 0
    return energy(psi, Ax, Ay, LAMS)


def counts(psi, rad=22):
    """Turns of each coil read on a big circle (radius 11): the rope's two kept counts."""
    return tuple(wind(psi[a], c, c, rad) for a in (0, 1))


# S1: the two counts never change while the inside rearranges (a split, with noise kicks on top).
log = []
for start in ([((1, -1), (0.0, 0.0))], [((2, 2), (0.0, 0.0))]):
    psi, Ax, Ay = ansatz2(start)
    seen = [counts(psi)]
    for k in range(8):
        psi, Ax, Ay, _ = relax(psi, Ax, Ay, LAMS, 500)
        psi[:, 1:-1, 1:-1] += 0.05 * (rng.normal(size=(2, N - 2, N - 2)) + 1j * rng.normal(size=(2, N - 2, N - 2)))
        seen.append(counts(psi))
    psi, Ax, Ay, _ = relax(psi, Ax, Ay, LAMS, 1500)
    seen.append(counts(psi)); tg = tangles(psi)
    parts = (sum(q[0] for *_, q in tg), sum(q[1] for *_, q in tg))
    log.append(dict(start=start[0][0], counts=sorted(set(seen)), pieces=[q for *_, q in tg], piece_sum=parts))
    store.setdefault("s1_last", []).append((np.abs(psi).tolist() if False else None))
check("S1 the turns in each coil are kept through a split and noise", all(len(l["counts"]) == 1 and tuple(l["counts"][0]) == tuple(l["piece_sum"]) for l in log),
      {"runs": [{k: (list(v) if isinstance(v, tuple) else v) for k, v in l.items()} for l in log]})

# S2: price list by charge (each tangle alone, core held at the centre).
price = {str(q): pinned([(q, (0.0, 0.0))], 4000) for q in [(1, 0), (0, 1), (1, 1), (1, -1), (2, 2), (3, 3)]}
price["(0, -1)"] = price["(0, 1)"]  # mirror image
cores = [((1, 1), (1.8 * np.cos(a), 1.8 * np.sin(a))) for a in (0, 2.094, 4.189)]
psi, Ax, Ay = ansatz2(cores); psi, Ax, Ay, _ = relax(psi, Ax, Ay, LAMS, 8000)
held = energy(psi, Ax, Ay, LAMS); held_tg = [q for *_, q in tangles(psi)]
sector33 = {"held electron (three (1,1) together)": held,
            "three (1,1) far apart": 3 * price["(1, 1)"],
            "(2,2) + (1,1) apart": price["(2, 2)"] + price["(1, 1)"],
            "one merged (3,3)": price["(3, 3)"],
            "six half tangles apart": 3 * (price["(1, 0)"] + price["(0, 1)"])}
low = min(sector33, key=sector33.get)
check("S2 the held electron is the lowest state with its counts (3, 3)", low.startswith("held") and held_tg.count((1, 1)) == 3,
      {"price_alone": {k: round(v, 3) for k, v in price.items()}, "sector_3_3": {k: round(v, 3) for k, v in sector33.items()}})

# S3: heavier states with the same counts as lighter pieces have open channels; one actually goes.
open_ch = {"(2,2) -> (1,1) + (1,1)": (price["(2, 2)"], 2 * price["(1, 1)"]),
           "(1,-1) -> (1,0) + (0,-1)": (price["(1, -1)"], price["(1, 0)"] + price["(0, -1)"]),
           "(3,3) -> held electron": (price["(3, 3)"], held)}
psi, Ax, Ay = ansatz2([((2, 2), (0.0, 0.0))])
psi[:, 1:-1, 1:-1] += 0.02 * rng.normal(size=(2, N - 2, N - 2))
psi, Ax, Ay, _ = relax(psi, Ax, Ay, LAMS, 3000); after22 = [q for *_, q in tangles(psi)]
store["split22"] = np.abs(psi[1]).tolist()
check("S3 heavier tangles fall into lighter ones with the same counts", all(a > b for a, b in open_ch.values()) and sorted(after22) == [(1, 1), (1, 1)],
      {"channels": {k: [round(a, 3), round(b, 3), round(a - b, 3)] for k, (a, b) in open_ch.items()}, "(2,2) left alone became": after22})

# S4: the two ways out of the held electron: lose a whole strand, or split one strand in half.
R = 1.8; ds = [R, 4.0, 6.0, 8.0, 10.0]
two = [((1, 1), (-R / 2, R * 0.866)), ((1, 1), (-R / 2, -R * 0.866))]
whole = [pinned(two + [((1, 1), (d, 0.0))]) for d in ds]
half = [pinned(two + [((1, 0), (R, 0.0)), ((0, 1), (d, 0.0))]) for d in ds]
store["pull"] = dict(d=ds, whole=whole, half=half)
slope_w = (whole[-1] - whole[-2]) / 2; slope_h = (half[-1] - half[-2]) / 2
check("S4 a whole strand comes out at a capped cost, half a strand is held by a cost that keeps rising",
      whole[-1] - whole[0] < 0.5 and slope_w < 0.03 and slope_h > 0.07 and half[-1] - half[0] > 3 * (whole[-1] - whole[0]),
      {"d": ds, "lose_whole_strand": [round(x - whole[0], 3) for x in whole], "split_a_strand": [round(x - half[0], 3) for x in half],
       "end_slopes_per_unit": [round(slope_w, 3), round(slope_h, 3)]})

# S5-S6: point model (4.4.29.12): three equal bodies in the Morse pull fitted to the tangles' pair energies,
# under a small random jiggle (Langevin heat bath of strength T). Escape: one body more than 12 from the centre.
Dm, Am, RE = 0.1441, 0.5003, 3.745
def dV(r): e = np.exp(-Am * (r - RE)); return 2 * Dm * Am * (1 - e) * e
def acc(q):
    a = np.zeros_like(q)
    for i, j in ((0, 1), (0, 2), (1, 2)):
        d = q[..., j, :] - q[..., i, :]; r = np.linalg.norm(d, axis=-1, keepdims=True); f = dV(r) * d / r
        a[..., i, :] += f; a[..., j, :] -= f
    return a
qT = RE / np.sqrt(3) * np.array([[1, 0], [-.5, np.sqrt(3) / 2], [-.5, -np.sqrt(3) / 2]])
def escapes(T, n, tmax, dt=0.1, gam=0.05, seed=0):
    g = np.random.default_rng(seed); q = np.repeat(qT[None], n, 0); p = g.normal(0, np.sqrt(T), (n, 3, 2)); p -= p.mean(1, keepdims=True)
    tb = np.full(n, np.inf); c1 = np.exp(-gam * dt); c2 = np.sqrt((1 - c1 ** 2) * T)
    for k in range(int(tmax / dt)):
        p += 0.5 * dt * acc(q); q += 0.5 * dt * p; p = c1 * p + c2 * g.normal(size=p.shape); q += 0.5 * dt * p; p += 0.5 * dt * acc(q)
        if k % 10 == 0:
            far = np.linalg.norm(q - q.mean(1, keepdims=True), axis=-1).max(1) > 12; tb[far & np.isinf(tb)] = k * dt
    return tb
edge = 2 * Dm  # from three bound pairs (-3D) to one pair plus a free body (-D)
runs = {}
for T, tmax in ((0.04, 9000), (0.05, 5000), (0.065, 3000)):
    tb = escapes(T, 120, tmax, seed=int(T * 1000)); f = np.isfinite(tb); lag = tb[f].min()
    tau = ((np.where(f, tb, tmax) - lag).sum()) / f.sum()          # maximum likelihood with runs still holding
    ks = stats.kstest(tb[f] - lag, "expon", args=(0, tau)).pvalue if f.all() else stats.kstest(tb[f] - lag, lambda x: (1 - np.exp(-x / tau)) / (1 - np.exp(-(tmax - lag) / tau))).pvalue
    runs[T] = dict(escaped=float(f.mean()), lag=float(lag), tau=float(tau), half_life=float(np.log(2) * tau), ks_p=float(ks), edge_over_T=float(edge / T))
    store.setdefault("surv", {})[T] = np.sort(tb[f]).tolist()
check("S5 under a small jiggle, escape times are exponential: a fixed half-life", all(r["ks_p"] > 0.05 for T, r in runs.items() if r["edge_over_T"] > 5),
      {str(T): {k: round(v, 3) for k, v in r.items()} for T, r in runs.items()})
Ts = np.array(sorted(runs)); slope, icpt = np.polyfit(1 / Ts, np.log([runs[T]["tau"] for T in Ts]), 1)
check("S6 the half-life grows exponentially with edge height over jiggle (Arrhenius)", 0.12 < slope < edge,
      {"fitted_activation": round(float(slope), 3), "energy_edge": round(edge, 3), "ratio": round(float(slope / edge), 2)})

json.dump(results, open("results.json", "w"), indent=1)
json.dump({k: v for k, v in store.items() if k != "s1_last"}, open("figure_data.json", "w"))
print(f"{sum(passed)}/{len(passed)} passed")
