"""4.4.29.11 A quark: does its odd strand keep its place among the three held tangles (colour)?

Checks Q1-Q4. Run through tools/run_checks.py. Pure numpy, about 25 s.
Same crowd as 4.4.29.10: each site carries a pair of the law's coils, psi_1 stiff (lam = 8) and psi_2 stretchy
(lam = 1/4), sharing a turn on every link (charge e = 1, grid spacing h = 0.5). A tangle is labelled by its turns
in each coil, (n1, n2). The electron's strands are (1, 1). Bilson-Thompson's up quark has two twisted strands and one
untwisted one, so we try three kinds of odd strand: (1, -1) (no charge, the faithful untwisted strand), (1, 0) and (0, 1).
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
R0 = 1.8
def run(odd, slot, steps):
    kinds = [(1, 1)] * 3; kinds[slot] = odd
    cores = [(kinds[k], (R0 * np.cos(0.2 + 2 * np.pi * k / 3), R0 * np.sin(0.2 + 2 * np.pi * k / 3))) for k in range(3)]
    psi, Ax, Ay = ansatz2(cores)
    psi, Ax, Ay, out = relax(psi, Ax, Ay, LAMS, steps, rec=tangles, every=steps // 4)
    B = (Ax[:-1, :-1] + Ay[1:, :-1] - Ax[:-1, 1:] - Ay[:-1, :-1]) / h
    return {"tangles_over_time": [t for _, t in out] + [tangles(psi)], "energy": energy(psi, Ax, Ay, LAMS),
            "flux": float(B.sum() * h * h / (2 * np.pi)), "w": [abs(psi[0]).round(3).tolist(), abs(psi[1]).round(3).tolist()]}
def far(tg): return max((np.hypot(x, y) for x, y, _ in tg), default=0.0)

# Q1 Miss: the faithful untwisted strand doesn't hold. (1, -1) turns the two coils opposite ways, so it carries no
# charge, as an untwisted ribbon should. In the cluster it splits into a (1, 0) and a (0, 1) piece, the electron
# strands split too, and the stiff pieces drift outward.
q1 = run((1, -1), 0, 8000)
t_end = q1["tangles_over_time"][-1]
check("Q1 miss: an uncharged odd strand splits into half-tangles that drift apart",
      any(q == (1, 0) for *_, q in t_end) and len(t_end) > 3 and far(t_end) > 2 * R0,
      {"pieces_at_end": [q for *_, q in t_end], "farthest_piece": round(far(t_end), 2), "started_within": R0})

# Q2 Miss: an odd strand that turns only the stiff coil, (1, 0), doesn't hold either: the whole cluster comes apart
# into half-tangles, the stretchy halves gathering in the middle and the stiff halves spreading out.
q2 = run((1, 0), 0, 10000)
t2 = q2["tangles_over_time"][-1]
check("Q2 miss: an odd strand on the stiff coil only breaks the cluster into half-tangles",
      sum(q == (1, 0) for *_, q in t2) >= 2 and not any(q == (1, 1) for *_, q in t2),
      {"pieces_at_end": [(round(x, 1), round(y, 1), q) for x, y, q in t2]})

# Q3 An odd strand that turns only the stretchy coil, (0, 1), holds. Wherever it starts (each of the three places),
# it ends in the middle of a row of three, with the two full strands on either side, and the energy is the same
# every time. The row points a different way each time: the three starts give one state, turned.
q3 = {slot: run((0, 1), slot, 10000) for slot in (0, 1, 2)}
ends = {s: r["tangles_over_time"][-1] for s, r in q3.items()}
def odd_at(tg): return [(x, y) for x, y, q in tg if q == (0, 1)]
def row_angle(tg):
    p = [(x, y) for x, y, q in tg if q == (1, 1)]
    return float(np.degrees(np.arctan2(p[1][1] - p[0][1], p[1][0] - p[0][0])) % 180) if len(p) == 2 else None
Es = [q3[s]["energy"] for s in (0, 1, 2)]
check("Q3 an odd strand on the stretchy coil holds, always in the middle; three starts, one state turned",
      all(len(t) == 3 and len(odd_at(t)) == 1 and np.hypot(*odd_at(t)[0]) < 0.75 for t in ends.values())
      and (max(Es) - min(Es)) / min(Es) < 1e-3 and len({round(row_angle(t)) for t in ends.values()}) == 3,
      {"odd_strand_at": {s: odd_at(t) for s, t in ends.items()}, "full_strands": {s: [(x, y) for x, y, q in t if q == (1, 1)] for s, t in ends.items()},
       "row_direction_deg": {s: round(row_angle(t), 1) for s, t in ends.items()}, "energies": [round(e, 4) for e in Es]})

# Q4 Miss: the charge comes out wrong. The held quark's field carries 2.5 turns against the electron's 3, a ratio of
# 5/6. Bilson-Thompson's up quark has 2/3; that would need an odd strand with no charge, which is Q1's, and it splits.
flux = q3[0]["flux"]
check("Q4 miss: the held quark carries 5/6 of the electron's charge, not 2/3", abs(flux - 2.5) < 0.02,
      {"quark_flux_turns": round(flux, 4), "electron_flux_turns": 3, "ratio": round(flux / 3, 4), "bilson_thompson_up": round(2 / 3, 4)})

store = {"q1": q1["tangles_over_time"], "q2": q2["tangles_over_time"], "q3_ends": ends, "q3_w": q3[0]["w"],
         "q3_tangles": {s: r["tangles_over_time"] for s, r in q3.items()}}
json.dump({"store": store, **results}, open("results.json", "w"), default=str)
print(f"{sum(passed)} of {len(passed)} checks pass")
