"""4.4.29.6 Tangles in 3D: the law's coils in a 3D crowd make tangle lines; can they knot?
Checks T1-T5. Run through tools/run_checks.py. Pure numpy, about 15 s.
Same crowd as 4.4.29.4 and 4.4.29.5, now in 3D: coils u = width * e^{i theta}; neighbours pay the law's misfit
|u_i - u_j|^2 / 2; widths away from 1 pay (|u|^2 - 1)^2 / 2 (Ginzburg-Landau, healing length 1, put in by hand).
"""
import json
from collections import deque
import numpy as np

results, passed, store = {}, [], {}
N, L = 48, 12.0
g = np.linspace(-L, L, N); h = float(g[1] - g[0])
X, Y, Z = np.meshgrid(g, g, g, indexing="ij")
DT_PER_STEP = 0.15 * h * h


def check(name, ok, detail):
    passed.append(bool(ok))
    results[name] = {"pass": bool(ok), **detail}
    print(f"{name}: {'PASS' if ok else 'FAIL'}  {detail}")


def relax(u, steps, record=None, every=20):
    """Steepest descent on misfit + width cost, edge held (the rest of the crowd)."""
    out = []; u = u.astype(np.complex64)
    for t in range(steps):
        if record and t % every == 0:
            out.append((t, record(u)))
        c = u[1:-1, 1:-1, 1:-1]
        lap = (u[2:, 1:-1, 1:-1] + u[:-2, 1:-1, 1:-1] + u[1:-1, 2:, 1:-1] + u[1:-1, :-2, 1:-1]
               + u[1:-1, 1:-1, 2:] + u[1:-1, 1:-1, :-2] - 6 * c) / h ** 2
        u[1:-1, 1:-1, 1:-1] = c + DT_PER_STEP * (lap - (abs(c) ** 2 - 1) * c)
    return u, out


def loops(u, thr=0.35):
    """The tangle lines: sites where the width has dropped, grouped into connected pieces."""
    pts = set(map(tuple, np.argwhere(abs(u) < thr))); groups = []
    while pts:
        q = deque([pts.pop()]); grp = [q[0]]
        while q:
            a, b, c = q.popleft()
            for da in (-1, 0, 1):
                for db in (-1, 0, 1):
                    for dc in (-1, 0, 1):
                        p = (a + da, b + db, c + dc)
                        if p in pts:
                            pts.remove(p); q.append(p); grp.append(p)
        groups.append(np.array(grp))
    return groups


def gap(groups):
    if len(groups) != 2:
        return None
    a, b = groups[0] * h, groups[1] * h
    return float(np.sqrt(((a[:, None, :] - b[None, :, :]) ** 2).sum(-1)).min())


def ring_phase(cx, cy, cz, R, plane):
    x, y, z = X - cx, Y - cy, Z - cz
    if plane == "xy":
        return np.arctan2(z, np.hypot(x, y) - R)
    return np.arctan2(y, np.hypot(x, z) - R)


def circle(cx, cy, cz, R, plane, n=400):
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    if plane == "xy":
        return np.stack([cx + R * np.cos(t), cy + R * np.sin(t), cz + 0 * t], 1)
    return np.stack([cx + R * np.cos(t), cy + 0 * t, cz + R * np.sin(t)], 1)


def gauss_link(A, B):
    dA = np.roll(A, -1, 0) - A; dB = np.roll(B, -1, 0) - B
    r = A[:, None, :] - B[None, :, :]
    return float((np.einsum("ijk,ijk->ij", r, np.cross(dA[:, None, :], dB[None, :, :]))
                  / np.linalg.norm(r, axis=-1) ** 3).sum() / (4 * np.pi))


# T1 In 3D a tangle is a line, and a closed line shrinks. A ring of coils turning once round a circle relaxes by
# moving inward at a speed of 1/R (motion by curvature: the line has tension), so R^2 falls linearly at rate 2.
def ring_radius(u):
    m = abs(u) < 0.35
    return float(np.hypot(X[m], Y[m]).mean()) if m.any() else 0.0
_, rec = relax(np.exp(1j * ring_phase(0, 0, 0, 7.0, "xy")), 700, record=ring_radius, every=50)
ts = np.array([t for t, r in rec if r > 2.5 and t > 0]) * DT_PER_STEP
R2 = np.array([r for t, r in rec if r > 2.5 and t > 0]) ** 2
slope = float(np.polyfit(ts, R2, 1)[0])
store["ring"] = {"t": [t * DT_PER_STEP for t, _ in rec], "R": [r for _, r in rec]}
check("T1 a closed tangle line has tension and shrinks (R^2 falls at rate 2)", abs(slope + 2) < 0.4,
      {"dR2_dt": round(slope, 3), "predicted": -2.0, "vanished_by_time": round(next(t for t, r in rec if t > 0 and r == 0) * DT_PER_STEP, 2)})

# T2 Two tangle rings linked once (each passes through the other) can't shrink away without crossing. They meet,
# the two loops become one at a spot where the width is zero, and the link is gone.
A, B = circle(-2.5, 0, 0, 5, "xy"), circle(2.5, 0, 0, 5, "xz")
lk = gauss_link(A, B)
u0 = np.exp(1j * (ring_phase(-2.5, 0, 0, 5, "xy") + ring_phase(2.5, 0, 0, 5, "xz")))
snaps = {}
def rec_link(u):
    gr = loops(u)
    return len(gr), gap(gr), [x.tolist() for x in gr]
_, recL = relax(u0, 400, record=rec_link, every=10)
counts = [c for _, (c, _, _) in recL]
first_two = next(i for i, c in enumerate(counts) if c == 2)
merge = next(i for i, c in enumerate(counts) if i > first_two and c == 1)
store["linked"] = {"t": [t * DT_PER_STEP for t, _ in recL], "count": counts, "gap": [gp for _, (_, gp, _) in recL],
                   "before": recL[first_two][1][2], "after": recL[merge][1][2]}
check("T2 linked tangle rings must pass through each other: two loops become one", abs(lk - round(lk)) < 1e-3 and abs(round(lk)) == 1
      and all(c == 2 for c in counts[first_two:merge]),
      {"linking_number_at_start": round(lk, 4), "loops_over_time": counts[:merge + 3],
       "merged_at_time": round(recL[merge][0] * DT_PER_STEP, 2)})

# T3 Control: the same two rings unlinked and stacked on one axis, at the same closest distance (2.5), never touch.
# Each shrinks and the gap only grows. Kept alongside: two unlinked rings side by side in one plane do merge, because
# their near sides point opposite ways and opposite strands attract. So in one coil nothing protects a tangle: a link
# forces the strands through each other, and opposite strands that come close go through each other anyway.
A2, B2 = circle(0, 0, -1.25, 5, "xy"), circle(0, 0, 1.25, 5, "xy")
u1 = np.exp(1j * (ring_phase(0, 0, -1.25, 5, "xy") + ring_phase(0, 0, 1.25, 5, "xy")))
_, recU = relax(u1, 400, record=lambda u: (len(loops(u)), gap(loops(u))), every=20)
gaps_u = [gp for _, (c, gp) in recU if gp is not None]
cnt_u = [c for _, (c, _) in recU]
u2 = np.exp(1j * (ring_phase(-6.25, 0, 0, 5, "xy") + ring_phase(6.25, 0, 0, 5, "xy")))
_, recS = relax(u2, 60, record=lambda u: len(loops(u)), every=20)
store["unlinked"] = {"t": [t * DT_PER_STEP for t, _ in recU], "count": cnt_u, "gap": [gp for _, (_, gp) in recU]}
check("T3 control: unlinked stacked rings never touch", abs(gauss_link(A2, B2)) < 1e-6 and 1 not in cnt_u
      and len(gaps_u) > 5 and all(b >= a - 1e-6 for a, b in zip(gaps_u, gaps_u[1:])),
      {"linking_number": round(gauss_link(A2, B2), 6), "gaps": [round(x, 2) for x in gaps_u], "loops_over_time": cnt_u,
       "kept_side_by_side_rings_merge": [c for _, c in recS]})

# T4 Two coils together (the pair of law arrows that built the qubit's Bloch helix on 4.4.29.2) make a field whose
# knot count is a whole number. Pair them by the Hopf map: the pair's width never drops to zero, so no line can
# swap. Its knot count H = (1/4 pi^2) * integral of a . curl a (a = Im(z^dagger grad z)) stays put when the pair is
# deformed smoothly. Each coil alone still has a zero line (a circle for z1, the vertical axis for z2), and those
# two lines are linked once: the knot is the link between the two coils' tangles.
def two_coils(s):
    x, y, z = X / s, Y / s, Z / s; r2 = x * x + y * y + z * z
    z1, z2 = (r2 - 1 + 2j * z) / (r2 + 1), 2 * (x + 1j * y) / (r2 + 1)
    return z1, z2
def hopf_count(z1, z2):
    nrm = np.sqrt(abs(z1) ** 2 + abs(z2) ** 2); z1, z2 = z1 / nrm, z2 / nrm
    g1, g2 = np.gradient(z1, h), np.gradient(z2, h)
    a = [np.imag(np.conj(z1) * g1[i] + np.conj(z2) * g2[i]) for i in range(3)]
    da = [np.gradient(ai, h) for ai in a]
    curl = [da[2][1] - da[1][2], da[0][2] - da[2][0], da[1][0] - da[0][1]]
    return float(sum(a[i] * curl[i] for i in range(3)).sum() * h ** 3 / (4 * np.pi ** 2))
z1, z2 = two_coils(2.5)
H0 = hopf_count(z1, z2)
th = 0.8 * np.exp(-((X - 1) ** 2 + Y ** 2 + (Z + 1) ** 2) / 8)
w1 = (np.cos(th) * z1 - np.sin(th) * z2) * np.exp(1j * 0.5 * np.sin(X / 3)); w2 = np.sin(th) * z1 + np.cos(th) * z2
H1 = hopf_count(w1, w2)
pair_width_min = float(np.sqrt(abs(z1) ** 2 + abs(z2) ** 2).min())
store["hopf"] = {"H": H0, "H_deformed": H1}
check("T4 two coils hold a knot: whole-number count, kept under smooth change", abs(abs(H0) - 1) < 0.1 and abs(H1 - H0) < 0.01 and pair_width_min > 0.5,
      {"knot_count": round(H0, 4), "after_smooth_deformation": round(H1, 4), "pair_width_min": round(pair_width_min, 3),
       "note": "short of 1 by the grid; the count can only jump if the pair's width hits zero, which it can't"})

# T5 Miss: the knot has no size of its own. With only the law's misfit, the pair's energy grows in proportion to
# the knot's size (Derrick's scaling in 3D), so a knot shrinks rather than sitting at a fixed size. Faddeev and
# Niemi hold it open with an extra (Skyrme-type) term the law doesn't supply.
def pair_energy(s):
    z1, z2 = two_coils(s); nrm = np.sqrt(abs(z1) ** 2 + abs(z2) ** 2); z1, z2 = z1 / nrm, z2 / nrm
    e = 0.0
    for f in (z1, z2):
        gr = np.gradient(f, h); e += sum((abs(q) ** 2).sum() for q in gr)
    return float(e * h ** 3 / 2)
E2, E4 = pair_energy(1.5), pair_energy(3.0)
check("T5 miss: a knot of two coils has no size of its own (energy grows with size)", 1.7 < E4 / E2 < 2.3,
      {"energy_size_1.5": round(E2, 2), "energy_size_3": round(E4, 2), "ratio": round(E4 / E2, 3), "scaling_prediction": 2.0})

json.dump({"results": results, "store": store}, open("results.json", "w"))
print(f"{sum(passed)} of {len(passed)} checks pass")
