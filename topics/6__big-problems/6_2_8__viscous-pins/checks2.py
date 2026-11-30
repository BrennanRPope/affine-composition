"""Round 2 checks for 6.2.8: charts that deform (numpy and scipy, a few seconds in all).

Groups:
  G  the algebra: the law's slice y = m x + b inside the affine charts y = m x + n conj(x) + b, how generators
     add in a merge, and why nothing past affine closes into a finite family
  H  the deformation ladder on the saved 2D encounters (runs2.py): how much each step buys
  K  reading each oval off its neighbours (Moore-Saffman / Kida patch in the neighbour's strain)
  L  the coarse 3D tubes (tubes3d.py)
"""
import json
import time
import numpy as np
from vpins import Box
from ovals import (mn_of_matrix, matrix_of_mn, self_gradient, steady_oval, gradient_at)

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


t_start = time.time()
rng = np.random.default_rng(7)

# ---------------- G. the algebra ----------------
# G1: a law element y = m x + b composes with another into one with no conjugate slope; a stretch needs n != 0
m1, b1, m2, b2 = (rng.normal() + 1j * rng.normal() for _ in range(4))
A12 = matrix_of_mn(m1, 0) @ matrix_of_mn(m2, 0)
mm, nn = mn_of_matrix(A12)
stretch = np.diag([2.0, 0.5])
ms, ns = mn_of_matrix(stretch)
check("G1 law elements (n = 0) compose to law elements; a stretch is not one (it needs a conjugate slope n)",
      abs(nn) < 1e-12 and abs(mm - m1 * m2) < 1e-12 and abs(ns) > 0.7,
      f"n of the product {abs(nn):.0e}; stretch diag(2, 1/2): m = {ms.real:.2f}, n = {ns.real:.2f}")

# G2: (m, n) composes as 2x2 matrices, and the oval's axis ratio is (|m| + |n|) / (|m| - |n|)
A = rng.normal(size=(2, 2))
B = rng.normal(size=(2, 2))
ma, na = mn_of_matrix(A)
mb, nb = mn_of_matrix(B)
mab, nab = mn_of_matrix(A @ B)
ok = abs(mab - (ma * mb + na * np.conj(nb))) < 1e-12 and abs(nab - (ma * nb + na * np.conj(mb))) < 1e-12
sv = np.linalg.svd(A, compute_uv=False)
ratio = (abs(ma) + abs(na)) / abs(abs(ma) - abs(na))
check("G2 affine charts compose as (m, n)(m', n') = (m m' + n conj(n'), m n' + n conj(m')); "
      "the oval's axis ratio is (|m| + |n|) / (|m| - |n|)", ok and abs(ratio - sv[0] / sv[1]) < 1e-10,
      f"axis ratio {ratio:.4f} vs singular values {sv[0] / sv[1]:.4f}")

# G3: generators add in a merge: L1 (z - c1) + L2 (z - c2) = (L1 + L2)(z - c), c = (L1 + L2)^-1 (L1 c1 + L2 c2)
L1, L2 = rng.normal(size=(2, 2)), rng.normal(size=(2, 2))
c1, c2 = rng.normal(size=2), rng.normal(size=2)
c = np.linalg.solve(L1 + L2, L1 @ c1 + L2 @ c2)
z = rng.normal(size=(2, 50))
lhs = L1 @ (z - c1[:, None]) + L2 @ (z - c2[:, None])
rhs = (L1 + L2) @ (z - c[:, None])
J = np.array([[0.0, -1.0], [1.0, 0.0]])
cr = np.linalg.solve(3 * J, 1 * J @ c1 + 2 * J @ c2)
check("G3 affine generators add exactly, about a matrix-weighted pin; for pure turns (the law's slice) the pin is "
      "the spin-weighted mean of round 1", np.abs(lhs - rhs).max() < 1e-12 and np.allclose(cr, (c1 + 2 * c2) / 3),
      "the round-1 rule D5 is the n = 0 case")

# G4: past affine nothing closes: the bracket of two quadratic vector fields is cubic
def bracket_degree(p, q):
    """Fields given as complex coefficient dicts {(i, j): a} for a z^i conj(z)^j (as a planar vector field).
    Returns the top total degree of [p, q] = (p . grad) q - (q . grad) p, using d/dz and d/dconj(z)."""
    def apply(f, g):   # (f . grad) g  for g = sum a z^i zb^j:  f * dg/dz + conj(f) * dg/dzb
        out = {}
        for (i, j), a in g.items():
            for (k, l), b in f.items():
                if i:
                    key = (i - 1 + k, j + l)
                    out[key] = out.get(key, 0) + a * i * b
                if j:
                    key = (i + l, j - 1 + k)
                    out[key] = out.get(key, 0) + a * j * np.conj(b)
        return out
    pq, qp = apply(p, q), apply(q, p)
    tot = {k: pq.get(k, 0) - qp.get(k, 0) for k in set(pq) | set(qp)}
    return max([i + j for (i, j), a in tot.items() if abs(a) > 1e-12], default=-1)


deg2 = bracket_degree({(0, 2): 1.0}, {(2, 0): 1j})
deg1 = bracket_degree({(1, 0): 1j, (0, 1): 0.5}, {(0, 1): 1.0, (0, 0): 2.0})
check("G4 affine fields close (bracket of degree-1 fields has degree <= 1); quadratic ones don't (degree 3): the "
      "deformations past affine form no finite family", deg1 <= 1 and deg2 == 3, f"degrees {deg1}, {deg2}")

# G5: the elliptical patch's own flow (Kirchhoff, Lamb art. 159) against the spectral solver
box = Box(256, 0.0)
Aax, Bax = 0.6, 0.3
x, y = box.X - np.pi, box.Y - np.pi
wpatch = ((x / Aax) ** 2 + (y / Bax) ** 2 < 1).astype(float)
u, v = box.velocity(np.fft.rfft2(wpatch))
i, dx = 128, 2 * np.pi / 256
uy = (u[i + 4, i] - u[i - 4, i]) / (8 * dx)
vx = (v[i, i + 4] - v[i, i - 4]) / (8 * dx)
Lself = self_gradient(np.diag([Aax ** 2, Bax ** 2]) / 4, np.pi * Aax * Bax)
check("G5 the oval patch's own flow inside: du/dy = -A/(A+B), dv/dx = B/(A+B) (Kirchhoff), as the solver finds",
      abs(uy - Lself[0, 1]) < 0.02 and abs(vx - Lself[1, 0]) < 0.02, f"solver {uy:.3f}, {vx:.3f}; formula "
      f"{Lself[0, 1]:.3f}, {Lself[1, 0]:.3f}")

# ---------------- H. the ladder on the saved encounters ----------------
R = json.load(open("runs2_results.json"))


def frame(name, t):
    return min(R[name]["frames"], key=lambda f: abs(f["t"] - t) + (0 if "ladder" in f else 100))


apart = [("same-far", 40), ("opposite-equal", 12), ("same-equal", 8), ("opposite-2to1", 24)]
gains = [frame(n, t)["round"] / frame(n, t)["oval"] for n, t in apart]
check("H1 one oval chart per vortex cuts the velocity error 2-4x while vortices are apart", min(gains) > 2.0,
      ", ".join(f"{n} t={t}: x{g:.1f}" for (n, t), g in zip(apart, gains)))
fm = frame("same-equal", 26)
check("H2 at merger one oval per vortex buys almost nothing (the deformation isn't uniform)",
      fm["oval"] / fm["round"] > 0.75, f"t=26: round {fm['round']:.3f}, oval {fm['oval']:.3f}")
worst = max(f["ladder"][2][0] for f in R["same-equal"]["frames"] if "ladder" in f and f["n"] == 2)
worst1 = max(f["ladder"][1][0] for f in R["same-equal"]["frames"] if "ladder" in f and f["n"] == 2)
check("H3 a stack of ovals, one per ring, plus the shift mode (m = 1) keeps the equal pair under 3% all the way "
      "through merger; ovals per ring alone peak near 11% (the merging cores are lopsided, which only m = 1 holds)",
      worst < 0.03 and worst1 > 0.05,
      f"worst {worst:.3f} with m <= 2, {worst1:.3f} with m = 0, 2")
post = [f for f in R["same-equal"]["frames"] if f["n"] == 1 and "ladder" in f]
check("H4 after the merge the error is the radial profile, not the shape: the round chart with the measured "
      "profile is under 3%, the round Gaussian 11%", max(f["ladder"][0][0] for f in post) < 0.03 and
      min(f["round"] for f in post) > 0.1, f"profile {max(f['ladder'][0][0] for f in post):.3f}, Gaussian "
      f"{min(f['round'] for f in post):.3f}")
fs = frame("same-4to1", 4)
check("H5 a stripped vortex needs the high modes (filaments): m <= 4 leaves 5%, m <= 8 halves it",
      fs["ladder"][4][0] > 0.04 and fs["ladder"][5][0] < 0.6 * fs["ladder"][4][0],
      f"t=4: m<=4 {fs['ladder'][4][0]:.3f}, m<=8 {fs['ladder'][5][0]:.3f}")

# ---------------- K. reading each oval off its neighbours ----------------
G_, s_ = 1.0, 0.15
w_ = G_ / (2 * np.pi * s_ ** 2)
Lx = gradient_at(np.pi - 0.5 + np.pi * 1j, [(np.pi + 0.5 + np.pi * 1j, 1.0, 0.15)])
lam0 = steady_oval(G_, s_ ** 2 / 2, Lx, 0.0)[0]
lam1 = steady_oval(G_, s_ ** 2 / 2, Lx, 2 / (2 * np.pi))[0]
e_ = 1 / (2 * np.pi)
check("K1 the steady oval in weak strain e with the pair turning at Omega: axis ratio 1 + e / (w/4 - Omega) "
      "(Moore-Saffman, Kida)", abs(lam0 - 1 - e_ / (w_ / 4)) < 0.01 and abs(lam1 - 1 - e_ / (w_ / 4 - 2 * e_)) < 0.01,
      f"{lam0:.3f} vs {1 + e_ / (w_ / 4):.3f}; {lam1:.3f} vs {1 + e_ / (w_ / 4 - 2 * e_):.3f}")
rows = []
for name in ("same-equal", "same-2to1", "same-far", "opposite-equal", "opposite-2to1"):
    for f in R[name]["frames"]:
        if f.get("v") and len(f["v"]) == 2 and f["t"] >= 4:
            for vv in f["v"]:
                if vv["pred"] and vv["pred"][0] < 3 and vv["e"] / vv["w"] < 0.025:
                    da = abs((vv["ang"] - vv["pred"][1] + np.pi / 2) % np.pi - np.pi / 2)
                    rows.append((name, (vv["lam"] - 1) / (vv["pred"][0] - 1), np.degrees(da)))
ratios = np.array([r[1] for r in rows])
angs = np.array([r[2] for r in rows])
check("K2 while the strain is weak (e/w < 0.025) the neighbours' flow gives each oval's direction to within 15 deg "
      "(along the line for same spin, across it for opposite) and its stretch to within a factor of two",
      np.percentile(angs, 90) < 15 and 0.5 < np.median(ratios) < 2 and len(rows) > 50,
      f"{len(rows)} ovals: angle off median {np.median(angs):.0f} deg, 90th pct {np.percentile(angs, 90):.0f}; "
      f"stretch measured / predicted median {np.median(ratios):.2f}")


def lost_at(name, j):
    for f in R[name]["frames"]:
        if f.get("v") and len(f["v"]) == 2:
            p = f["v"][j]["pred"]
            if p is None or p[0] > 3:
                return f["t"]
    return None


def merged_at(name):
    return next((f["t"] for f in R[name]["frames"] if f["n"] < 2), None)


eq_lost, eq_merge = lost_at("same-equal", 0), merged_at("same-equal")
w21_lost, w21_merge = lost_at("same-2to1", 1), merged_at("same-2to1")
w41_lost, w41_merge = lost_at("same-4to1", 1), merged_at("same-4to1")
calm = [lost_at(n, j) for n in ("same-far", "opposite-equal", "opposite-2to1") for j in (0, 1)]
check("K3 when the neighbours' strain leaves no near-round steady oval, the vortex is about to merge or be "
      "stripped; where one always exists, nothing merges", eq_lost is not None and eq_lost < eq_merge
      and w21_lost is not None and w21_lost < w21_merge and w41_lost is not None and w41_lost <= w41_merge
      and all(c is None for c in calm),
      f"equal pair lost t={eq_lost}, merged t={eq_merge}; 2:1 weak lost t={w21_lost}, gone t={w21_merge}; "
      f"4:1 weak lost t={w41_lost}, gone t={w41_merge}; far pair and dipoles never lose it")

# ---------------- L. the coarse 3D tubes ----------------
T3 = json.load(open("tubes3d_results.json"))


def flattest(name):
    return max(max(r["tube1"][0], r["tube2"][0]) for r in T3[name])


fl = {n: flattest(n) for n in T3}
check("L1 same-spin parallel tubes flatten most (they start to merge, as in 2D); tubes crossing at 45, 90 or 135 "
      "degrees flatten only a little (they meet over a short stretch); our first guess, that crossing tubes squash "
      "more, missed and is kept as a bound", fl["parallel"] > 2 and max(fl["orthogonal"], fl["angle-45"], fl["angle-135"])
      < 1.35, ", ".join(f"{n} {v:.2f}" for n, v in fl.items()))
ap = T3["antiparallel"]
squashed = [r for r in ap if r["tube1"][0] > 1.3]
check("L2 antiparallel tubes (opposite spin) flatten across the line between them, like the 2D dipole",
      len(squashed) > 2 and min(r["tube1"][1] for r in squashed) > 60,
      f"{len(squashed)} frames flatter than 1.3, long axis {min(r['tube1'][1] for r in squashed):.0f} to "
      f"{max(r['tube1'][1] for r in squashed):.0f} deg from the line")
frac = 1 - ap[-1]["circ_x"] / ap[0]["circ_x"]
frac0 = 1 - ap[-1]["circ_x0"] / ap[0]["circ_x0"]
check("L3 the antiparallel pair starts to reconnect where the bend brings it closest: circulation along the tubes "
      "through the crest plane falls three times faster than through the far plane (plain spreading)",
      frac > 0.1 and frac > 3 * frac0, f"crest plane down {100 * frac:.0f}%, far plane {100 * frac0:.0f}% by "
      f"t = {ap[-1]['t']:.0f}")

n_pass = sum(results)
print(f"{n_pass} of {len(results)} checks pass  ({time.time() - t_start:.1f} s)")
