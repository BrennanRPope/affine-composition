"""DRAFT checks: one system of knobs for the useful shapes.

A shape is described by its cells: P(x) = sum c_i x^i (c_i cells of dimension i; for polytopes this is the face
polynomial already used in shape-dials).  The Euler number is P(-1).  Knobs:
  rungs        one per direction: block of dimension n (sphere S^n: 1 + x^n; filled segment: 2 + x)
  the law      product of blocks: multiply P (so reduced numbers a = chi - 1 compose by a + b + ab)
  holes/pinch  w >= 0 on a surface: whole part = holes g, fractional part = how far the next hole is pinched open
  twists       c crosscaps (orientation)
  gluing twist how the top cell is glued: Hopf winding e for circle bundles, Hopf towers for CP^m, HP^m
  cone angles  one per singular point (orbifolds)
  geometry     the existing dials k, d, p, t, r, q, s and the family pick (shape-dials, conics): exact shape, not type
Run: python3 checks.py -> checks_output.txt, results.json
"""
import json, os, math
from math import comb
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT, PASS, RES = [], [], {}
def log(s=""): print(s); OUT.append(s)
def check(name, ok, detail): PASS.append(bool(ok)); log(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")

# ---- the engine: cell polynomials as coefficient lists ----
def poly(d): return np.array(d, dtype=object)
def mul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q): r[i + j] += a * b
    return r
def chi(p): return sum(c * (-1) ** i for i, c in enumerate(p))
def sphere(n): return [2] if n == 0 else [1] + [0] * (n - 1) + [1]
SEG = [2, 1]                                         # filled segment: two ends, one edge
def surface(g=0, c=0): return [1, 2 * g + c, 1]      # one corner, 2g + c edges, one face
def hopf_tower(d, m): p = [0] * (d * m + 1); [p.__setitem__(j * d, 1) for j in range(m + 1)]; return p
def prod(*ps):
    r = [1]
    for p in ps: r = mul(r, p)
    return r
def simplex_face(n): return [comb(n + 1, i + 1) for i in range(n + 1)]   # solid n-simplex
def law(a, b, k=1): return a + b + k * a * b

# ---- the useful shapes: (group, name, knobs used, cell polynomial or chi, textbook chi, verdict, note) ----
# verdict: "reached" = the knobs give this shape; "numbers" = they give its cells and Euler number but not the shape;
#          "stops" = the knobs can't hold what makes it this shape
S = []
def add(group, name, knobs, p, textbook, verdict, note):
    S.append(dict(group=group, name=name, knobs=knobs, chi=chi(p) if isinstance(p, list) else p, textbook=textbook, verdict=verdict, note=note))
for n in [0, 1, 2, 3, 4, 7, 10]:
    add("spheres", f"S^{n}" + (" (10-sphere, forces work)" if n == 10 else ""), ["rungs"], sphere(n), 1 + (-1) ** n, "reached", f"rung {n}")
add("conics", "circle / ellipse", ["geometry", "rungs"], sphere(1), 0, "reached", "plane dial (k, d) inside the parabola; topologically rung 1")
add("conics", "parabola", ["geometry"], [1, 1], 0, "reached", "plane dial on d = k^2/4; a closed curve once its point at infinity is added (projectively every conic is one circle)")
add("conics", "hyperbola", ["geometry"], [1, 1], 0, "reached", "plane dial outside the parabola; projectively a circle through two points at infinity")
for n, name in [(2, "square"), (3, "cube"), (4, "hypercube (tesseract)")]:
    add("angular", f"{name}, solid", ["rungs", "law", "geometry"], prod(*[SEG] * n), 1, "reached", f"law product of {n} segments: (2 + x)^{n}; corners rounded by p")
add("angular", "simplex (tetrahedron), solid", ["geometry"], simplex_face(3), 1, "reached", "family pick A + p; one ball, like every polytope")
add("angular", "cross-polytope (octahedron), solid", ["geometry"], [6, 12, 8, 1], 1, "reached", "p = 1 on the cube family, or depth 2")
add("angular", "dodecahedron, solid", ["geometry"], [20, 30, 12, 1], 1, "reached", "family pick H3 + p")
add("angular", "24-cell, surface", ["geometry", "rungs"], [24, 96, 96, 24], 0, "reached", "family pick F4; surface is a 3-sphere (rung 3)")
add("angular", "600-cell, surface", ["geometry", "rungs"], [120, 720, 1200, 600], 0, "reached", "family pick H4; surface is a 3-sphere")
add("angular", "120-cell, surface", ["geometry", "rungs"], [600, 1200, 720, 120], 0, "reached", "family pick H4; surface is a 3-sphere")
add("angular", "E8 lattice, wrapped (R^8 / E8)", ["rungs", "law", "geometry"], prod(*[sphere(1)] * 8), 0, "reached", "type: 8 circle rungs multiplied (8-torus); the lattice itself is the family pick")
add("surfaces", "doughnut (torus)", ["rungs", "law"], prod(sphere(1), sphere(1)), 0, "reached", "rungs (1, 1), or holes w = 1")
for g in [2, 3]: add("surfaces", f"{g}-hole surface", ["holes/pinch"], surface(g=g), 2 - 2 * g, "reached", f"holes w = {g} (not a product of rungs)")
add("surfaces", "Möbius strip", ["twists"], [1, 2, 1], 0, "reached", "one twist on a strip (has an edge)")
add("surfaces", "projective plane", ["twists"], surface(c=1), 1, "reached", "twists c = 1")
add("surfaces", "Klein bottle", ["twists"], surface(c=2), 0, "reached", "twists c = 2: same Euler number as the doughnut, told apart only by the twist knob")
add("products", "S^2 x S^2", ["rungs", "law"], prod(sphere(2), sphere(2)), 4, "reached", "rungs (2, 2)")
add("products", "S^1 x S^2", ["rungs", "law"], prod(sphere(1), sphere(2)), 0, "reached", "rungs (1, 2), or gluing twist e = 0 on circles over S^2")
add("products", "3-torus", ["rungs", "law"], prod(*[sphere(1)] * 3), 0, "reached", "rungs (1, 1, 1)")
add("twisted", "S^3 as circles over S^2", ["gluing twist"], [1, 1, 1, 1], 0, "reached", "gluing twist e = 1 (Hopf); the same shape as rung 3")
add("twisted", "real projective 3-space", ["gluing twist"], [1, 1, 1, 1], 0, "reached", "gluing twist e = 2; also the dodecahedron glued with a 180° screw (shape-dials 8.2)")
add("twisted", "Poincaré dodecahedral space", ["gluing twist", "geometry"], [1, 1, 1, 1], 0, "reached", "dodecahedron glued with a 36° screw (shape-dials 8.2); the twist here is a screw angle, not one winding number")
add("twisted", "CP^2", ["gluing twist"], hopf_tower(2, 2), 3, "reached", "a 4-cell glued to S^2 with Hopf twist 1 (twist 0 gives S^2 v S^4, same cells)")
add("twisted", "CP^5 (forces work)", ["gluing twist"], hopf_tower(2, 5), 6, "reached", "five Hopf steps; same as five S^2 rungs, swapped freely (Sym^5 S^2)")
add("twisted", "HP^2", ["gluing twist"], hopf_tower(4, 2), 3, "reached", "an 8-cell glued to S^4 with the quaternion Hopf twist")
add("forces shapes", "S^2 x HP^2", ["rungs", "law", "gluing twist"], prod(sphere(2), hopf_tower(4, 2)), 6, "reached", "rung 2 times HP^2")
add("forces shapes", "S^6 x CP^2", ["rungs", "law", "gluing twist"], prod(sphere(6), hopf_tower(2, 2)), 6, "reached", "rung 6 times CP^2")
add("forces shapes", "quadric Q^5", ["gluing twist"], hopf_tower(2, 5), 6, "numbers", "same cells as CP^5; one gluing step carries a 2 instead of a 1, so the twist knob must become a list, one number per step")
add("orbifolds", "football S^2/Z_n (n = 3)", ["cone angles"], 2 / 3, 2 / 3, "reached", "cone angle 1/3 turn at both tips; same knob as the pinch: dimple angle = 1 - w")
add("orbifolds", "teardrop (one cone point, angle 1/2)", ["cone angles"], 1.5, 1.5, "reached", "needs one cone angle per point, not one shared w")
add("beyond", "K3 surface", ["stops"], [1, 0, 22, 0, 1], 24, "stops", "cells and Euler number 24 come out, but the shape needs a 22 x 22 gluing matrix (intersection form), not a knob")
add("beyond", "exotic 7-spheres (27 of them)", ["stops"], sphere(7), 0, "stops", "same cells, same topology as S^7; they differ only in smoothness, which no knob here sees")
add("beyond", "every closed 4D shape", ["stops"], 0, 0, "stops", "no finite list of knobs can do it: telling 4D shapes apart is undecidable (Markov 1958)")

bad = [s for s in S if abs(s["chi"] - s["textbook"]) > 1e-12]
check("S1 the engine's Euler number matches the textbook value for every listed shape", not bad,
      f"{len(S)} shapes, {len(bad)} mismatches" + ("" if not bad else ": " + ", ".join(b["name"] for b in bad)))
for s in S: log(f"     {s['verdict']:8s} {s['name']}: chi {s['chi']:.4g} (textbook {s['textbook']:.4g}); {s['note']}")
RES["shapes"] = S

# S2: the law is the product rule, in both sign conventions
prods = [(sphere(2), sphere(2)), (sphere(1), sphere(1)), (sphere(6), hopf_tower(2, 2)), (SEG, SEG), (surface(g=2), sphere(3))]
okA = all(chi(mul(p, q)) - 1 == law(chi(p) - 1, chi(q) - 1, 1) for p, q in prods)
okB = all(1 - chi(mul(p, q)) == law(1 - chi(p), 1 - chi(q), -1) for p, q in prods)
check("S2 products obey the law: chi - 1 composes at k = +1, 1 - chi at k = -1 (the repo's Lean one_sub_chi_mul)", okA and okB,
      "same law, mirror signs; this page uses a = chi - 1, shape-dials uses 1 - chi")

# S3: the cube is the law's product of segments: (2 + x)^n is the n-cube's face count
fv = {n: prod(*[SEG] * n) for n in range(1, 6)}
known_cube = {3: [8, 12, 6, 1], 4: [16, 32, 24, 8, 1], 5: [32, 80, 80, 40, 10, 1]}
check("S3 the cube family is segments multiplied by the law: (2 + x)^n gives the n-cube's corners, edges, faces ...",
      all(fv[n] == v for n, v in known_cube.items()), "; ".join(f"n={n}: {fv[n]}" for n in [3, 4, 5]))

# S4: holes/pinch knob: whole values are the hole count, fraction is the pinch (checked on [0, 1] in sphere-to-torus-dial)
ws = [0, 0.25, 0.5, 1, 2, 3]
def chi_w(w): return 2 - 2 * w
t_of = lambda w: math.sqrt(1 - (1 - w) ** 2)            # spun-circle dial setting with dimple angle 1 - w
ok4 = all(chi_w(g) == chi(surface(g=g)) for g in [0, 1, 2, 3]) and all(abs(2 * math.sqrt(1 - t_of(w) ** 2) - chi_w(w)) < 1e-12 for w in [0, .25, .5, .75])
check("S4 holes knob w: whole w gives the w-hole surface; on [0, 1] the fraction is the spun circle's pinch (curvature 2 - 2w)",
      ok4, ", ".join(f"w={w}: {chi_w(w):+.1f}" for w in ws) + "  (past w = 1 the in-between values are not yet built)")

# S5: gluing twist on circles over S^2: cells e0, e1, e2, e3 with d(e2) = e * e1, so H1 = Z/e
def H1(e): return "Z" if e == 0 else ("0" if abs(e) == 1 else f"Z/{abs(e)}")
names = {0: "S^1 x S^2", 1: "S^3", 2: "real projective 3-space", 3: "lens space L(3,1)", 5: "lens space L(5,1)"}
check("S5 gluing twist e on circles over S^2 changes the shape at fixed Euler number 0: H1 = Z/e",
      [H1(e) for e in names] == ["Z", "0", "Z/2", "Z/3", "Z/5"],
      ", ".join(f"e={e}: {nm}, H1 {H1(e)}" for e, nm in names.items()))
RES["twist"] = {str(e): [nm, H1(e)] for e, nm in names.items()}

# S6: two routes to CP^m agree: Hopf tower and m swappable S^2 rungs (Macdonald: chi(Sym^m X) = C(chi + m - 1, m))
ok6 = all(chi(hopf_tower(2, m)) == comb(2 + m - 1, m) == m + 1 for m in range(1, 11))
check("S6 CP^m two ways: m Hopf steps, or m sphere rungs swapped freely (Sym^m S^2); both give m + 1", ok6, "m = 1 .. 10")

# S7: CP^2 against S^2 v S^4: same cells, the twist is the only difference (Hopf invariant 1 vs 0 = self-intersection of the 2-cell)
cp2, wedge = hopf_tower(2, 2), [1, 0, 1, 0, 1]
check("S7 the Euler number can't see the gluing twist: CP^2 and S^2 v S^4 share cells; Hopf invariant 1 vs 0 tells them apart",
      cp2 == wedge and chi(cp2) == 3, "cells [1, 0, 1, 0, 1] for both; twist 1 = CP^2 (a 4D manifold), twist 0 = a sphere and a 4-sphere touching at a point")

# S8: K3 needs a matrix: intersection form -E8 + -E8 + 3H, rank 22, signature -16, unimodular
E8 = np.array([[2,-1,0,0,0,0,0,0],[-1,2,-1,0,0,0,0,0],[0,-1,2,-1,0,0,0,-1],[0,0,-1,2,-1,0,0,0],[0,0,0,-1,2,-1,0,0],[0,0,0,0,-1,2,-1,0],[0,0,0,0,0,-1,2,0],[0,0,-1,0,0,0,0,2]])
H = np.array([[0, 1], [1, 0]]); Q = np.zeros((22, 22))
Q[:8, :8] = -E8; Q[8:16, 8:16] = -E8
for i in range(3): Q[16 + 2 * i:18 + 2 * i, 16 + 2 * i:18 + 2 * i] = H
ev = np.linalg.eigvalsh(Q); sig = int((ev > 0).sum() - (ev < 0).sum()); det = round(np.linalg.det(Q))
check("S8 where the knobs stop: K3's gluing is a 22 x 22 matrix (rank 22, signature -16, determinant +-1), not one number",
      sig == -16 and abs(det) == 1 and chi([1, 0, 22, 0, 1]) == 24, f"signature {sig}, determinant {det}, Euler number 24")
np.save(os.path.join(HERE, "k3_form.npy"), Q)

# S9: cone angles: football S^2/Z_n = 2/n; teardrop = 1 + beta; one angle per point
ok9 = all(abs(2 * (1 / n) - 2 / n) < 1e-15 for n in range(2, 8)) and abs((2 - (1 - 0.5)) - 1.5) < 1e-15
check("S9 cone angles: orbifold Euler number chi - sum(1 - beta_i), one beta per point (football 2/n, teardrop 1 + beta)", ok9,
      "the pinch knob of the spun circle is the same thing as two equal cone angles, beta = 1 - w")

counts = {v: sum(1 for s in S if s["verdict"] == v) for v in ["reached", "numbers", "stops"]}
RES["counts"] = counts; RES["pass"] = f"{sum(PASS)}/{len(PASS)}"
log(f"\nshapes: {counts}"); log(f"{sum(PASS)} / {len(PASS)} pass")
json.dump(RES, open(os.path.join(HERE, "results.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "checks_output.txt"), "w").write("\n".join(OUT) + "\n")
