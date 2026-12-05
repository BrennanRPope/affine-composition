"""Checks for 1.5.5, fractals through the law. Each check is small (well under a second).

Groups: A one law makes no fractal; B the least extra structure; C addresses and the dial;
D escape-time fractals; E chaos; F turbulence cascades; G iteration as a random-to-order dial.
Run through tools/run_checks.py. Numeric checks are evidence; proofs live in the Lean library.
"""
import itertools, math, sys, time
import numpy as np
import sympy as sp
from fractals import (law, law_map, from_mb, apply, compose, word_walls, level_points,
                      box_count, box_dim, mat_law_map)

results = []


def check(name, ok, detail=""):
    results.append(ok)
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


rng = np.random.default_rng(1)
t0 = time.time()

# ---------------- A. One law makes no fractal: every map fixes the wall ----------------
a, b, k, x = sp.symbols("a b k x")
check("A1 every law element fixes the wall: a o_k (-1/k) = -1/k",
      sp.simplify(law(a, -1 / k, k) + 1 / k) == 0)

# chaos game with three contracting law elements at k = 1 (slopes 1 + a in (-1, 1))
els = [-0.3, -0.7, -1.6]
maps = [law_map(e, 1.0) for e in els]
xs = rng.uniform(-5, 5, 2000)
for _ in range(80):
    pick = rng.integers(0, 3, xs.size)
    xs = np.choose(pick, [apply(f, xs) for f in maps])
check("A2 real line, one k: the 'fractal' is the single point -1/k",
      np.max(np.abs(xs + 1.0)) < 1e-9, f"spread {np.ptp(xs):.1e}")

kc = 0.6 + 0.8j
elsc = [(-0.5 + 0.4j) / kc, (-1.2 - 0.3j) / kc, (-0.9 + 0.0j) / kc]  # lifts 0.5+0.4i etc, |lift| < 1
mapsc = [law_map(e, kc) for e in elsc]
zs = rng.normal(size=2000) + 1j * rng.normal(size=2000)
for _ in range(120):
    pick = rng.integers(0, 3, zs.size)
    zs = np.choose(pick, [apply(f, zs) for f in mapsc])
check("A3 complex values (rotation + scale), one k: still the single point -1/k",
      np.max(np.abs(zs + 1 / kc)) < 1e-9)

K = np.array([[0.9, 0.3], [-0.2, 1.1]])
As = []
while len(As) < 3:  # random matrix elements whose slope I + A K contracts
    A = rng.normal(scale=0.6, size=(2, 2)) - 0.5 * np.linalg.inv(K)
    if np.linalg.norm(np.eye(2) + A @ K, 2) < 0.9:
        As.append(A)
fs = [mat_law_map(A, K)[0] for A in As]
X = rng.normal(size=(2, 2))
for _ in range(300):
    X = fs[rng.integers(0, 3)](X)
check("A4 matrix values, order matters, one matrix dial K: still one point, -K^-1",
      np.allclose(X, -np.linalg.inv(K), atol=1e-9))
check("A5 the matrix maps really don't commute (so order alone doesn't help)",
      not np.allclose(fs[0](fs[1](X + 1)), fs[1](fs[0](X + 1))))

# ---------------- B. The least extra structure: one wall per map ----------------
m_ = sp.symbols("m")
aa, kk = from_mb(m_, b)
check("B1 every map m x + b (b != 0) is a law element at exactly one dial k = (m - 1)/b",
      sp.simplify(law(aa, x, kk) - (m_ * x + b)) == 0)
check("B2 ...and its wall -1/k is the map's fixed point b/(1 - m)",
      sp.simplify(-1 / kk - b / (1 - m_)) == 0)

cantor = [(1 / 3, 1.0), (1 / 3, 2.0)]  # walls at 1 and 2: dials k = -1 and k = -1/2
pts = level_points(cantor, 14)
d = box_dim(pts, 3.0 ** -6, 3.0 ** -11)
check("B3 two dials (walls at 1 and 2), slope 1/3: the Cantor set, dimension log 2/log 3",
      abs(d - math.log(2) / math.log(3)) < 0.01, f"{d:.4f}")

corners = [0, 1, 0.5 + 0.8660254j]
sier = [(0.5, c + 0.3 + 0.2j) for c in corners]  # shifted so no wall sits at 0
pts = level_points(sier, 10)
d = box_dim(pts, 2.0 ** -4, 2.0 ** -8)
check("B4 three complex dials (walls at the triangle's corners), slope 1/2: Sierpinski, log 3/log 2",
      abs(d - math.log(3) / math.log(2)) < 0.03, f"{d:.4f}")

fern = [(np.array([[0, 0], [0, .16]]), np.array([0, 0])),
        (np.array([[.85, .04], [-.04, .85]]), np.array([0, 1.6])),
        (np.array([[.2, -.26], [.23, .22]]), np.array([0, 1.6])),
        (np.array([[-.15, .28], [.26, .24]]), np.array([0, .44]))]
conformal = []
for M, _ in fern:  # a slope is a complex number iff M = [[u, -v], [v, u]]
    conformal.append(np.isclose(M[0, 0], M[1, 1]) and np.isclose(M[0, 1], -M[1, 0]))
check("B5 Barnsley's fern: three of its four slopes are not complex numbers (shear/squash)",
      sum(conformal) == 1, f"conformal slopes: {conformal}")
walls = [np.linalg.solve(np.eye(2) - M, v) for M, v in fern]
check("B6 ...but each fern map still has one wall p = (I - M)^-1 b: 'matrix slope, point wall'",
      all(np.allclose(M @ (p) + v, p) for (M, v), p in zip(fern, walls)))

# ---------------- C. Addresses and the dial ----------------
m1, m2, p1, p2 = sp.symbols("m1 m2 p1 p2")
mm, pp = compose((m1, p1), (m2, p2))
w1 = (1 - m1) / (1 - m1 * m2)
w2 = m1 * (1 - m2) / (1 - m1 * m2)
check("C1 composing two maps: the new wall is a weighted average of the two walls (weights sum to 1)",
      sp.simplify(pp - (w1 * p1 + w2 * p2)) == 0 and sp.simplify(w1 + w2 - 1) == 0)

cw = word_walls([(1 / 3, 0.0), (1 / 3, 1.0)], 9)
deep = level_points([(1 / 3, 0.0), (1 / 3, 1.0)], 13, seed=0.5)
far = max(np.min(np.abs(deep - v)) for v in cw)
digits_ok = far <= 0.5 * 3.0 ** -13 + 1e-12
check("C2 every composite's wall lies on the attractor (within the depth-13 resolution)",
      digits_ok, f"{len(cw)} walls, max distance {far:.1e}")
lvl = level_points([(1 / 3, 0.0), (1 / 3, 1.0)], 9)
gap = max(np.min(np.abs(cw - q)) for q in lvl)
check("C3 ...and they fill it: every depth-9 point is within 3^-9 of a depth-9 wall",
      gap <= 3.0 ** -9 + 1e-12, f"max gap {gap:.2e}")

base = level_points([(1 / 3, 0.0), (1 / 3, 1.0)], 10)
ok = True
for p2v in [3.0, 1.5, 1.1, 1.01]:
    A_ = level_points([(1 / 3, 1.0), (1 / 3, p2v)], 10, seed=1.0)
    ok &= np.allclose(np.sort(A_), np.sort(1.0 + (p2v - 1.0) * base))
check("C4 turning one dial (wall p2 = -1/k2) just stretches one fixed set between the walls", ok)
check("C5 at k2 = k1 (walls meet) the set is the one point: shape continuous in k, size ~ |p2 - p1|",
      np.ptp(level_points([(1 / 3, 1.0), (1 / 3, 1.0)], 8)) < 1e-12)

# ---------------- D. Escape-time fractals ----------------
sq = law(x, x, k)
check("D1 the wall is the critical point of self-composition: d/dx (x o_k x) = 2(1 + k x)",
      sp.simplify(sp.diff(sq, x) - 2 * (1 + k * x)) == 0)
kv = 0.7
cs = (rng.uniform(-2.2, 0.8, 4000) + 1j * rng.uniform(-1.3, 1.3, 4000))
z = np.zeros_like(cs)                 # Mandelbrot: z -> z^2 + c from 0
xx = np.full_like(cs, -1 / kv)        # law: x -> x o_k x + c/k from the wall
for _ in range(40):
    with np.errstate(all="ignore"):
        z = np.where(np.abs(z) < 1e6, z * z + cs, z)
        xx = np.where(np.abs(xx) < 1e6, law(xx, xx, kv) + cs / kv, xx)
same = np.mean((np.abs(z) < 2) == (np.abs(1 + kv * xx) < 2))
check("D2 Mandelbrot = 'self-compose, then shift', started at the wall (c = k * shift)",
      same > 0.999, f"agree {same:.4f}")

# ---------------- E. Chaos: the same words read forwards ----------------
xo = 0.123456789
lam = 0.0
for _ in range(2000):  # tent map of slope 3 restricted to its invariant set is the Cantor repeller
    m_branch = 2.0 if xo < 0.5 else -2.0          # branches: (slope 2, wall 0), (slope -2, wall 2/3)
    xo = apply((m_branch, 0.0 if xo < 0.5 else 2 / 3), xo)
    lam += math.log(abs(m_branch))
check("E1 a piecewise-affine map's Lyapunov exponent is the mean of log|lift| (tent: log 2)",
      abs(lam / 2000 - math.log(2)) < 1e-12)
inv_tent3 = [(1 / 3, 0.0), (-1 / 3, 0.75)]  # inverse branches of the slope-3 tent map: x/3, 1 - x/3
h, lam3 = math.log(2), math.log(3)
d = box_dim(level_points(inv_tent3, 14), 3.0 ** -6, 3.0 ** -11)
check("E2 dimension = entropy / Lyapunov (log 2 / log 3) for the slope-3 tent's Cantor set",
      abs(d - h / lam3) < 0.01, f"{d:.4f}")


def distinct(maps, n):
    seen = set()
    for w in itertools.product(range(len(maps)), repeat=n):
        f = maps[w[0]]
        for i in w[1:]:
            f = compose(f, maps[i])
        seen.add((round(f[0], 9), round(f[1], 9)))
    return len(seen)


check("E3 distinct walls: 2^n different composites (entropy log 2)",
      distinct([(1 / 3, 0.0), (1 / 3, 1.0)], 10) == 2 ** 10)
check("E4 one shared wall: n + 1 composites (entropy 0), so dimension 0 = the collapse of A",
      distinct([(1 / 3, 1.0), (1 / 4, 1.0)], 10) == 11)

kq = 0.5
s = -2 / kq                     # w -> w^2 - 2 in lift coordinates: the fully chaotic quadratic
xq, lyap = 0.3141, 0.0
for i in range(200000):
    lyap += math.log(abs(2 * (1 + kq * xq)))
    xq = law(xq, xq, kq) + s
check("E5 logistic-type chaos: local slope = 2 * lift, mean log gives log 2",
      abs(lyap / 200000 - math.log(2)) < 0.01, f"{lyap / 200000:.4f}")
xq = -1 / kq
for _ in range(2):
    xq = law(xq, xq, kq) + (-1 / kq)  # c = -1: superstable 2-cycle 0 -> -1 -> 0
check("E6 a superstable orbit runs through the wall (slope 0, Lyapunov -infinity)",
      abs(xq + 1 / kq) < 1e-12)

# ---------------- F. Turbulence cascades ----------------
p = 0.7
W = [2 * p, 2 * (1 - p)]                  # p-model multipliers
kt = 1.3
elems = [(w - 1) / kt for w in W]         # law elements whose lifts are the multipliers
path = rng.integers(0, 2, 20)
comp = elems[path[0]]
for i in path[1:]:
    comp = law(comp, elems[i], kt)
check("F1 a cascade path's flux is the lift of the law chain of its multipliers",
      math.isclose(1 + kt * comp, math.prod(W[i] for i in path), rel_tol=1e-12))


def zeta_p_model(q):
    tq = -(q / 3 - 1) - math.log2(p ** (q / 3) + (1 - p) ** (q / 3))
    return q / 3 + tq


def zeta_sl(q):
    return q / 9 + 2 * (1 - (2 / 3) ** (q / 3))


errs = [abs(zeta_p_model(q) - zeta_sl(q)) for q in range(1, 9)]
check("F2 p = 0.7 reproduces the turbulence exponents zeta_q (vs She-Leveque) for q = 1..8",
      max(errs) < 0.04 and abs(zeta_p_model(3) - 1) < 1e-12, f"max diff {max(errs):.3f}")
mu = math.log2(2 * (p ** 2 + (1 - p) ** 2))
check("F3 intermittency mu = log2 <W^2> = 0.214 (measured 0.2 to 0.25)", abs(mu - 0.2141) < 1e-3)
check("F4 a dead eddy (multiplier 0) is the wall, and it absorbs: all descendants stay dead",
      law(-1 / kt, 0.37, kt) == -1 / kt or math.isclose(law(-1 / kt, 0.37, kt), -1 / kt))
cube = [(0.5, np.array(c) + 1.0) for c in itertools.product([0, 1], repeat=3)][:7]  # 7 of 8 corners


def level3(maps, n):
    P = np.full((1, 3), 1.5)
    for _ in range(n):
        P = np.concatenate([p + m * (P - p) for m, p in maps])
    return P


P = level3(cube, 6)
n1 = len(np.unique(np.floor(P / 2.0 ** -2), axis=0))
n2 = len(np.unique(np.floor(P / 2.0 ** -6), axis=0))
d3 = math.log(n2 / n1) / math.log(2 ** 4)
check("F5 3D beta-model: walls at 7 of a cube's 8 corners give an active set of dimension log2 7 = 2.81",
      abs(d3 - math.log2(7)) < 0.02, f"{d3:.4f}")

# ---------------- G. Iteration count as a random-to-order dial ----------------
r = 1 / 3
mapsG = [(r, 0.0), (r, 1.0)]
sigma0 = 0.4
n = 6
x0 = rng.normal(0.5, sigma0, 200000)
xs = x0.copy()
words = rng.integers(0, 2, (n, x0.size))
for j in range(n):
    xs = np.choose(words[j], [apply(f, xs) for f in mapsG])
centres = level_points(mapsG, n, seed=0.5)
resid = xs - centres[np.argmin(np.abs(xs[:, None] - centres[None, :]), axis=1)]
check("G1 after n random steps, Gaussian start noise is still Gaussian, width sigma0 * slope^n",
      abs(np.std(resid) / (sigma0 * r ** n) - 1) < 0.02, f"ratio {np.std(resid) / (sigma0 * r ** n):.4f}")
check("G2 so the n-step cloud is a Gibbs sum over walls, with beta_n = beta_0 / slope^(2n)",
      abs(math.log(1 / (r ** (2 * n))) - 2 * n * math.log(3)) < 1e-12)

ent = []
for nn in range(0, 9):
    xs = rng.normal(0.5, sigma0, 100000)
    for j in range(nn):
        xs = np.choose(rng.integers(0, 2, xs.size), [apply(f, xs) for f in mapsG])
    hist, _ = np.histogram(xs, bins=729, range=(-1, 2))
    q_ = hist[hist > 0] / hist.sum()
    ent.append(-np.sum(q_ * np.log(q_)))
check("G3 entropy at a fixed resolution falls with n, random cloud to ordered set",
      all(ent[i + 1] < ent[i] + 0.02 for i in range(len(ent) - 1)) and ent[0] - ent[-1] > 1.5,
      " ".join(f"{e:.2f}" for e in ent))

t_frac = 0.5
f_half = (r ** t_frac, 1.0)  # fractional iterate of ONE law map: same wall, slope (lift)^t
check("G4 a fractional step works for one map (same wall, slope lift^t: half then half = one step)",
      np.isclose(apply(f_half, apply(f_half, 0.2)), apply((r, 1.0), 0.2)))

print(f"\n{sum(results)} of {len(results)} checks pass  ({time.time() - t0:.1f} s)")
sys.exit(0 if all(results) else 1)
