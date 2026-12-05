"""Pictures for 1.5.5, fractals through the law. Writes figures/*.png (matplotlib)."""
import itertools, math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fractals import law, law_map, apply, compose, word_walls, level_points

os.makedirs("figures", exist_ok=True)
rng = np.random.default_rng(3)
WALL = "#d62728"
plt.rcParams.update({"font.size": 10, "axes.titlesize": 11})


def chaos_game(maps, n=60000, burn=30, start=None):
    z = np.zeros(n, complex) if start is None else start.astype(complex)
    for i in range(burn):
        pick = rng.integers(0, len(maps), z.size)
        z = np.choose(pick, [apply(f, z) for f in maps])
    return z


# 1. one wall, one point; two walls, Cantor; three walls, a triangle
fig, ax = plt.subplots(1, 3, figsize=(13, 4.2))
k = 0.6 + 0.8j
els = [(-0.5 + 0.4j) / k, (-1.2 - 0.3j) / k, (-0.9) / k]
maps = [law_map(e, k) for e in els]
z = rng.normal(size=400) + 1j * rng.normal(size=400)
for step in range(12):
    pick = rng.integers(0, 3, z.size)
    z2 = np.choose(pick, [apply(f, z) for f in maps])
    for a_, b_ in zip(z[:60], z2[:60]):
        ax[0].plot([a_.real, b_.real], [a_.imag, b_.imag], color=plt.cm.viridis(step / 12), lw=0.5)
    z = z2
w = -1 / k
ax[0].plot(w.real, w.imag, "*", ms=18, color=WALL)
ax[0].set_title("One dial k: every map spirals into the wall −1/k\n(no fractal, only a point)")
ax[0].set_aspect("equal")
pts = level_points([(1 / 3, 1.0), (1 / 3, 2.0)], 12)
for lvl in range(7):
    P = level_points([(1 / 3, 1.0), (1 / 3, 2.0)], lvl, seed=1.0)
    L = level_points([(1 / 3, 1.0), (1 / 3, 2.0)], lvl, seed=2.0)
    for a_, b_ in zip(np.sort(P), np.sort(L)):
        ax[1].plot([a_, b_], [-lvl, -lvl], color="k", lw=4)
ax[1].plot([1, 2], [0.6, 0.6], "*", ms=16, color=WALL)
ax[1].set_title("Two dials (walls at 1 and 2), slope 1/3:\nthe Cantor set")
ax[1].set_yticks([]); ax[1].set_ylim(-6.6, 1.2)
corners = np.array([0, 1, 0.5 + 0.866j])
sier = [(0.5, c) for c in corners]
s = chaos_game(sier)
ax[2].plot(s.real, s.imag, ",", color="k")
ax[2].plot(corners.real, corners.imag, "*", ms=16, color=WALL)
ax[2].set_title("Three complex dials (walls at the corners),\nslope 1/2: Sierpinski's triangle")
ax[2].set_aspect("equal")
for a in ax:
    a.set_xticks([]); a.set_yticks([])
fig.text(0.5, 0.01, "Red stars are walls (−1/k). A fractal needs at least two of them.", ha="center")
plt.tight_layout(rect=(0, 0.04, 1, 1)); plt.savefig("figures/1-one-wall-one-point.png", dpi=130); plt.close()

# 2. the address system: composite walls fill the set
fig, ax = plt.subplots(figsize=(9, 4.4))
maps = [(1 / 3, 0.0), (1 / 3, 1.0)]
for n in range(1, 8):
    cw = word_walls(maps, n)
    ax.plot(cw, np.full(cw.size, -n), "|", ms=12, color=plt.cm.plasma(n / 9))
    ax.text(1.04, -n, f"{2 ** n} walls of words of length {n}", va="center", fontsize=8)
ax.plot([0, 1], [0, 0], "*", ms=16, color=WALL)
ax.text(0.5, 0.4, "each word's wall is a weighted average of its letters' walls", ha="center")
ax.set_xlim(-0.05, 1.5); ax.set_yticks([]); ax.set_ylim(-8, 1)
ax.set_title("The address system: every finite word is one composed map with its own wall,\n"
             "and the walls of all words fill the fractal (the attractor is the closure of the walls)")
plt.tight_layout(); plt.savefig("figures/2-walls-are-the-addresses.png", dpi=130); plt.close()

# 3. the k dial: stretch between walls, pinch at k2 = k1; dimension jumps
fig, ax = plt.subplots(1, 2, figsize=(12, 4.4))
base = level_points([(1 / 3, 0.0), (1 / 3, 1.0)], 9)
k1 = -1.0
for k2 in np.linspace(-0.45, -2.6, 90):
    p2 = -1 / k2
    A = 1.0 + (p2 - 1.0) * base
    ax[0].plot(A, np.full(A.size, k2), ",", color="k")
ax[0].axhline(k1, color=WALL, ls="--"); ax[0].text(0.45, k1 + 0.05, "k2 = k1: walls meet, set = one point", color=WALL)
ax[0].plot([1], [k1], "*", ms=14, color=WALL)
ax[0].set_xlabel("x"); ax[0].set_ylabel("second map's dial k2 (wall at −1/k2)")
ax[0].set_title("Turning one dial stretches one Cantor set between the walls;\nthe set changes smoothly")
gaps = np.logspace(-4, 0, 60)
for eps, c in [(1e-2, "C0"), (1e-3, "C1")]:
    counts = [len(np.unique(np.floor((1 + g * base) / eps))) for g in gaps]
    ax[1].semilogx(gaps, np.log(counts) / np.log(1 / eps), color=c, label=f"measured at resolution {eps:g}")
ax[1].axhline(math.log(2) / math.log(3), color="k", ls=":", label="true dimension log 2/log 3 (any gap > 0)")
ax[1].plot([1e-4], [0], "o", color=WALL, label="gap 0: dimension 0")
ax[1].set_xlabel("distance between the walls |p2 − p1|"); ax[1].set_ylabel("dimension")
ax[1].legend(fontsize=8); ax[1].set_title("…but dimension jumps: log 2/log 3 for any gap, 0 at none.\n"
                                          "At finite resolution the jump is smeared")
plt.tight_layout(); plt.savefig("figures/3-the-dial-and-the-jump.png", dpi=130); plt.close()

# 4. the zoo: complex slopes (dragon), matrix slopes (fern)
fig, ax = plt.subplots(1, 3, figsize=(13, 4.6))
m2 = (1 - 1j) / 2  # second dragon map z -> 1 - m2 z: slope -m2, wall 1/(1+m2)
dragon = [((1 + 1j) / 2, 0.0), (-m2, 1 / (1 + m2))]
d = chaos_game(dragon, n=80000, burn=40)
ax[0].plot(d.real, d.imag, ",", color="C0")
ax[0].plot([0, (1 / (1 + m2)).real], [0, (1 / (1 + m2)).imag], "*", ms=14, color=WALL)
ax[0].set_title("Heighway dragon: complex slopes (turn + shrink),\none wall per map")
koch_m = [1 / 3, np.exp(1j * np.pi / 3) / 3, np.exp(-1j * np.pi / 3) / 3, 1 / 3]
koch_b = [0, 1 / 3, 0.5 + 0.2887j, 2 / 3]
koch = [(m, b / (1 - m)) for m, b in zip(koch_m, koch_b)]
kc = chaos_game(koch, n=60000, burn=30)
ax[1].plot(kc.real, kc.imag, ",", color="C2")
ax[1].plot([p.real for _, p in koch], [p.imag for _, p in koch], "*", ms=12, color=WALL)
ax[1].set_title("Koch curve: four complex slopes,\nwalls along the curve")
fern = [(np.array([[0, 0], [0, .16]]), np.array([0, 0]), .01),
        (np.array([[.85, .04], [-.04, .85]]), np.array([0, 1.6]), .85),
        (np.array([[.2, -.26], [.23, .22]]), np.array([0, 1.6]), .07),
        (np.array([[-.15, .28], [.26, .24]]), np.array([0, .44]), .07)]
P = np.zeros((60000, 2))
probs = np.array([f[2] for f in fern])
for _ in range(40):
    pick = rng.choice(4, P.shape[0], p=probs)
    P = np.stack([P @ fern[i][0].T + fern[i][1] for i in range(4)])[pick, np.arange(P.shape[0])]
ax[2].plot(P[:, 0], P[:, 1], ",", color="green")
W = np.array([np.linalg.solve(np.eye(2) - M, v) for M, v, _ in fern])
ax[2].plot(W[:, 0], W[:, 1], "*", ms=12, color=WALL)
ax[2].set_title("Barnsley's fern: needs matrix slopes\n(shear, squash) around point walls")
for a in ax:
    a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([])
plt.tight_layout(); plt.savefig("figures/4-the-zoo.png", dpi=130); plt.close()

# 5. Mandelbrot from the wall
fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
for a, kv in zip(ax, [1.0, 0.4]):
    xs = np.linspace(-2.2 / kv, 0.8 / kv, 500)
    ys = np.linspace(-1.3 / kv, 1.3 / kv, 430)
    S = xs[None, :] + 1j * ys[:, None]          # the shift s, in law units
    X = np.full_like(S, -1 / kv)                 # start at the wall
    esc = np.zeros(S.shape)
    for i in range(60):
        with np.errstate(all="ignore"):
            X = np.where(np.abs(1 + kv * X) < 4, law(X, X, kv) + S, X)
        esc += np.abs(1 + kv * X) < 4
    a.imshow(esc, extent=(xs[0], xs[-1], ys[0], ys[-1]), origin="lower", cmap="magma")
    a.set_title(f"k = {kv}: iterate  x → (x ∘ₖ x) + s  from the wall −1/k")
    a.set_xlabel("shift s (law units)")
fig.suptitle("The Mandelbrot set is self-composition plus a shift, started at the wall (the critical point).\n"
             "Turning k only rescales it (by 1/k); at k = 0 self-composition is 2x and the set is gone.", fontsize=10)
plt.tight_layout(); plt.savefig("figures/5-mandelbrot-from-the-wall.png", dpi=130); plt.close()

# 6. chaos: dimension = entropy / Lyapunov, and the wall in the quadratic family
fig, ax = plt.subplots(1, 2, figsize=(12, 4.4))
xx = np.linspace(0, 1, 400)
ax[0].plot(xx, np.where(xx < .5, 3 * xx, 3 - 3 * xx), "k")
ax[0].plot(xx, xx, ":", color="gray")
C = level_points([(1 / 3, 0.0), (-1 / 3, 0.75)], 8)
ax[0].plot(C, np.zeros_like(C), "|", color="C0", ms=10)
ax[0].plot([0, 0.75], [0, 0.75], "*", ms=14, color=WALL)
ax[0].set_ylim(-0.1, 1.5)
ax[0].set_title("Slope-3 tent map. Forwards: chaos (Lyapunov log 3).\nBackwards (x/3, 1 − x/3): the Cantor set it lives on.\n"
                "dimension = entropy/Lyapunov = log 2/log 3", fontsize=9)
cs = np.linspace(-2, 0.25, 900)
lam = []
for c in cs:
    w, L = 0.0, 0.0
    for i in range(1200):
        if i > 200:
            L += math.log(max(abs(2 * w), 1e-12))
        w = w * w + c
    lam.append(L / 1000)
ax[1].plot(cs, lam, lw=0.7, color="k")
ax[1].axhline(0, color="gray", lw=0.5)
ax[1].set_ylim(-4, 1)
ax[1].set_xlabel("c   (iterate w → w² + c, i.e. x → x ∘ₖ x + c/k with w = 1 + kx)")
ax[1].set_ylabel("Lyapunov exponent")
ax[1].set_title("Local slope = 2·lift. Spikes down to −∞ where the orbit\nruns through the wall (superstable); above 0, chaos", fontsize=9)
plt.tight_layout(); plt.savefig("figures/6-chaos-entropy-over-lyapunov.png", dpi=130); plt.close()

# 7. turbulence: p-model cascade and exponents; 3D beta-model slice
fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
p = 0.7
mass = np.array([1.0])
for n in range(12):
    left = rng.random(mass.size) < 0.5
    w1 = np.where(left, 2 * p, 2 * (1 - p))
    mass = np.stack([mass * w1, mass * (2 - w1)], axis=1).ravel()
ax[0].fill_between(np.arange(mass.size) / mass.size, mass, step="post", color="C3", lw=0)
ax[0].set_title("p-model cascade (p = 0.7): each eddy splits its flux\nby multipliers 1.4 and 0.6, the lifts of law elements", fontsize=9)
ax[0].set_xlabel("position"); ax[0].set_ylabel("energy dissipation")
q = np.linspace(0, 10, 100)
ax[1].plot(q, q / 3, "--", color="gray", label="Kolmogorov 1941: q/3")
ax[1].plot(q, q / 9 + 2 * (1 - (2 / 3) ** (q / 3)), color="k", label="She–Leveque 1994")
ax[1].plot(q, q / 3 - (q / 3 - 1) - np.log2(p ** (q / 3) + (1 - p) ** (q / 3)), color="C3", label="p-model through the law")
ax[1].set_xlabel("order q"); ax[1].set_ylabel("structure-function exponent ζ_q"); ax[1].legend(fontsize=8)
ax[1].set_title("The cascade's weights compose by the law;\nthat reproduces the measured bend away from q/3", fontsize=9)
corn = [np.array(c) for c in itertools.product([0, 1], repeat=3)][:7]
P = np.full((1, 3), 0.5)
for _ in range(5):
    P = np.concatenate([c + 0.5 * (P - c) for c in corn])
ax[2].scatter(P[:, 0] + 0.35 * P[:, 2], P[:, 1] + 0.25 * P[:, 2], s=0.3, c=P[:, 2], cmap="viridis")
ax[2].set_aspect("equal"); ax[2].set_xticks([]); ax[2].set_yticks([])
ax[2].set_title("3D β-model: walls at 7 of 8 cube corners;\nactive eddies fill a set of dimension log₂7 ≈ 2.81", fontsize=9)
plt.tight_layout(); plt.savefig("figures/7-turbulence-cascade.png", dpi=130); plt.close()

# 8. iteration count as a random-to-order dial
fig = plt.figure(figsize=(13, 4.4))
maps = [(1 / 3, 0.0), (1 / 3, 1.0)]
gs = fig.add_gridspec(1, 3)
a0 = fig.add_subplot(gs[0, :2])
for j, n in enumerate([0, 1, 2, 3, 5, 8]):
    xs = rng.normal(0.5, 0.4, 150000)
    for _ in range(n):
        xs = np.choose(rng.integers(0, 2, xs.size), [apply(f, xs) for f in maps])
    h, e = np.histogram(xs, bins=600, range=(-0.6, 1.6), density=True)
    a0.fill_between(e[:-1], -j * 1.0 + h / h.max() * 0.9, -j * 1.0, step="post", color=plt.cm.cividis(j / 6))
    a0.text(1.65, -j + 0.3, f"n = {n}:  temperature ∝ (1/3)^{2 * n}", fontsize=8)
a0.set_yticks([]); a0.set_xlim(-0.6, 2.3)
a0.set_title("Random start, random maps: after n steps the cloud is a Gibbs sum of bumps at the walls of\n"
             "length-n words, with width σ₀·(slope)ⁿ. So n acts like log(1/temperature)", fontsize=9)
a1 = fig.add_subplot(gs[0, 2])
ent = []
for n in range(10):
    xs = rng.normal(0.5, 0.4, 100000)
    for _ in range(n):
        xs = np.choose(rng.integers(0, 2, xs.size), [apply(f, xs) for f in maps])
    h, _ = np.histogram(xs, bins=729, range=(-1, 2))
    qq = h[h > 0] / h.sum()
    ent.append(-np.sum(qq * np.log(qq)))
a1.plot(range(10), ent, "o-")
a1.set_xlabel("iterations n"); a1.set_ylabel("entropy at fixed resolution")
a1.set_title("Entropy falls as n grows:\nrandom → ordered", fontsize=9)
plt.tight_layout(); plt.savefig("figures/8-iteration-as-order-dial.png", dpi=130); plt.close()
print("figures written")
