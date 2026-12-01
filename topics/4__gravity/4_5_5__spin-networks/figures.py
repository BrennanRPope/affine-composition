"""Figures for 4.5.5, Penrose's spin networks: from angles to distances. Writes figures/1..6 as PNG."""
import math
from fractions import Fraction as Fr
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, Polygon
from spinlib import (transfer_prob_closed, admissible, six_j, ponzano_regge, so_pq_basis, centroid,
                     has_complex_structure, longest_chain_1p1, mobius, sky_to_vec)

plt.rcParams.update({"font.size": 10, "figure.dpi": 130})
BLUE, ORANGE, GREEN, GREY, RED, PURPLE = "#2b6cb0", "#dd6b20", "#2f855a", "#718096", "#c53030", "#6b46c1"
H = Fr(1, 2)


def box(ax, x, y, w, h, text, col, fs=9, alpha=0.18):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02", fc=col, ec="none", alpha=alpha))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs)


# ---------------------------------------------------------------- 1. Penrose's experiment
fig, axs = plt.subplots(1, 3, figsize=(14, 4.6), gridspec_kw={"width_ratios": [1.1, 1.0, 1.25]})
ax = axs[0]; ax.set_xlim(0, 10); ax.set_ylim(0, 8); ax.axis("off"); ax.set_aspect("equal")
ax.set_title("The experiment: move one unit from A to B", fontsize=11)
for (cx, cy, n, lab, col) in [(2.6, 4.2, 9, "A\nspin a", BLUE), (7.4, 4.2, 7, "B\nspin b", ORANGE)]:
    ax.add_patch(Circle((cx, cy), 1.7, fc=col, alpha=0.12, ec=col))
    for t in np.linspace(0, 2 * math.pi, n, endpoint=False):
        ax.add_patch(Circle((cx + 1.1 * math.cos(t), cy + 1.1 * math.sin(t)), 0.16, fc=col, ec="none"))
    ax.text(cx, cy, lab, ha="center", va="center", fontsize=10)
ax.add_patch(Circle((5.0, 6.6), 0.2, fc=RED, ec="none"))
ax.annotate("", (6.4, 5.6), (3.6, 5.6), arrowprops=dict(arrowstyle="->", color=RED, lw=2,
            connectionstyle="arc3,rad=-0.45"))
ax.text(5.0, 7.3, "one spin-½ unit", ha="center", color=RED)
ax.text(5.0, 1.4, "A and B together have spin c.\nDoes B go up to b + ½, or down?", ha="center")
ax.text(5.0, 0.3, "Only counting and recoupling: no space anywhere", ha="center", color=GREY, fontsize=9)

ax = axs[1]
pts_exact, pts_plain = [], []
for a2 in range(2, 17):
    for b2 in range(1, 17):
        for c2 in range(0, 33):
            a, b, c = Fr(a2, 2), Fr(b2, 2), Fr(c2, 2)
            if not (admissible(a, b, c) and admissible(a - H, b + H, c)):
                continue
            p = float(transfer_prob_closed(a, b, c))
            A, B, C = float(a), float(b) + .5, float(c) + .5
            pts_exact.append(((C * C - A * A - B * B) / (2 * A * B), p))
            A, B, C = float(a), float(b), float(c)
            cs = (C * C - A * A - B * B) / (2 * A * B)
            if -1.6 < cs < 1.6:
                pts_plain.append((cs, p))
pe, pp = np.array(pts_exact), np.array(pts_plain)
ax.scatter(pp[:, 0], pp[:, 1], s=7, c=GREY, alpha=0.5, label="angle from lengths a, b, c")
ax.scatter(pe[:, 0], pe[:, 1], s=9, c=BLUE, label="angle from lengths a, b + ½, c + ½")
xs = np.linspace(-1, 1, 50)
ax.plot(xs, (1 + xs) / 2, color=RED, lw=1.5, label="(1 + cos θ)/2")
ax.set_xlabel("cos θ  (law of cosines)"); ax.set_ylabel("chance that B goes up (exact, from 6j)")
ax.set_title(f"{len(pe)} spin triples up to 8: every one on the line", fontsize=11)
ax.legend(fontsize=8, loc="upper left"); ax.set_xlim(-1.6, 1.6)

ax = axs[2]; ax.set_aspect("equal"); ax.axis("off")
a, b, c = 3.0, 3.5, 5.5   # spin a = 3 (giver after giving, length 3), b = 3, c = 5
th = math.acos((c * c - a * a - b * b) / (2 * a * b))
P0, P1 = np.array([0, 0]), np.array([a, 0])
P2 = P1 + b * np.array([math.cos(th), math.sin(th)])
ax.add_patch(Polygon([P0, P1, P2], fc=GREEN, alpha=0.1, ec=GREEN))
ax.annotate("", P1, P0, arrowprops=dict(arrowstyle="->", color=BLUE, lw=2))
ax.annotate("", P2, P1, arrowprops=dict(arrowstyle="->", color=ORANGE, lw=2))
ax.annotate("", P2, P0, arrowprops=dict(arrowstyle="->", color=PURPLE, lw=2))
ax.text(a / 2, -0.45, "A: length a  (= (a − ½) + ½)", ha="center", color=BLUE)
ax.text(P1[0] + b * math.cos(th) / 2 + 0.25, b * math.sin(th) / 2, "B: length b + ½", color=ORANGE)
ax.text(P2[0] / 2 - 2.6, P2[1] / 2 + 0.3, "total: length c + ½", color=PURPLE)
ax.text(a + 0.35, 0.18, "θ", fontsize=12)
ax.text(-0.5, -1.6, "chance up = (C² − (B − A)²)/(4AB) = (1 + cos θ)/2 = cos²(θ/2)\n"
        "exact at every spin, once lengths are spin + ½ (half the number of states)", fontsize=9)
ax.set_xlim(-1, 7); ax.set_ylim(-2.2, 5.5)
ax.set_title("The chance is a triangle", fontsize=11)
fig.tight_layout(); fig.savefig("figures/1-penrose-experiment.png"); plt.close(fig)

# ---------------------------------------------------------------- 2. Ponzano and Regge
fig, axs = plt.subplots(1, 2, figsize=(13, 4.4))
ax = axs[0]
xs, ex, pr = [], [], []
for j6 in range(1, 21):
    J = (10, 10, 10, 10, 10, j6)
    xs.append(j6); ex.append(six_j(J)); pr.append(ponzano_regge(J))
ax.plot(xs, ex, "o", color=BLUE, label="exact 6j symbol {10 10 10; 10 10 j}")
fine = np.linspace(1, 20, 400)
ax.plot(xs, pr, "-", color=RED, lw=1.2, label="Ponzano–Regge: tetrahedron, edges spin + ½")
ax.axhline(0, color=GREY, lw=0.6)
ax.set_xlabel("the sixth spin j"); ax.set_ylabel("value")
ax.set_title("Distances: the 6j symbol is a tetrahedron (Ponzano and Regge 1968)", fontsize=11)
ax.legend(fontsize=8)
ax = axs[1]
js = list(range(2, 41))
ax.plot(js, [six_j((j,) * 6) for j in js], "o", color=BLUE, ms=4, label="exact {j j j; j j j}")
ax.plot(js, [ponzano_regge((j,) * 6) for j in js], "-", color=RED, lw=1, label="regular tetrahedron, edges j + ½")
ax.axhline(0, color=GREY, lw=0.6)
ax.set_xlabel("spin j on every edge"); ax.set_ylabel("value")
ax.set_title("The regular tetrahedron: the match holds at every size", fontsize=11)
ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/2-ponzano-regge.png"); plt.close(fig)

# ---------------------------------------------------------------- 3. the lift plane and the sky
fig, axs = plt.subplots(1, 3, figsize=(14, 4.6))
ax = axs[0]; ax.set_aspect("equal")
t = np.linspace(0, 2 * math.pi, 300)
X, Y = np.meshgrid(np.linspace(-3, 3, 7), np.linspace(-3, 3, 7))
ax.add_patch(Circle((0, 0), 3, fc=PURPLE, alpha=0.06, ec="none"))
ax.plot(np.cos(t), np.sin(t), color=BLUE, lw=2.5, label="|lift| = 1: rotations, SU(2)\n(Penrose's spin networks)")
ax.plot([0.15, 3], [0, 0], color=RED, lw=2.5, label="lift > 0 real: boosts")
r = np.exp(0.25 * t); ax.plot(r * np.cos(t * 2) / 2, r * np.sin(t * 2) / 2, color=PURPLE, lw=1,
                               label="lift e^(η+iθ): both (loxodromic)")
ax.plot(0, 0, "x", color="k"); ax.text(0.1, -0.35, "wall: lift 0", fontsize=8)
ax.plot(1, 0, "ko", ms=4); ax.text(1.05, 0.12, "1: do nothing", fontsize=8)
ax.set_xlim(-3.2, 3.2); ax.set_ylim(-3.2, 3.2)
ax.set_title("One complex dial: the lift of a Lorentz map with an axis", fontsize=10)
ax.legend(fontsize=7, loc="lower left")

def sky_grid(ax, g, title):
    ax.set_aspect("equal"); ax.axis("off")
    for lat in np.linspace(-75, 75, 11):
        th = np.radians(90 - lat); ph = np.linspace(-math.pi, math.pi, 200)
        z = np.tan(th / 2) * np.exp(1j * ph)
        v = np.array([sky_to_vec(mobius(g, w)) for w in z])
        front = v[:, 1] < 0.05
        ax.plot(np.where(front, v[:, 0], np.nan), v[:, 2], color=BLUE, lw=0.8)
    for lon in np.linspace(-math.pi, math.pi, 13):
        th = np.linspace(0.05, math.pi - 0.05, 200)
        z = np.tan(th / 2) * np.exp(1j * lon)
        v = np.array([sky_to_vec(mobius(g, w)) for w in z])
        front = v[:, 1] < 0.05
        ax.plot(np.where(front, v[:, 0], np.nan), v[:, 2], color=GREEN, lw=0.8)
    ax.add_patch(Circle((0, 0), 1, fc="none", ec=GREY))
    ax.set_title(title, fontsize=10)

a = 0.6
rot = np.array([[math.cos(a / 2), -math.sin(a / 2)], [math.sin(a / 2), math.cos(a / 2)]], complex)
eta = 1.3
boost = np.array([[math.cosh(eta / 2), math.sinh(eta / 2)], [math.sinh(eta / 2), math.cosh(eta / 2)]], complex)
sky_grid(axs[1], rot, "The sky under a rotation (SU(2)): every angle kept")
sky_grid(axs[2], boost, "Under a boost: circles stay circles, angles change")
fig.tight_layout(); fig.savefig("figures/3-lift-plane-and-sky.png"); plt.close(fig)

# ---------------------------------------------------------------- 4. signature
fig, ax = plt.subplots(figsize=(10, 4.4))
ax.set_xlim(0, 10); ax.set_ylim(0, 4.6); ax.axis("off")
ax.text(0.2, 4.3, "Which spacetime signatures have a rotation-and-boost algebra that is one complex dial?",
        fontsize=11, weight="bold")
for row, nn in enumerate(range(2, 6)):
    y = 3.4 - row * 0.85
    ax.text(0.2, y + 0.3, f"{nn} dimensions", fontsize=10, color=GREY)
    for col, q in enumerate(range(0, nn // 2 + 1)):
        p = nn - q
        cent = centroid(so_pq_basis(p, q))
        cx = has_complex_structure(cent)
        kind = {1: "one real algebra", 2: "two pieces"}[len(cent)]
        if cx:
            kind = "one COMPLEX dial\nsl(2, C)"
        elif (p, q) == (4, 0):
            kind = "two dials\nsu(2) + su(2)"
        elif (p, q) == (2, 2):
            kind = "two dials\nsl(2,R) + sl(2,R)"
        colr = RED if cx else (ORANGE if len(cent) == 2 else BLUE)
        box(ax, 1.8 + col * 2.6, y, 2.3, 0.7, f"{p} + {q}:  {kind}", colr, fs=9, alpha=0.25 if cx else 0.15)
ax.text(0.2, 0.05, "Centroid test (check B1): an algebra is one complex dial exactly when the maps commuting with it hold an i.\n"
        "Only 3 + 1 does. That is the textbook accident so(3,1) = sl(2,C); the law reading is that a single dial, once i is\n"
        "forced, can only be spacetime of signature 3 + 1. Why the dial should be single is assumed, not derived.", fontsize=8.5)
fig.tight_layout(); fig.savefig("figures/4-signature.png"); plt.close(fig)

# ---------------------------------------------------------------- 5. causal set chain
fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
rng = np.random.default_rng(3)
N = 400
u, v = rng.random(N), rng.random(N)
order = np.argsort(u); us, vs = u[order], v[order]
# longest increasing subsequence with back-pointers
import bisect
tails, tails_i, prev = [], [], [-1] * N
for i, x in enumerate(vs):
    k = bisect.bisect_left(tails, x)
    if k == len(tails):
        tails.append(x); tails_i.append(i)
    else:
        tails[k] = x; tails_i[k] = i
    prev[i] = tails_i[k - 1] if k > 0 else -1
chain = []; i = tails_i[-1]
while i != -1:
    chain.append(i); i = prev[i]
chain = chain[::-1]
ax = axs[0]; ax.set_aspect("equal")
T, Xp = (us + vs) / math.sqrt(2), (vs - us) / math.sqrt(2)
ax.scatter(Xp, T, s=5, c=GREY)
ax.plot(Xp[chain], T[chain], "-o", color=RED, ms=3, lw=1.2)
ax.plot([0, -1 / math.sqrt(2), 0, 1 / math.sqrt(2), 0], [0, 1 / math.sqrt(2), math.sqrt(2), 1 / math.sqrt(2), 0], color=BLUE)
ax.set_title(f"{N} points sprinkled in a 1+1 diamond; longest chain {len(chain)} ≈ 2√N = {2*math.sqrt(N):.0f}", fontsize=10)
ax.set_xlabel("space"); ax.set_ylabel("time")
ax = axs[1]
Ns = [100, 300, 1000, 3000, 10000]
m = [np.mean([longest_chain_1p1(n, rng) for _ in range(20)]) for n in Ns]
ax.plot(Ns, np.array(m) / np.sqrt(Ns), "o-", color=RED, label="mean longest chain / √N")
nn = np.logspace(2, 4, 50)
ax.plot(nn, 2 - 1.7711 * nn ** (-1 / 3), color=GREY, label="2 − 1.77 N^(−1/3)  (Baik–Deift–Johansson)")
ax.set_xscale("log"); ax.set_xlabel("N"); ax.legend(fontsize=8)
ax.set_title("Counting gives time-like distance; the unit is the density", fontsize=10)
fig.tight_layout(); fig.savefig("figures/5-causal-chain.png"); plt.close(fig)

# ---------------------------------------------------------------- 6. ledger
fig, ax = plt.subplots(figsize=(12, 5.2))
ax.set_xlim(0, 12); ax.set_ylim(0, 6.3); ax.axis("off")
ax.text(0.2, 6.0, "Where each piece of geometry comes from", fontsize=13, weight="bold")
rows = [
    ("3D angles", "SU(2) recoupling: Penrose 1971, Moussouris 1983, Major 1999", "exact with lengths j + ½ (ours: a one-line rewrite)", GREEN),
    ("3D distances", "6j = tetrahedron: Ponzano and Regge 1968 (3D gravity)", "length = half the lift 2j + 1 at k = 2", GREEN),
    ("areas, volumes", "loop gravity: Rovelli and Smolin 1995, Ashtekar and Lewandowski 1997", "unit γ·ℓ_P² put in by hand", ORANGE),
    ("boosts", "SL(2, C): twistors (Penrose 1967), Lorentzian spin foams (Barrett–Crane, EPRL)", "real part of one complex dial", GREEN),
    ("signature 3 + 1", "so(3,1) = sl(2,C), the one real form that is a single complex algebra", "needs 'one dial' assumed", ORANGE),
    ("a length unit", "nobody: G (and γ in loop gravity) is an input", "the law's wall at k = 2 is spin −½: no unit", RED),
    ("time-like distance", "causal sets: chains count proper time (Bombelli et al. 1987)", "unit = density, put in by hand", ORANGE),
]
ax.text(0.2, 5.45, "piece", weight="bold"); ax.text(2.3, 5.45, "known source", weight="bold"); ax.text(8.3, 5.45, "what the law adds", weight="bold")
for i, (a, b, c, col) in enumerate(rows):
    y = 4.85 - i * 0.68
    box(ax, 0.1, y - 0.22, 11.8, 0.56, "", col, alpha=0.10)
    ax.text(0.2, y, a, fontsize=9.5, weight="bold"); ax.text(2.3, y, b, fontsize=8.5); ax.text(8.3, y, c, fontsize=8.5)
ax.text(0.2, 0.05, "Green: in hand. Orange: in hand with a choice or a unit put in. Red: missing for everyone.", fontsize=9, color=GREY)
fig.tight_layout(); fig.savefig("figures/6-ledger.png"); plt.close(fig)
print("figures written")
