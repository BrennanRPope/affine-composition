"""Figures for 4.4.29.1. Reruns checks.py, then draws th1-th4 into figures/."""
import json, runpy
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

g = runpy.run_path("checks.py")
shape_point, jacobi = g["shape_point"], g["jacobi"]
R = json.load(open("results.json"))
BLUE, ORANGE, AQUA, YELLOW, MAG = "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"
STR = [BLUE, ORANGE, AQUA]
INK, GREY = "#222222", "#9c9c9c"
W3 = np.exp(2j * np.pi / 3)
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})

# th1: the triple helix, and what one, two, three and a crowd of strands carry
fig = plt.figure(figsize=(12, 5.6))
ax = fig.add_subplot(1, 2, 1, projection="3d")
t = np.linspace(0, 4 * np.pi, 600)
for j in range(3):
    z = np.exp(1j * (t + 2 * np.pi * j / 3))
    ax.plot(z.real, z.imag, t, color=STR[j], lw=2.2, label=f"space strand {j + 1}")
ax.plot([0, 0], [0, 0], [0, t[-1]], color=GREY, lw=1.5, ls="--")
ax.text(0, 0, t[-1] + 0.6, "time (the axis,\nnot a strand)", ha="center", color=INK)
for tt in (0, 2.2, 4.4, 6.6, 8.8, 11.0):
    z = np.exp(1j * (tt + 2 * np.pi * np.arange(3) / 3))
    zz = np.append(z, z[0])
    ax.plot(zz.real, zz.imag, [tt] * 4, color=GREY, lw=0.8)
ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])
ax.set_title("Three space strands turning together around time\n(a cross-section is always the same triangle, only turned)", fontsize=10)
ax.legend(loc="upper left", fontsize=8, frameon=False)
labels = [("1 strand", "a phase\n(the time helix)"), ("2 strands", "a phase + a size\n(no shape yet)"),
          ("3 strands", "a phase + a size\n+ a sphere of shapes\n= a qubit's states"),
          ("n strands", "a phase + a size\n+ CP$^{n-2}$ of shapes\n= an (n−1)-level system")]
pos = [np.array([0j]), np.array([-0.5, 0.5]) + 0j, np.array([1, W3, W3 ** 2]) * 0.7,
       np.random.default_rng(3).normal(size=9) * 0.45 + 1j * np.random.default_rng(4).normal(size=9) * 0.45]
for i, ((ttl, txt), p) in enumerate(zip(labels, pos)):
    a2 = fig.add_axes([0.53 + 0.115 * i, 0.42, 0.10, 0.36])
    a2.set_xlim(-1.3, 1.3); a2.set_ylim(-1.3, 1.3); a2.set_aspect("equal"); a2.axis("off")
    a2.add_patch(plt.Circle((0, 0), 1.2, fill=False, color=GREY, lw=0.8, ls=":"))
    cols = STR if len(p) <= 3 else [BLUE] * len(p)
    if len(p) == 3:
        a2.add_patch(Polygon(np.c_[p.real, p.imag], closed=True, fc="#eeeeee", ec=GREY))
    a2.scatter(p.real, p.imag, s=60, c=cols[:len(p)], zorder=3)
    a2.set_title(ttl, fontsize=10)
    fig.text(0.53 + 0.115 * i + 0.05, 0.38, txt, ha="center", va="top", fontsize=8.5, color=INK)
fig.text(0.53, 0.86, "Cross-sections, looking down the time axis", fontsize=10, color=INK)
fig.text(0.53, 0.12, "Turning and resizing don't change a shape. Three is the first count with a shape at all:\n"
         "its shapes form a sphere, the same sphere as a two-state quantum system (check T5).", fontsize=9, color=INK)
fig.savefig("figures/th1_triple_helix.png", dpi=140, bbox_inches="tight"); plt.close(fig)

# th2: the shape sphere as a map: height = signed area / size; around = which strand is apart
fig, ax = plt.subplots(figsize=(11, 5.4))
def tri_from_w(lon, lat):
    h = np.sin(lat); r = np.cos(lat)
    w = np.array([r * np.cos(lon), r * np.sin(lon), h])
    # invert the Hopf map: |a|^2 - |b|^2 = w1, conj(a) b = (w2 + i w3)/2
    a = np.sqrt((1 + w[0]) / 2); b = (w[1] + 1j * w[2]) / (2 * a) if a > 1e-9 else 1.0
    q1 = 0; q2 = np.sqrt(2) * a; q3 = (np.sqrt(6) * b + q1 + q2) / 2
    q = np.array([q1, q2, q3], dtype=complex); q -= q.mean()
    return q / np.sqrt(np.sum(abs(q) ** 2))
for lon in np.radians(np.arange(-180, 180, 30)) + np.radians(15):
    for lat in np.radians([-60, -30, 0, 30, 60]):
        q = tri_from_w(lon, lat) * 9
        cx, cy = np.degrees(lon), np.degrees(lat)
        ax.add_patch(Polygon(np.c_[cx + q.real, cy + q.imag], closed=True, fc="#eeeeee", ec=GREY, lw=0.8))
        ax.scatter(cx + q.real, cy + q.imag, s=9, c=STR, zorder=3)
coll = [shape_point([0, 0, 1]), shape_point([1, 0, 0]), shape_point([0, 1, 0])]
for c, nm in zip(coll, ["1 meets 2", "2 meets 3", "1 meets 3"]):
    lo = np.degrees(np.arctan2(c[1], c[0]))
    ax.scatter([lo], [0], marker="x", s=90, color=INK, zorder=4)
    ax.annotate(nm, (lo, 0), (lo, -12), ha="center", fontsize=8.5, color=INK)
ax.axhline(0, color=GREY, lw=0.8)
ax.text(-178, 3, "equator: flat triangles, no pull", fontsize=8.5, color=INK)
ax.text(0, 84, "north pole: equilateral, strands going round one way = the rigid triple helix, strongest pull", ha="center", fontsize=8.5)
ax.text(0, -88, "south pole: equilateral, strands going round the other way", ha="center", fontsize=8.5)
P = R["pull_series_T4"]
ax.set_xlim(-185, 185); ax.set_ylim(-92, 92)
ax.set_xlabel("around the sphere (degrees): which strand stands apart"); ax.set_ylabel("height (degrees): signed area ÷ size")
ax.set_title("The shape sphere: every shape three strands can make, each shown at its place (turning and resizing removed)", fontsize=10)
fig.savefig("figures/th2_shape_sphere.png", dpi=140, bbox_inches="tight"); plt.close(fig)

# th3: the pull of probability is the triangle's signed area
P0 = np.array(P["P0"]); A = np.array(P["area_over_inertia"]); dt = P["dt"]; tt = np.arange(len(P0)) * dt
fig = plt.figure(figsize=(11, 6.4))
tris = R["triangles_T4"]
for i, q in enumerate(tris):
    a3 = fig.add_axes([0.06 + i * 0.112, 0.70, 0.10, 0.22])
    q = np.array([complex(x) for x in q]) if isinstance(q[0], str) else np.array(q, dtype=complex)
    a3.add_patch(Polygon(np.c_[q.real, q.imag], closed=True, fc="#eeeeee", ec=GREY))
    a3.scatter(q.real, q.imag, c=STR, s=30, zorder=3)
    a3.set_xlim(-1.3, 1.3); a3.set_ylim(-1.3, 1.3); a3.set_aspect("equal"); a3.axis("off")
    a3.set_title(f"t = {i * 0.75:.2f}", fontsize=8.5)
fig.text(0.06, 0.95, "The two readings' amplitudes are the triangle's two legs. Mixing them changes its shape:", fontsize=10)
b1 = fig.add_axes([0.08, 0.38, 0.86, 0.24])
b1.plot(tt, P0, color=BLUE, lw=2); b1.set_ylabel("odds of reading 1\n|a|²"); b1.set_xticklabels([])
b1.set_title("Odds of reading 1 over time", fontsize=9.5, loc="left")
b2 = fig.add_axes([0.08, 0.08, 0.86, 0.24])
b2.plot(tt, (2 / np.sqrt(3)) * A, color=ORANGE, lw=2)
b2.axhline(0, color=GREY, lw=0.8)
b2.set_ylabel("signed area ÷ size\n(× 2/√3)"); b2.set_xlabel("time (units of 1/W)")
b2.set_title("The triangle's signed area: the odds climb while it is positive, fall while negative, and stand still when the triangle goes flat", fontsize=9.5, loc="left")
fig.savefig("figures/th3_pull_is_area.png", dpi=140, bbox_inches="tight"); plt.close(fig)

# th4: does the law ask for a braid? Only at slope e^{+-i pi/3}, and then the braid is the helix's own turn
fig, (c1, c2) = plt.subplots(1, 2, figsize=(11, 5))
th = np.linspace(0, 2 * np.pi, 400)
c1.plot(np.cos(th), np.sin(th), color=GREY, lw=1)
for s in (1, -1):
    z = np.exp(s * 1j * np.pi / 3)
    c1.scatter([z.real], [z.imag], s=70, color=BLUE, zorder=3)
    c1.annotate(f"m = e^({'+' if s > 0 else '−'}iπ/3)", (z.real, z.imag), (z.real + 0.1, z.imag + 0.15 * s), fontsize=9)
c1.text(-1.35, -1.3, "Any other slope: the two crossings must be the same map,\nso the braid shrinks to a count of turns", fontsize=8.5, color=INK)
c1.axhline(0, color=GREY, lw=0.5); c1.axvline(0, color=GREY, lw=0.5)
c1.set_aspect("equal"); c1.set_xlim(-1.4, 1.9); c1.set_ylim(-1.4, 1.4)
c1.set_title("Slopes m where the law's maps y = m x + b obey the braid rule\nwith two different crossings: the roots of m² − m + 1 (the trefoil's polynomial)", fontsize=9.5)
m6 = np.exp(1j * np.pi / 3); b1v, b2v = 1.0 + 0j, 0.3 + 0.8j
maps = [(m6, b1v), (m6, b2v), (1 / m6, -b1v / m6), (1 / m6, -b2v / m6)]
pts = {0j}
frontier = {0.25 + 0.1j}
for _ in range(7):
    new = set()
    for p in frontier:
        for m, b in maps:
            new.add(complex(np.round(m * p + b, 9)))
    frontier = new - pts; pts |= new
pts = np.array(sorted(pts, key=lambda z: (z.real, z.imag)))
c2.scatter(pts.real, pts.imag, s=6, color=AQUA, label="where one point can be sent")
c2.legend(loc="lower right", fontsize=8, frameon=False)
for b in (b1v, b2v):
    cc = b / (1 - m6); c2.scatter([cc.real], [cc.imag], marker="*", s=160, color=ORANGE, zorder=3)
c2.set_aspect("equal"); c2.set_title("At m = e^(iπ/3) each crossing is a 60° turn about its own point (stars).\nTogether they tile a hexagonal lattice; two crossings make the helix's third\nof a turn, and three of those (a full turn) do nothing", fontsize=9.5)
c2.set_xticks([]); c2.set_yticks([])
fig.savefig("figures/th4_law_and_braid.png", dpi=140, bbox_inches="tight"); plt.close(fig)
print("figures written")
