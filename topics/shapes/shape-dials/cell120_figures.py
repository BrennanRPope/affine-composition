"""Pictures for section 8 of the shape-dials page: the 120-cell (DRAFT). Run: python3 cell120_figures.py"""
import os
import sys
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Line3DCollection, Poly3DCollection

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cell120 as C

FIG = os.path.join(HERE, "figures")
TEAL, ORANGE, PURPLE, GREY, BLUE = "#2a9d8f", "#e76f51", "#8d6cab", "#6c757d", "#1f77b4"
plt.rcParams.update({"font.size": 10, "axes.titlesize": 10})
RES = json.load(open(os.path.join(HERE, "cell120_results.json")))


def rotate_to(c, target):
    """Orthogonal 4x4 map sending unit c to unit target (Householder)."""
    v = c - target
    if np.linalg.norm(v) < 1e-12:
        return np.eye(4)
    v /= np.linalg.norm(v)
    return np.eye(4) - 2 * np.outer(v, v)


def stereo(X):
    """Project S^3 -> R^3 from the point (+1,0,0,0)."""
    return X[..., 1:] / (1 - X[..., :1])


def arcs(V, E, n=12):
    t = np.linspace(0, 1, n)[:, None]
    segs = []
    for i, j in E:
        a, b = V[i], V[j]
        w = np.arccos(np.clip(a @ b, -1, 1))
        P = (np.sin((1 - t) * w) * a + np.sin(t * w) * b) / np.sin(w)
        S = stereo(P)
        segs.extend(np.stack([S[:-1], S[1:]], 1))
    return np.array(segs)


def fig20():
    P = C.build_120cell()
    V, E, cells, centres = P["V"], P["E"], P["cells"], P["centres"]
    M = rotate_to(centres[0], np.array([-1.0, 0, 0, 0]))   # central cell at the origin of the picture
    W = V @ M.T
    c0 = set(cells[0])
    nb = [k for k in range(1, 120) if len(c0 & set(cells[k])) == 5]
    fig = plt.figure(figsize=(15, 7.4))
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    S = arcs(W, E)
    r = np.linalg.norm(S.mean(1), axis=1)
    keep = r < 3.2
    col = np.clip(0.25 + 0.5 * np.exp(-r[keep] / 1.2), 0, 1)
    ax.add_collection3d(Line3DCollection(S[keep], colors=[(0.2, 0.3, 0.45, a) for a in col], linewidths=0.5))
    inner = [(i, j) for i, j in E if i in c0 and j in c0]
    ax.add_collection3d(Line3DCollection(arcs(W, inner), colors=ORANGE, linewidths=2.2))
    m = 1.6
    ax.set_xlim(-m, m); ax.set_ylim(-m, m); ax.set_zlim(-m, m); ax.set_box_aspect((1, 1, 1)); ax.set_axis_off()
    ax.view_init(18, 30)
    ax.set_title("A. The 120-cell's surface, a 3-sphere tiled by 120 dodecahedra,\nprojected into our space "
                 "(one cell in orange at the centre; outer cells cut off)", fontsize=10.5)
    ax = fig.add_subplot(1, 2, 2, projection="3d")
    ax.add_collection3d(Line3DCollection(arcs(W, inner), colors=ORANGE, linewidths=2.4))
    # neighbours across opposite faces get the same colour: in Poincare's space they are the same cell
    cen = stereo((centres @ M.T))
    pal = [BLUE, TEAL, PURPLE, "#c9184a", "#e9c46a", "#57a773"]
    done = {}
    ci = 0
    for k in nb:
        opp = [q for q in nb if q != k and np.allclose(cen[q] / np.linalg.norm(cen[q]), -cen[k] / np.linalg.norm(cen[k]),
                                                         atol=1e-6)]
        key = tuple(sorted([k] + opp))
        if key not in done:
            done[key] = pal[ci % 6]; ci += 1
        ed = [(i, j) for i, j in E if i in set(cells[k]) and j in set(cells[k]) and not (i in c0 and j in c0)]
        ax.add_collection3d(Line3DCollection(arcs(W, ed), colors=done[key], linewidths=1.1, alpha=0.85))
    m = 1.0
    ax.set_xlim(-m, m); ax.set_ylim(-m, m); ax.set_zlim(-m, m); ax.set_box_aspect((1, 1, 1)); ax.set_axis_off()
    ax.view_init(18, 30)
    ax.set_title("B. The centre cell and its 12 neighbours. Each colour is a pair of neighbours\nacross opposite "
                 "faces; a 36° screw carries one onto the other (check W2)", fontsize=10.5)
    fig.suptitle("Figure 20. The 120-cell: 120 dodecahedra, three around every edge (checks C1–C3). A group of 120 "
                 "screw motions carries any cell onto any other,\nso wrapping the whole thing up leaves one dodecahedron "
                 "with its opposite faces glued: Poincaré's dodecahedral space", fontsize=11.5, y=1.0)
    fig.subplots_adjust(wspace=0.02)
    fig.savefig(os.path.join(FIG, "fig20-120-cell-and-its-wrapping.png"), dpi=115, bbox_inches="tight"); plt.close(fig)


def fig21():
    V, N, F = C.dodeca()
    fig = plt.figure(figsize=(15, 5.6))
    names = {1: "k = 1: twist 36°\nPoincaré's dodecahedral space", 3: "k = 3: twist 108°\nSeifert–Weber space",
             5: "k = 5: twist 180°\nreal projective 3-space"}
    cmap = plt.get_cmap("tab20")
    for p, k in enumerate((1, 3, 5)):
        g = RES["gluings"][str(k)]
        cls = edge_classes(k)
        ax = fig.add_subplot(1, 3, p + 1, projection="3d")
        top = int(np.argmax(N[:, 2])); bot = int(np.argmin(N[:, 2]))
        ax.add_collection3d(Poly3DCollection([V[F[top]], V[F[bot]]], facecolors=["#fde2d8", "#fde2d8"], alpha=0.6,
                                             edgecolors="none"))
        ncl = max(cls.values()) + 1
        for (i, j), c in cls.items():
            ax.plot(*V[[i, j]].T, color=cmap(c % 20), lw=2.6)
        # twist arrow on the top face
        z = V[F[top]][:, 2].mean() + 0.02
        t = np.linspace(0, k * np.pi / 5, 40) + 0.3
        ax.plot(0.32 * np.cos(t), 0.32 * np.sin(t), z + 0 * t, color="k", lw=1.4)
        ax.quiver(0.32 * np.cos(t[-2]), 0.32 * np.sin(t[-2]), z, -np.sin(t[-1]) * 0.06, np.cos(t[-1]) * 0.06, 0,
                  color="k", arrow_length_ratio=1.0)
        m = 0.8
        ax.set_xlim(-m, m); ax.set_ylim(-m, m); ax.set_zlim(-m, m); ax.set_box_aspect((1, 1, 1)); ax.set_axis_off()
        ax.view_init(24, 20)
        size = g["edge_class_sizes"][0]
        geo = {1: "spherical", 3: "hyperbolic", 5: "a hemisphere of the 3-sphere"}[k]
        h1 = {1: "0, like a 3-sphere", 3: "(Z/5)³", 5: "Z/2"}[k]
        ax.set_title(f"{names[k]}\n{ncl} edge colours: {size} edges glue into one,\nso {size} wedges fill 360° → dihedral {360 // size}°\n"
                     f"{geo}; H₁ = {h1}", fontsize=10)
    fig.suptitle("Figure 21. Section 7's gluing, one dimension up. Glue every face of a dodecahedron to the opposite face "
                 "with a twist of k × 36°. Edges of one colour become one edge.\nThe number that meet sets the angle, and "
                 "the angle sets the geometry (checks D1–D3). Shaded: one glued face pair; arrow: the twist",
                 fontsize=11.5, y=1.14)
    fig.subplots_adjust(wspace=0.02)
    fig.savefig(os.path.join(FIG, "fig21-dodecahedron-three-gluings.png"), dpi=115, bbox_inches="tight"); plt.close(fig)


def edge_classes(k):
    """Recompute edge classes (undirected) for drawing."""
    V, N, F = C.dodeca()
    edges = sorted({tuple(sorted((f[i], f[(i + 1) % 5]))) for f in F for i in range(5)})
    uf = C.UF(len(edges)); idx = {e: i for i, e in enumerate(edges)}
    for a in range(len(F)):
        b = [j for j in range(len(F)) if np.allclose(N[j], -N[a], atol=1e-8)][0]
        if a > b:
            continue
        n = N[a]
        M = (np.eye(3) - 2 * np.outer(n, n)) @ C.rot(n, k * np.pi / 5)
        img = {v: int(np.argmin(np.linalg.norm(V - M @ V[v], axis=1))) for v in F[a]}
        f = F[a]
        for i in range(5):
            x, y = f[i], f[(i + 1) % 5]
            uf.u(idx[tuple(sorted((x, y)))], idx[tuple(sorted((img[x], img[y])))])
    reps = sorted({uf.f(i) for i in range(len(edges))})
    return {e: reps.index(uf.f(i)) for e, i in idx.items()}


def fig22():
    fig, ax = plt.subplots(figsize=(10.5, 6))
    al = np.linspace(0.5, 120, 600)
    c = np.cos(np.radians(al))
    th = np.degrees(np.arccos(c / (1 + c)))
    ax.axvspan(0, 108, color="#e6dcef", alpha=0.6); ax.axvspan(108, 121, color="#fde2d8", alpha=0.6)
    ax.plot(al, th, color="k", lw=2)
    ax.plot([108], [np.degrees(np.arccos(np.cos(np.radians(108)) / (1 + np.cos(np.radians(108)))))], "o", color=GREY, ms=9)
    ax.annotate("flat dodecahedron: 116.57°\n(360/116.57 = 3.09, not whole:\nno flat space from dodecahedra)",
                (108, 116.57), (68, 140), arrowprops=dict(arrowstyle="->", color=GREY), fontsize=9.5, color=GREY)
    labels = {2: "m = 2: a hemisphere\n(k = 5, projective 3-space)", 3: "m = 3: the 120-cell\n(k = 1, Poincaré's space)",
              4: "m = 4: right-angled {5,3,4}\n(not from one dodecahedron)", 5: "m = 5: {5,3,5}\n(k = 3, Seifert–Weber)",
              6: "m = 6: corners at infinity"}
    offs = {2: (78, 172), 3: (114, 96), 4: (60, 62), 5: (30, 92), 6: (4, 70)}
    for l in RES["D4"]["ladder"]:
        mm, d, a = l["m"], l["dihedral"], l["face_corner"]
        ax.plot([a], [d], "o", color=ORANGE if a > 108 else PURPLE, ms=9, zorder=5)
        ax.annotate(labels[mm], (a, d), offs[mm], arrowprops=dict(arrowstyle="->"), fontsize=9.5)
    ax.set_xlabel("corner angle of each pentagon face (degrees): this is the dodecahedron's size dial")
    ax.set_ylabel("dihedral angle (degrees)")
    ax.text(30, 186, "hyperbolic (curvature < 0)", color=PURPLE, fontsize=10)
    ax.text(108.6, 186, "spherical", color=ORANGE, fontsize=10)
    ax.set_xlim(0, 121); ax.set_ylim(50, 195)
    ax.set_title("Figure 22. One dial (how big the dodecahedron is in curved space) with whole-number stops: m "
                 "dodecahedra fit round an edge\nwhen the dihedral angle is 360°/m. The 120-cell is the m = 3 stop "
                 "(check D4)", fontsize=11.5)
    fig.savefig(os.path.join(FIG, "fig22-dodecahedron-size-ladder.png"), dpi=125, bbox_inches="tight"); plt.close(fig)


if __name__ == "__main__":
    for f in (fig20, fig21, fig22):
        f(); print("done", f.__name__)
