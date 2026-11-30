"""Round 2 pictures for 6.2.8: charts that deform. Reads runs2_results.json, snapshots2.npz (runs2.py) and
tubes3d_results.json, tubes3d.npz (tubes3d.py). matplotlib + numpy, a few seconds."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

plt.rcParams.update({"font.size": 10, "axes.titlesize": 11})
RED, BLUE, GREY, GREEN, ORANGE, PURPLE = "#c0392b", "#2c6fbb", "#888888", "#27ae60", "#e67e22", "#8e44ad"
TWO_PI = 2 * np.pi
rng = np.random.default_rng(3)
R = json.load(open("runs2_results.json"))
S = np.load("snapshots2.npz")
T3 = json.load(open("tubes3d_results.json"))
S3 = np.load("tubes3d.npz")
NAMES = R["ladder_names"]
CASES = ["same-equal", "same-2to1", "same-4to1", "same-far", "opposite-equal", "opposite-2to1"]
LABEL = {"same-equal": "same spin, 1 : 1", "same-2to1": "same spin, 2 : 1", "same-4to1": "same spin, 4 : 1",
         "same-far": "same spin, 1 : 1, farther apart", "opposite-equal": "opposite spin, 1 : 1 (dipole)",
         "opposite-2to1": "opposite spin, 2 : 1"}
LADCOL = [GREY, BLUE, GREEN, ORANGE, PURPLE, "k"]


def ellipse(ax, v, color="k", k=2.0, centre=np.pi + np.pi * 1j):
    Sg = np.array(v["Sigma"])
    ev, V = np.linalg.eigh(Sg)
    th = np.linspace(0, TWO_PI, 100)
    pts = V @ (np.sqrt(ev)[:, None] * k * np.array([np.cos(th), np.sin(th)]))
    cx, cy = v["c"][0] + centre.real, v["c"][1] + centre.imag
    ax.plot(cx + pts[0], cy + pts[1], color=color, lw=1.4)
    ax.plot(cx, cy, "+", color=color, ms=6)


def field(ax, w, title, zoom=1.6, f=None):
    lim = np.abs(w).max()
    ax.imshow(w.astype(float), origin="lower", extent=[0, TWO_PI, 0, TWO_PI], cmap="RdBu_r", vmin=-lim, vmax=lim)
    cx, cy = np.pi, np.pi
    if f is not None and f.get("v"):      # centre the view on the pins (a curving pair walks off)
        cx += np.mean([v["c"][0] for v in f["v"]]); cy += np.mean([v["c"][1] for v in f["v"]])
    ax.set_xlim(cx - zoom, cx + zoom); ax.set_ylim(cy - zoom, cy + zoom)
    ax.set_title(title, fontsize=9); ax.set_xticks([]); ax.set_yticks([])


def frame_at(name, t):
    return min(R[name]["frames"], key=lambda f: abs(f["t"] - t))


# ---------- 7. the deformation ladder on the merging pair ----------
fig = plt.figure(figsize=(15, 8.2))
for j, t in enumerate((5, 15, 20, 25, 30, 35)):
    ax = fig.add_subplot(2, 6, j + 1)
    k = list(S["same-equal_t"]).index(t)
    f = frame_at("same-equal", t)
    field(ax, S["same-equal_w"][k], f"t = {t}: {f['n']} chart{'s' if f['n'] > 1 else ''}", zoom=1.1, f=f)
    for v in f.get("v", []):
        ellipse(ax, v)
ax = fig.add_subplot(2, 3, 4)
F = [f for f in R["same-equal"]["frames"] if "ladder" in f]
tt = [f["t"] for f in F]
ax.plot([f["t"] for f in R["same-equal"]["frames"]], [100 * f["round"] for f in R["same-equal"]["frames"]], "--",
        color=GREY, label="round Gaussian (round 1)")
ax.plot([f["t"] for f in R["same-equal"]["frames"]], [100 * f["oval"] for f in R["same-equal"]["frames"]], "-",
        color=RED, lw=2, label="one oval (one affine chart)")
for i, nm in enumerate(NAMES):
    ax.plot(tt, [100 * f["ladder"][i][0] for f in F], color=LADCOL[i], lw=1, label=nm)
ax.axvspan(23, 31, color="k", alpha=0.06); ax.text(23.3, 21, "merging", fontsize=8)
ax.set_xlabel("time"); ax.set_ylabel("velocity error of the per-vortex picture, %")
ax.set_title("7a. Each step of the deformation ladder on the merging pair")
ax.legend(fontsize=7)
ax = fig.add_subplot(2, 3, 5)
moments = [(8, "apart, t = 8"), (26, "merging, t = 26"), (36, "merged, t = 36")]
steps = ["round Gaussian", "one oval"] + NAMES
x = np.arange(len(steps))
for k, (t, lab) in enumerate(moments):
    f = min(F, key=lambda f: abs(f["t"] - t))
    vals = [f["round"], f["oval"]] + [e for e, p in f["ladder"]]
    ax.bar(x + (k - 1) * 0.27, [100 * v for v in vals], 0.27, label=lab, color=[GREEN, RED, BLUE][k])
ax.set_xticks(x); ax.set_xticklabels(steps, rotation=35, ha="right", fontsize=8)
ax.set_ylabel("error, %"); ax.legend(fontsize=8)
ax.set_title("7b. What each step buys: one oval helps while apart,\nnot at merger; after merger it's the profile")
ax = fig.add_subplot(2, 3, 6)
for t, col in ((8, BLUE), (16, GREEN), (20, ORANGE), (24, RED)):
    f = frame_at("same-equal", t)
    rings = f["v"][0]["rings"]
    rmax = 0.5 * f["d"]
    rr = [(k + 0.5) * rmax / len(rings) for k in range(len(rings))]
    ax.plot([r for r, (a, e) in zip(rr, rings) if e is not None], [e for a, e in rings if e is not None], "o-",
            color=col, label=f"t = {t}")
ax.set_xlabel("distance from the pin"); ax.set_ylabel("oval part (m = 2) / round part, ring by ring")
ax.set_title("7c. The core stays round, the skirt goes oval:\none affine chart can't hold both")
ax.legend(fontsize=8)
fig.subplots_adjust(left=0.05, right=0.98, top=0.95, bottom=0.13, hspace=0.35, wspace=0.3)
plt.savefig("figures/7-deformation-ladder.png", dpi=110); plt.close()

# ---------- 8. the encounters ----------
fig = plt.figure(figsize=(15, 8))
for j, name in enumerate(CASES):
    ax = fig.add_subplot(2, 6, j + 1)
    ts = list(S[name + "_t"])
    k = min(range(len(ts)), key=lambda i: abs(ts[i] - (5 if "4to1" in name else (4 if "opposite-equal" in name else 15))))
    f = frame_at(name, ts[k])
    field(ax, S[name + "_w"][k], f"{LABEL[name]}\nt = {ts[k]:.0f}", zoom=1.3, f=f)
    for v in f.get("v", []):
        ellipse(ax, v)
ax = fig.add_subplot(2, 2, 3)
x = np.arange(len(CASES))
for i, (lab, key, col) in enumerate((("round Gaussian", "round", GREY), ("one oval", "oval", RED),
                                     ("ovals per ring + shift", 2, GREEN), ("up to m = 8", 5, "k"))):
    vals = []
    for name in CASES:
        F = [f for f in R[name]["frames"] if "ladder" in f]
        vals.append(np.mean([f[key] if isinstance(key, str) else f["ladder"][key][0] for f in F]))
    ax.bar(x + (i - 1.5) * 0.2, [100 * v for v in vals], 0.2, color=col, label=lab)
ax.set_xticks(x); ax.set_xticklabels([LABEL[n] for n in CASES], rotation=25, ha="right", fontsize=8)
ax.set_ylabel("mean velocity error over the run, %"); ax.legend(fontsize=8)
ax.set_title("8a. Every encounter: one oval helps when nothing merges;\nmerges and stripping need the ladder")
ax = fig.add_subplot(2, 2, 4)
for name, col in zip(CASES, [RED, ORANGE, PURPLE, BLUE, GREEN, GREY]):
    tt, lam = [], []
    for f in R[name]["frames"]:
        if f.get("v") and len(f["v"]) == 2:
            tt.append(f["t"]); lam.append(max(v["lam"] for v in f["v"]))
    ax.plot(tt, lam, color=col, label=LABEL[name])
ax.set_xlabel("time (until the charts merge)"); ax.set_ylabel("axis ratio of the more squashed oval")
ax.set_title("8b. How much each encounter squashes its vortices")
ax.legend(fontsize=7)
fig.subplots_adjust(left=0.05, right=0.98, top=0.93, bottom=0.17, hspace=0.3, wspace=0.25)
plt.savefig("figures/8-encounters.png", dpi=110); plt.close()

# ---------- 9. reading each oval off its neighbours ----------
fig, axs = plt.subplots(1, 3, figsize=(15, 4.8))
ax = axs[0]
for name, col in zip(CASES, [RED, ORANGE, PURPLE, BLUE, GREEN, GREY]):
    xs, ys = [], []
    for f in R[name]["frames"]:
        if f.get("v") and len(f["v"]) == 2 and f["t"] >= 4:
            for v in f["v"]:
                if v["pred"] and v["pred"][0] < 3:
                    xs.append(v["pred"][0] - 1); ys.append(v["lam"] - 1)
    ax.plot(xs, ys, "o", ms=3, color=col, label=LABEL[name])
ax.plot([0, 1], [0, 1], "k--", lw=0.8)
ax.set_xlim(0, 1); ax.set_ylim(0, 1.5)
ax.set_xlabel("stretch the neighbour's flow predicts (axis ratio − 1)")
ax.set_ylabel("stretch measured")
ax.set_title("9a. Each oval read off its neighbour (steady Kida patch):\nproportional, about two-thirds of the patch's stretch")
ax.legend(fontsize=7)
ax = axs[1]
for name, col in zip(CASES, [RED, ORANGE, PURPLE, BLUE, GREEN, GREY]):
    xs, ys = [], []
    for f in R[name]["frames"]:
        if f.get("v") and len(f["v"]) == 2 and f["t"] >= 4:
            for v in f["v"]:
                if v["pred"] and v["pred"][0] < 3:
                    xs.append(abs(np.degrees(v["pred"][1] + np.pi / 2) % 180 - 90))
                    ys.append(abs(np.degrees(v["ang"] + np.pi / 2) % 180 - 90))
    ax.plot(np.array(xs) + rng.normal(0, 1.5, len(xs)), ys, "o", ms=3, color=col, alpha=0.6)
ax.set_xlim(-8, 98); ax.set_ylim(-5, 95); ax.plot([0, 90], [0, 90], "k--", lw=0.8)
ax.set_xticks([0, 90]); ax.set_xticklabels(["along the line", "across it"])
ax.set_xlabel("predicted long axis, against the line between pins (dots spread sideways to be seen)")
ax.set_ylabel("measured long axis, degrees from the line")
ax.set_title("9b. Direction: same spin squashes along the line,\nopposite spin across it")
ax = axs[2]
for name, j, col in (("same-equal", 0, RED), ("same-2to1", 1, ORANGE), ("same-4to1", 1, PURPLE),
                     ("same-far", 0, BLUE), ("opposite-equal", 0, GREEN)):
    tt, ew, lost = [], [], None
    for f in R[name]["frames"]:
        if f.get("v") and len(f["v"]) == 2:
            v = f["v"][j]
            tt.append(f["t"]); ew.append(v["e"] / v["w"])
            if lost is None and (v["pred"] is None or v["pred"][0] > 3):
                lost = (f["t"], v["e"] / v["w"])
    ax.plot(tt, ew, color=col, label=LABEL[name] + (" (weaker one)" if j else ""))
    if lost:
        ax.plot(*lost, "x", color=col, ms=10, mew=2)
    gone = next((f["t"] for f in R[name]["frames"] if f["n"] < 2), None)
    if gone:
        ax.axvline(gone, color=col, ls=":", lw=1)
ax.set_xlabel("time"); ax.set_ylabel("neighbour's strain / own spin, e / w")
ax.set_title("9c. ✕ = no steady oval left in the neighbour's flow;\ndotted = the charts merge (or the weak one is gone)")
ax.legend(fontsize=7)
plt.tight_layout(); plt.savefig("figures/9-ovals-from-neighbours.png", dpi=110); plt.close()

# ---------- 10. what composes ----------
fig, axs = plt.subplots(1, 3, figsize=(15, 4.8))
ax = axs[0]
ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")
for (x0, y0, w_, h_, col, txt) in ((0.2, 0.2, 9.6, 9.6, "#f3e5f5", ""), (1.2, 1.2, 7.6, 6.2, "#e3f2fd", ""),
                                   (2.4, 2.2, 5.2, 3.0, "#e8f5e9", "")):
    ax.add_patch(FancyBboxPatch((x0, y0), w_, h_, boxstyle="round,pad=0.1", fc=col, ec="k", lw=1))
ax.text(5, 4.4, "the law: y = m·x + b", ha="center", fontsize=10, weight="bold")
ax.text(5, 3.4, "turn and scale; a round chart\n(one complex slope m)", ha="center", fontsize=8)
ax.text(5, 6.6, "affine: y = m·x + n·x̄ + b", ha="center", fontsize=10, weight="bold")
ax.text(5, 5.8, "adds the conjugate slope n: an oval\n(axis ratio (|m|+|n|)/(|m|−|n|))", ha="center", fontsize=8)
ax.text(5, 9.0, "all area-keeping maps of the plane", ha="center", fontsize=10, weight="bold")
ax.text(5, 8.2, "triangles, pinches, filaments (m ≥ 3):\nno finite family, Arnold's group of 2D flow", ha="center",
        fontsize=8)
ax.set_title("10a. Three nested kinds of chart")
ax = axs[1]
L1 = np.array([[0.4, -1.0], [1.2, -0.4]]); L2 = np.array([[-0.3, -0.8], [0.6, 0.3]])
c1, c2 = np.array([-1.0, 0.0]), np.array([1.0, 0.0])
c = np.linalg.solve(L1 + L2, L1 @ c1 + L2 @ c2)
g = np.linspace(-2.5, 2.5, 15)
X, Y = np.meshgrid(g, g)
P = np.array([X.ravel(), Y.ravel()])
V = L1 @ (P - c1[:, None]) + L2 @ (P - c2[:, None])
ax.quiver(P[0], P[1], V[0], V[1], color=GREY)
ax.plot(*c1, "o", color=BLUE, ms=8); ax.plot(*c2, "o", color=GREEN, ms=8)
ax.plot(*c, "*", color=RED, ms=16)
ax.text(c[0] + 0.15, c[1] + 0.2, "one pin, matrix-weighted", color=RED, fontsize=8)
ax.set_aspect("equal")
ax.set_title("10b. Two oval generators add into one,\nabout a matrix-weighted pin (exact)")
ax = axs[2]
for name, col in (("same-equal", RED), ("same-2to1", ORANGE), ("same-4to1", PURPLE)):
    tt, lam = [], []
    for f in R[name]["frames"]:
        if f["n"] == 1:
            tt.append(f["t"]); lam.append(f["v"][0]["lam"])
    ax.plot(tt, lam, "o-", ms=3, color=col, label=LABEL[name] + (" (the weak one stripped)" if "4to1" in name else ""))
ax.set_xlabel("time"); ax.set_ylabel("axis ratio of the merged vortex")
ax.set_title("10c. After a merge the oval part isn't kept:\nit winds into arms and the vortex goes round")
ax.legend(fontsize=8)
plt.tight_layout(); plt.savefig("figures/10-what-composes.png", dpi=110); plt.close()

# ---------- 11. 3D tubes ----------
fig = plt.figure(figsize=(15, 8))
order = ["parallel", "angle-45", "orthogonal", "angle-135", "antiparallel"]
for j, name in enumerate(("orthogonal", "antiparallel")):
    for k in range(3):
        ax = fig.add_subplot(2, 6, 6 * j + k + 1)
        m = S3[name][k].astype(float)
        ax.imshow(m.max(axis=1).T, origin="lower", cmap="magma", extent=[0, TWO_PI, 0, TWO_PI])
        ax.set_title(f"{name}, t = {[0, 4, 8][k]}\n(side view, x across, z up)", fontsize=8)
        ax.set_xticks([]); ax.set_yticks([])
ax = fig.add_subplot(2, 2, 2)
for name, col in zip(order, [BLUE, GREEN, RED, ORANGE, PURPLE]):
    tt = [r["t"] for r in T3[name]]
    ax.plot(tt, [max(r["tube1"][0], r["tube2"][0]) for r in T3[name]], color=col, label=name)
ax.set_xlabel("time"); ax.set_ylabel("axis ratio of a tube's cross-section oval")
ax.set_title("11a. How flat each tube's cross-section gets where they meet:\nparallel ones merge and flatten; crossing ones barely")
ax.legend(fontsize=8)
ax = fig.add_subplot(2, 2, 4)
ap = T3["antiparallel"]
ax.plot([r["t"] for r in ap], [r["circ_x"] / ap[0]["circ_x"] for r in ap], color=PURPLE, lw=2,
        label="where the bend brings them closest (crest plane)")
ax.plot([r["t"] for r in ap], [r["circ_x0"] / ap[0]["circ_x0"] for r in ap], color=GREY, lw=2, ls="--",
        label="where they are farthest apart (plain spreading)")
ax.set_xlabel("time"); ax.set_ylabel("circulation still along the tubes, share of the start")
ax.set_title("11b. Antiparallel tubes start to reconnect where they are closest\n(coarse: circulation/viscosity 200, 48 points a side)")
ax.legend(fontsize=8)
plt.tight_layout(); plt.savefig("figures/11-tubes-in-3d.png", dpi=110); plt.close()
print("figures 7-11 written")
