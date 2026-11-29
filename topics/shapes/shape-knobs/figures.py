"""DRAFT pictures for one system of knobs: f6_shape_map.png, f7_knobs.png. Reads results.json and k3_form.npy from checks.py."""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
HERE = os.path.dirname(os.path.abspath(__file__)); FIG = os.path.join(HERE, "figures"); os.makedirs(FIG, exist_ok=True)
R = json.load(open(os.path.join(HERE, "results.json")))
K3 = np.load(os.path.join(HERE, "k3_form.npy"), allow_pickle=True).astype(float)
GREY, BLUE, ORANGE, RED, PURPLE, GREEN = "#777777", "#1f6fc5", "#e08a1e", "#c8372d", "#7b4fa8", "#2e9e4f"
COVER = {"reached": (GREEN, "built by the knobs"), "numbers": (ORANGE, "count right, twist must become a list"),
         "stops": (GREY, "outside the knobs")}
KNOBS = [("rungs", "rungs\n(one per\ndirection)", BLUE), ("law", "law\n(combine)", PURPLE), ("holes/pinch", "holes /\npinch w", GREEN),
         ("twists", "twists c\n(one-sided)", ORANGE), ("gluing twist", "gluing\ntwist e", RED), ("cone angles", "cone\nangles", PURPLE),
         ("geometry", "geometry dials\n(k, d, p,\nfamily pick)", GREY)]

# ---------- f6: the shape map ----------
S = R["shapes"]; n = len(S)
H = 0.36 * n + 2.2
fig, ax = plt.subplots(figsize=(16, H))
fig.subplots_adjust(left=0.33, right=0.98, top=1 - 1.75 / H, bottom=0.01)
ax.set_xlim(-0.5, len(KNOBS) + 1.5); ax.set_ylim(n - 0.5, -0.5); ax.set_axis_off()
prev = None
for i, s in enumerate(S):
    if s["group"] != prev:
        if prev is not None: ax.axhline(i - 0.5, color=GREY, lw=0.6)
        ax.annotate(s["group"].upper(), xy=(0, i - 0.38), xycoords=("axes fraction", "data"), xytext=(-370, 0),
                    textcoords="offset points", fontsize=9.5, color=GREY, fontweight="bold", va="top", annotation_clip=False)
        prev = s["group"]
    name = s["name"].replace("^", "").replace(" x ", " × ")
    ax.annotate(name, xy=(0, i), xycoords=("axes fraction", "data"), xytext=(-6, 0), textcoords="offset points",
                ha="right", va="center", fontsize=11, annotation_clip=False)
    for j, (k, _, c) in enumerate(KNOBS):
        if k in s["knobs"]: ax.add_patch(Rectangle((j - 0.42, i - 0.38), 0.84, 0.76, color=c, alpha=0.85))
        else: ax.add_patch(Rectangle((j - 0.42, i - 0.38), 0.84, 0.76, fill=False, ec="#dddddd", lw=0.6))
    col, _ = COVER[s["verdict"]]
    ax.add_patch(Rectangle((len(KNOBS) + 0.1, i - 0.38), 1.3, 0.76, color=col, alpha=0.9))
    chi = s["chi"]; txt = f"{chi:.3g}" if isinstance(chi, float) and chi != int(chi) else f"{int(chi)}"
    ax.text(len(KNOBS) + 0.75, i, "χ " + txt, ha="center", va="center", fontsize=10, color="white", fontweight="bold")
for j, (_, lab, c) in enumerate(KNOBS):
    ax.annotate(lab, xy=(j, -0.5), xycoords="data", xytext=(0, 6), textcoords="offset points", ha="center", va="bottom",
                fontsize=10.5, color=c, fontweight="bold", annotation_clip=False)
ax.annotate("coverage\nand Euler number", xy=(len(KNOBS) + 0.75, -0.5), xytext=(0, 6), textcoords="offset points",
            ha="center", va="bottom", fontsize=10.5, annotation_clip=False)
handles = [Rectangle((0, 0), 1, 1, color=c) for c, _ in COVER.values()]
fig.legend(handles, [f"{l} ({R['counts'][k]})" for k, (c, l) in COVER.items()], loc="upper center", ncol=3, fontsize=11.5,
           frameon=False, bbox_to_anchor=(0.62, 1 - 0.38 / H))
fig.suptitle("f6 (DRAFT). The useful shapes, and which knobs each one uses.  Not a score: a map of where the knobs reach.",
             fontsize=14, x=0.5, y=1 - 0.05 / H, va="top")
fig.savefig(os.path.join(FIG, "f6_shape_map.png"), dpi=110); plt.close(fig)

# ---------- f7: three knobs up close, and where the knobs stop ----------
fig, axs = plt.subplots(1, 3, figsize=(21, 6.6), gridspec_kw=dict(width_ratios=[1.15, 1.15, 1]))
fig.subplots_adjust(left=0.05, right=0.98, top=0.80, bottom=0.14, wspace=0.28)
fig.suptitle("f7 (DRAFT). A: the holes / pinch knob.  B: the gluing twist changes the shape while the Euler number stays put.  C: where a knob would have to become a matrix.",
             fontsize=14)
a = axs[0]
w = np.linspace(0, 1, 100); a.plot(w, 2 - 2 * w, color=PURPLE, lw=3.5, label="0 to 1: the spun circle's pinch (built, checked)")
for g0 in (1, 2):
    ww = np.linspace(g0, g0 + 1, 50); a.plot(ww, 2 - 2 * ww, color=GREY, lw=2, ls="--", label="between whole holes: not built yet" if g0 == 1 else None)
for g0, lab in [(0, "sphere"), (1, "doughnut"), (2, "2-hole"), (3, "3-hole")]:
    a.plot(g0, 2 - 2 * g0, "o", color=GREEN if g0 else BLUE, ms=11, zorder=5)
    a.annotate(f"{lab}\nχ = {2 - 2 * g0}", (g0, 2 - 2 * g0), xytext=(10, 6), textcoords="offset points", fontsize=11)
a.axhline(0, color=GREY, lw=0.6); a.set_xlabel("knob w (whole values = number of holes)", fontsize=12)
a.set_ylabel("Euler number", fontsize=12); a.set_xlim(-0.2, 3.7); a.set_ylim(-5, 3); a.legend(fontsize=10.5, loc="lower left")
a.set_title("A. holes / pinch: χ = 2 − 2w", fontsize=13)

b = axs[1]
tw = R["twist"]; es = sorted(int(e) for e in tw)
b.axhline(0, color=GREY, lw=1, ls=":")
for e in es:
    nm, h = tw[str(e)]
    b.plot(e, 0, "o", color=RED if e else BLUE, ms=14, zorder=5)
    b.annotate(f"e = {e}\n{nm.replace('real projective 3-space', 'RP3').replace(' x ', ' × ').replace('^', '')}\nloops: {h}",
               (e, 0), xytext=(0, 22 if e % 2 == 0 else -70), textcoords="offset points", ha="center", fontsize=11)
b.set_xlim(-0.8, 5.8); b.set_ylim(-1, 1); b.set_yticks([0]); b.set_yticklabels(["χ = 0\nfor all"], fontsize=11)
b.set_xlabel("gluing twist e: how many times each circle winds as you go once round the sphere", fontsize=11.5)
b.set_title("B. circles over a sphere, glued with twist e", fontsize=13)
for sp in ("top", "right", "left"): b.spines[sp].set_visible(False)

c = axs[2]; c.set_axis_off()
c.set_title("C. a gluing that needs a grid of numbers, not one knob", fontsize=13)
pos = c.get_position()
def grid_ax(x0, y0, w, h, M, lab, col):
    g = fig.add_axes([x0, y0, w, h]); g.imshow(M, cmap="RdBu_r", vmin=-2, vmax=2)
    g.set_xticks([]); g.set_yticks([])
    for sp in g.spines.values(): sp.set_color(col); sp.set_linewidth(2.5)
    g.set_title(lab, fontsize=11, color=col); return g
W = pos.width
grid_ax(pos.x0, pos.y0 + 0.50 * pos.height, 0.07 * W, 0.07 * W * 21 / 6.6, np.array([[1.0]]), "CP²\n[1]", BLUE)
grid_ax(pos.x0, pos.y0 + 0.08 * pos.height, 0.14 * W, 0.14 * W * 21 / 6.6, np.array([[0.0, 1], [1, 0]]), "S²×S²\n2 × 2", GREEN)
g = grid_ax(pos.x0 + 0.30 * W, pos.y0, 0.70 * W, 0.70 * W * 21 / 6.6, K3, "K3: 22 × 22, signature −16", RED)
fig.savefig(os.path.join(FIG, "f7_knobs.png"), dpi=110); plt.close(fig)
print("wrote f6, f7")
