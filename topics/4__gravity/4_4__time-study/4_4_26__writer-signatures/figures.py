# Pictures for 4.4.26, looking for the log's writer by its signatures. Floating point; the checks are in checks.py.
import json, math, random, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
R = json.load(open("results.json"))
SHOW, INPUT, HIDE = "#1e8449", "#ca6f1e", "#2471a3"

# ---------------------------------------------------------------- ws1: the scorecard
rows = [
    ("S1", "a top write speed",          "a light cone, same in every frame",            SHOW,  "shows: the law gives it (C28)"),
    ("S4", "a record never erased",      "every write reads back (Liouville, unitarity)", SHOW,  "shows, except at the wall"),
    ("S2", "a fixed write order",        "an arrow of time",                              INPUT, "needs uneven memory (C27, C29)"),
    ("S3", "a cell count",               "number of cells = spacetime volume",            INPUT, "needs random cells (4.4.25)"),
    ("S5", "the order of the writes",    "a field that depends on birth order",           HIDE,  "hidden: scalar writes commute"),
    ("S8", "a tick",                     "speed that depends on wavelength and direction", HIDE, "hidden: 1+1 none, 3+1 ~ (E/E_Pl)²"),
    ("S6", "a cost per write",           "Landauer heat",                                 HIDE,  "hidden: paid only at the wall"),
    ("S7", "deterministic dice",         "Bell odds from a hidden rule",                  HIDE,  "hidden: only by writing outside the cone"),
]
fig, ax = plt.subplots(figsize=(12, 5.4)); ax.axis("off")
ax.set_xlim(0, 12); ax.set_ylim(-1.1, len(rows) + 0.9)
for x, h in ((0.15, "trace"), (0.8, "what a writer would leave"), (3.9, "what we'd see"), (8.2, "verdict")):
    ax.text(x, len(rows) + 0.5, h, fontweight="bold", fontsize=10)
for i, (lab, w, see, col, verdict) in enumerate(rows):
    y = len(rows) - 1 - i
    ax.add_patch(FancyBboxPatch((0.05, y - 0.38), 11.9, 0.76, boxstyle="round,pad=0.02", fc=col, alpha=0.13, ec=col))
    ax.text(0.15, y, lab, va="center", fontweight="bold", color=col)
    ax.text(0.8, y, w, va="center"); ax.text(3.9, y, see, va="center"); ax.text(8.2, y, verdict, va="center", color=col, fontweight="bold")
for j, (c, t) in enumerate(((SHOW, "shows from the law alone"), (INPUT, "shows only with an extra input"), (HIDE, "hidden from inside the record"))):
    ax.add_patch(FancyBboxPatch((0.2 + 3.9 * j, -1.0), 0.3, 0.3, boxstyle="round,pad=0.01", fc=c, ec=c)); ax.text(0.6 + 3.9 * j, -0.85, t, va="center", fontsize=9)
ax.set_title("Looking for the writer by its signatures: the record shows the writer's rules, and hides its hand", fontsize=12)
fig.tight_layout(); fig.savefig("figures/ws1_scorecard.png", dpi=150); plt.close(fig)

# ---------------------------------------------------------------- ws2: commuting writes hide the order
rng = np.random.default_rng(7); random.seed(7)
N = 40; u, v = rng.uniform(0, 1, N), rng.uniform(0, 1, N)
t, x = (u + v) / 2, (u - v) / 2
below = [[j for j in range(N) if u[j] < u[i] and v[j] < v[i]] for i in range(N)]
links = [[j for j in below[i] if not any(j in below[m] for m in below[i])] for i in range(N)]
def order():
    left, out = set(range(N)), []
    while left:
        i = random.choice([i for i in left if all(j not in left for j in below[i])]); out.append(i); left.remove(i)
    return out
fig, ax = plt.subplots(1, 3, figsize=(13, 4.4), gridspec_kw={"width_ratios": [1.2, 1.2, 1]})
for k_, (o, title) in enumerate(((order(), "A. one birth order"), (order(), "B. another birth order"))):
    pos = {e: n for n, e in enumerate(o)}
    for i in range(N):
        for j in links[i]: ax[k_].plot([x[j], x[i]], [t[j], t[i]], color="#bbb", lw=0.7, zorder=1)
    sc = ax[k_].scatter(x, t, c=[pos[i] for i in range(N)], cmap="viridis", s=45, zorder=2)
    ax[k_].set_title(title + "\n(colour = when each event was written)", fontsize=10); ax[k_].set_xlabel("space"); ax[k_].set_ylabel("time")
    ax[k_].plot([0, 0.5, 0, -0.5, 0], [0, 0.5, 1, 0.5, 0], color="k", lw=0.6)
s = R["S5"]
ax[2].bar(["scalar law\n(writes commute)", "matrix law\n(writes don't)"], [s["scalar_fields"], s["matrix_fields"]], color=[HIDE, "#c0392b"])
for i, val in enumerate((s["scalar_fields"], s["matrix_fields"])): ax[2].text(i, val + 0.8, str(val), ha="center", fontweight="bold")
ax[2].set_ylabel("different fields written"); ax[2].set_ylim(0, 46)
ax[2].set_title("C. 150 events, 40 birth orders:\nthe scalar record can't tell them apart", fontsize=10)
fig.tight_layout(); fig.savefig("figures/ws2_order_is_hidden.png", dpi=150); plt.close(fig)

# ---------------------------------------------------------------- ws3: deterministic dice and Bell
th = np.linspace(0, math.pi, 200)
fig, ax = plt.subplots(1, 2, figsize=(12, 4.4))
ax[0].plot(th, -np.cos(th), color="k", lw=2, label="quantum: −cos θ")
ax[0].plot(th, -1 + 2 * th / math.pi, color=INPUT, lw=2, ls="--", label="best local writer (straight line, Bell 1964)")
ax[0].plot(np.linspace(0, math.pi, 7), R["S7"]["E"], "o", color=HIDE, ms=8, label="writer with one write outside its cone (Toner–Bacon)")
ax[0].set_xlabel("angle between the two settings θ"); ax[0].set_ylabel("correlation E"); ax[0].legend(fontsize=8, loc="upper left")
ax[0].set_title("A. A deterministic writer matches quantum odds\nonly if one bit crosses outside the light cone", fontsize=10)
ax[1].bar(["local writer\n(all 16 rules)", "Toner–Bacon\nwriter", "quantum\n2√2"], [2, R["S7"]["CHSH"], 2 * math.sqrt(2)], color=[INPUT, HIDE, "k"])
ax[1].axhline(2, color=INPUT, ls=":"); ax[1].set_ylabel("|CHSH|"); ax[1].set_ylim(0, 3.3)
mb = R["S7"]["marginals_B"]
ax[1].text(1, 3.0, f"B's odds whatever A chose: {', '.join(f'{m:.3f}' for m in mb)}\nwriting B first instead of A: same joint odds", ha="center", fontsize=8)
ax[1].set_title("B. The crossing can't be used to signal,\nso its write order can't be seen", fontsize=10)
fig.tight_layout(); fig.savefig("figures/ws3_deterministic_dice.png", dpi=150); plt.close(fig)

# ---------------------------------------------------------------- ws4: a tick would show as direction-dependent slowing
lam = 1 / math.sqrt(2); ang = np.linspace(0, 2 * math.pi, 361)
fig = plt.figure(figsize=(12, 4.6))
ax0 = fig.add_subplot(1, 2, 1, projection="polar")
for q, c in ((0.5, "#7fb3d5"), (1.2, "#2471a3"), (2.0, "#1b2631")):
    vv = [math.acos(1 + lam**2 * (math.cos(q * math.cos(a)) + math.cos(q * math.sin(a)) - 2)) / (lam * q) for a in ang]
    ax0.plot(ang, vv, color=c, lw=2, label=f"wavelength {2*math.pi/q:.1f} cells")
ax0.plot(ang, np.ones_like(ang), color="k", ls=":", lw=1, label="light, no tick")
ax0.set_ylim(0.7, 1.02); ax0.set_title("A. 2+1 grid: speed by direction\n(short waves slow along the axes)", fontsize=10); ax0.legend(fontsize=7, loc="lower left", bbox_to_anchor=(-0.25, -0.18))
ax1 = fig.add_subplot(1, 2, 2)
E = np.logspace(-3, 20, 200); epl = 1.22e19
ax1.loglog(E, R["S8"]["alpha_axis"] * (E / epl) ** 2, color=HIDE, lw=2, label="grid writer at the Planck length: δv/v ≈ (1/48)(E/E_Pl)²")
ax1.axvline(31, color="k", ls=":"); ax1.text(40, 1e-30, "31 GeV photon\n(GRB 090510)", fontsize=8)
ax1.axhline(5e-18, color="#c0392b", ls="--"); ax1.text(1e-3, 2e-16, "rough reach: about 1 s of delay over 7 Gyr (5×10⁻¹⁸)", fontsize=8, color="#c0392b")
ax1.set_xlabel("photon energy (GeV)"); ax1.set_ylabel("fractional slowing δv/v"); ax1.legend(fontsize=8, loc="lower right")
ax1.set_title("B. A Planck-scale tick is far below what we can see", fontsize=10)
plt.tight_layout(); plt.savefig("figures/ws4_tick_dispersion.png", dpi=150); plt.close()

# ---------------------------------------------------------------- ws5: the only place the writer pays heat
p, k = 101, 3
sizes = [len({(a + w + k * a * w) % p for a in range(p)}) for w in range(p)]
wall = (-pow(k, p - 2, p)) % p
fig, ax = plt.subplots(figsize=(10, 3.6))
ax.bar(range(p), sizes, color=[("#c0392b" if w == wall else SHOW) for w in range(p)], width=0.9)
ax.annotate(f"the wall w = −1/k (= {wall} mod 101):\n101 records merge to 1, log₂101 = 6.66 bits erased",
            xy=(wall, 1), xytext=(wall + 8, 40), arrowprops=dict(arrowstyle="->"), fontsize=9)
ax.set_xlabel("element w composed in (mod 101, dial 3)"); ax.set_ylabel("different results\nfrom 101 inputs")
ax.set_title("Composing with w keeps every record except at the wall: Landauer heat can only be paid there", fontsize=10)
fig.tight_layout(); fig.savefig("figures/ws5_heat_only_at_the_wall.png", dpi=150); plt.close(fig)
print("figures written")
