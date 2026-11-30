"""Pictures for 6.2.8, one polar pin per vortex in viscous Navier-Stokes. Reads runs_results.json and snapshots.npz
(from runs.py). matplotlib + numpy, about 10 s."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from vpins import Box, TWO_PI, oseen_omega, oseen_rate, find_pins, all_pins, wrap, persistent_peaks

plt.rcParams.update({"font.size": 10, "axes.titlesize": 11})
RED, BLUE, GREY, GREEN, ORANGE = "#c0392b", "#2c6fbb", "#888888", "#27ae60", "#e67e22"
C0 = np.pi + np.pi * 1j
runs = json.load(open("runs_results.json"))
snaps = np.load("snapshots.npz")


def field(ax, w, title, lim=None, box=None, pins=True, frac=0.15):
    lim = lim or np.abs(w).max()
    ext = [0, TWO_PI, 0, TWO_PI]
    ax.imshow(w, origin="lower", extent=ext, cmap="RdBu_r", vmin=-lim, vmax=lim)
    if pins and box is not None:          # charts = persistent peaks of either spin (as in runs.py)
        for sign in (1, -1):
            for iy, ix, p in persistent_peaks(sign * w.astype(float), 1.0):
                ax.plot(box.X[iy, ix], box.Y[iy, ix], "o", ms=5, mfc="none", mec="k", mew=1.2)
    ax.set_title(title); ax.set_xticks([]); ax.set_yticks([])


# ---------- 1. one viscous pin ----------
fig, axs = plt.subplots(1, 3, figsize=(15, 4.6))
ax = axs[0]
r = np.linspace(0, 1.2, 400)
s0, nu = 0.15, 1e-3
for t, a in zip((0, 10, 40, 100), (1.0, 0.75, 0.5, 0.3)):
    s = np.sqrt(s0 ** 2 + 4 * nu * t)
    ax.plot(r, oseen_omega(r, 1.0, s), color=RED, alpha=a, label=f"t = {t}: core {s:.2f}")
ax.set_xlabel("distance from the pin, r"); ax.set_ylabel("spin (vorticity)")
ax.set_title("1a. Viscosity spreads the core, s² = s0² + 4νt;\nthe pin stays put and the total spin stays 1")
ax.legend(fontsize=8)
ax = axs[1]
rr = np.linspace(0.005, 1.0, 400)
ax.loglog(rr, oseen_rate(rr, 1.0, 0.15), color=RED, label="viscous (Lamb–Oseen)")
ax.loglog(rr, 1 / (TWO_PI * rr ** 2), "--", color=GREY, label="point vortex, 1/(2πr²)")
ax.axhline(1 / (TWO_PI * 0.15 ** 2), color=GREEN, lw=0.8, ls=":")
ax.text(0.006, 1 / (TWO_PI * 0.15 ** 2) * 1.3, "finite at the pin: G/(2πs²)", color=GREEN, fontsize=8)
ax.set_xlabel("r"); ax.set_ylabel("turn rate about the pin")
ax.set_title("1b. The wall without the blow-up: the point vortex\nspins infinitely fast at its pin; viscosity caps it")
ax.legend(fontsize=8)
ax = axs[2]
th = np.linspace(-np.pi, np.pi, 300); lr = np.linspace(np.log(0.01), np.log(1.5), 300)
TH, LR = np.meshgrid(th, lr)
spd = oseen_rate(np.exp(LR), 1.0, 0.15)
ax.imshow(spd, origin="lower", aspect="auto", extent=[-np.pi, np.pi, lr[0], lr[-1]], cmap="Oranges")
for y in np.linspace(lr[0], lr[-1], 12):
    ax.annotate("", xy=(2.6, y), xytext=(-2.6, y), arrowprops=dict(arrowstyle="->", color="k", lw=0.7))
ax.set_xlabel("angle about the pin θ"); ax.set_ylabel("log r")
ax.set_title("1c. In the pin's own polar chart every flow line\nis flat: a pure turn (shade = turn rate)")
plt.tight_layout(); plt.savefig("figures/1-one-viscous-pin.png", dpi=110); plt.close()

# ---------- 2. Burgers: a stretched pin ----------
fig, axs = plt.subplots(1, 3, figsize=(15, 4.6))
nuB, g, G = 0.01, 1.0, 1.0
sB = np.sqrt(4 * nuB / g)


def bvel(z):
    return (-g / 2) * z + 1j * z * oseen_rate(np.abs(z), G, sB)


ax = axs[0]
for z0 in 0.9 * np.exp(1j * np.linspace(0, TWO_PI, 7)[:-1]):
    z, path = complex(z0), []
    for _ in range(1500):
        path.append(z)
        k1 = bvel(z); k2 = bvel(z + 0.002 * k1); k3 = bvel(z + 0.002 * k2); k4 = bvel(z + 0.004 * k3)
        z += 0.004 / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    path = np.array(path)
    ax.plot(path.real, path.imag, color=RED, lw=0.8)
ax.add_patch(plt.Circle((0, 0), sB, color=ORANGE, alpha=0.3))
ax.set_aspect("equal"); ax.set_xlim(-1, 1); ax.set_ylim(-1, 1)
ax.set_title("2a. Burgers vortex: inflow −γr/2 plus the swirl.\nTracers spiral in; the core (orange) holds steady")
ax = axs[1]
for z0 in 0.9 * np.exp(1j * np.linspace(0, TWO_PI, 4)[:-1]):
    z, path = complex(z0), []
    for _ in range(1500):
        path.append(z)
        k1 = bvel(z); k2 = bvel(z + 0.002 * k1); k3 = bvel(z + 0.002 * k2); k4 = bvel(z + 0.004 * k3)
        z += 0.004 / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    path = np.array(path)
    ax.plot(np.unwrap(np.angle(path)), np.log(np.abs(path)), color=RED, lw=0.9)
ax.set_xlabel("angle θ (unwrapped)"); ax.set_ylabel("log r")
ax.set_title("2b. The same tracers in the pin's log chart: log r\nfalls at one steady rate γ/2 (a pure shift), θ turns")
ax = axs[2]
rr = np.logspace(-3, 1.5, 300)
ang = np.degrees(np.angle(-g / 2 + 1j * oseen_rate(rr, G, sB)))
ax.semilogx(rr, ang, color=RED)
ax.axhline(90, color=GREY, ls=":"); ax.axhline(180, color=GREY, ls=":")
ax.text(1.2e-3, 92, "pure turn (a vortex)", fontsize=8, color=GREY)
ax.text(1.2e-3, 172, "pure inflow (a sink)", fontsize=8, color=GREY)
ax.axvline(sB, color=ORANGE, lw=0.8)
ax.set_xlabel("r"); ax.set_ylabel("angle of log m (degrees)")
ax.set_ylim(80, 185)
ax.set_title("2c. Each circle's step is y = m x + b with\nlog m = (−γ/2 + iW)dt: turn-like core, sink-like far out")
plt.tight_layout(); plt.savefig("figures/2-burgers-stretched-pin.png", dpi=110); plt.close()

# ---------- 3. a merging pair ----------
box = Box(128, 5e-4)
pt, pw = snaps["pair_t"], snaps["pair_w"].astype(float)
fig = plt.figure(figsize=(15, 8))
for i, k in enumerate([0, 2, 3, 4, 5, 6]):
    ax = fig.add_subplot(2, 6, i + 1)
    w = pw[k]
    ax.imshow(w, origin="lower", extent=[0, TWO_PI, 0, TWO_PI], cmap="RdBu_r", vmin=-w.max(), vmax=w.max())
    for c, gg, s in find_pins(box, w, +1):
        ax.plot(c.real, c.imag, "o", ms=6, mfc="none", mec="k", mew=1.2)
    ax.plot(C0.real, C0.imag, "+", color=GREEN, ms=12, mew=2)
    ax.set_xlim(np.pi - 1.1, np.pi + 1.1); ax.set_ylim(np.pi - 1.1, np.pi + 1.1)
    ax.set_xticks([]); ax.set_yticks([]); ax.set_title(f"t = {pt[k]:.0f}")
pr = runs["pair"]
t = np.array([f["t"] for f in pr])
sep = np.array([np.hypot(f["pins"][0][0] - f["pins"][1][0], f["pins"][0][1] - f["pins"][1][1])
                if (len(f["pins"]) == 2 and f["charts"] == 2) else np.nan for f in pr])
core = np.sqrt(0.15 ** 2 + 4 * 5e-4 * t)
ax = fig.add_subplot(2, 3, 4)
ax.plot(t, sep, color=RED, label="pin separation b")
ax.plot(t, core, color=ORANGE, label="core a (from viscosity)")
ax.axvline(t[np.argmax(core / np.maximum(sep, 1e-9) > 0.24)], color=GREY, ls=":")
ax.text(t[np.argmax(core / np.maximum(sep, 1e-9) > 0.24)] + 0.5, 0.6, "a/b = 0.24", color=GREY, fontsize=8)
ax.set_xlabel("t"); ax.legend(fontsize=8)
ax.set_title("3a. Pins hold their distance until a/b ≈ 0.24,\nthen fall together")
ax = fig.add_subplot(2, 3, 5)
ax.plot(t, [f["err"] for f in pr], color=RED)
ax.set_xlabel("t"); ax.set_ylabel("velocity error of the round-pin picture")
ax.set_title("3b. How well round pins describe the flow:\n2–8% apart, 23% at merger, 11% after")
ax = fig.add_subplot(2, 3, 6)
ax.plot(t, [f["charts"] for f in pr], color="k", drawstyle="steps-post", label="charts (persistent peaks)")
ax.plot(t, [sum(f["G"]) for f in pr], color=RED, label="total spin")
ax.plot(t, [np.hypot(*f["centre"]) * 1e3 for f in pr], color=GREEN, label="centre drift × 1000")
ax.set_xlabel("t"); ax.legend(fontsize=8)
ax.set_title("3c. Two charts become one: spins add (1 + 1 = 2),\nthe new pin lands on the fixed centre (+)")
plt.tight_layout(); plt.savefig("figures/3-a-merging-pair.png", dpi=110); plt.close()

# ---------- 4. the crowd ----------
boxc = Box(128, 1e-3)
ct, cw = snaps["crowd_t"], snaps["crowd_w"].astype(float)
fig = plt.figure(figsize=(15, 8))
lim = np.abs(cw[0]).max() * 0.7
for i in range(6):
    ax = fig.add_subplot(2, 6, i + 1)
    field(ax, cw[i], f"t = {ct[i]:.0f}", lim, boxc)
cr = runs["crowd"]
t = np.array([f["t"] for f in cr])
ax = fig.add_subplot(2, 3, 4)
ax.plot(t, [f["charts"][0] for f in cr], color=RED, drawstyle="steps-post", label="charts spinning one way")
ax.plot(t, [f["charts"][1] for f in cr], color=BLUE, drawstyle="steps-post", label="charts spinning the other")
ax.set_xlabel("t"); ax.legend(fontsize=8); ax.set_ylim(0, 5.5)
ax.set_title("4a. The number of charts is not fixed:\n6 → 3 as vortices merge and get stripped")
ax = fig.add_subplot(2, 3, 5)
ax.plot(t, [f["err"] for f in cr], color="k")
ax.set_xlabel("t"); ax.set_ylabel("velocity error of the per-pin picture")
ax.set_title("4b. Per-pin picture: 8% early, up to 26%\nwhile charts merge, 6–8% once they settle")
ax = fig.add_subplot(2, 3, 6)
m = np.array([f["morse"] for f in cr])
ax.plot(t, m[:, 0], color=RED, label="maxima"); ax.plot(t, m[:, 1], color=BLUE, label="minima")
ax.plot(t, m[:, 2], color=GREY, label="saddles"); ax.plot(t, m[:, 0] + m[:, 1] - m[:, 2], color=GREEN,
                                                            label="max + min − saddles")
ax.set_xlabel("t"); ax.legend(fontsize=8)
ax.set_title("4c. Every critical point of the spin field,\nfaint ones included: the count always balances to 0")
plt.tight_layout(); plt.savefig("figures/4-the-crowd.png", dpi=110); plt.close()

# ---------- 5. chart life cycle ----------
fig, axs = plt.subplots(2, 4, figsize=(15, 7.5))
st, sw = snaps["shear_t"], snaps["shear_w"].astype(float)
boxs = Box(128, 5e-4)
for i in range(4):
    field(axs[0, i], sw[i], f"birth: shear layer, t = {st[i]:.0f}", None, None, pins=False)
    for sign, colr in ((1, "k"), (-1, "k")):
        for iy, ix, p in persistent_peaks(sign * sw[i], 1.0):
            axs[0, i].plot(boxs.X[iy, ix], boxs.Y[iy, ix], "o", ms=6, mfc="none", mec=colr, mew=1.2)
# merge tree of the pair at two times: height of each peak and the saddle between
ax = axs[1, 0]
for k, colr in ((2, RED), (3, ORANGE), (4, GREEN)):
    w = pw[k]
    P = find_pins(box, w, +1)
    ends = [P[0][0], P[1][0]] if len(P) == 2 else [C0 - 0.4, C0 + 0.4]
    axis = (ends[1] - ends[0]) / abs(ends[1] - ends[0])
    s_ = np.linspace(-1.0, 1.0, 300)
    pts = C0 + s_ * axis
    ix = np.round(pts.real / TWO_PI * 128).astype(int) % 128
    iy = np.round(pts.imag / TWO_PI * 128).astype(int) % 128
    ax.plot(s_, w[iy, ix], color=colr, label=f"t = {pt[k]:.0f}")
ax.legend(fontsize=8)
ax.set_title("merge: along the line through the pins, the dip\n(a saddle) fills in until one peak is left")
ax.set_xlabel("distance along the pin axis")
ax = axs[1, 1]
ax.axis("off")
rules = [("birth", "a peak and a saddle appear together\n(roll-up of a shear layer)"),
         ("death", "a peak and a saddle cancel\n(a weak vortex stripped or diffused)"),
         ("merge", "two peaks + their saddle → one peak\npin = spin-weighted mean, spins add"),
         ("split", "the same rule run backwards\n(rare in 2D; same conserved totals)")]
for i, (a, b) in enumerate(rules):
    ax.text(0.0, 0.92 - 0.25 * i, a, fontsize=11, weight="bold")
    ax.text(0.25, 0.92 - 0.25 * i, b, fontsize=8.5, va="top")
ax.set_title("the four events, and what each keeps")
ax = axs[1, 2]
c1, c2, G1, G2 = -0.5 + 0j, 0.5 + 0.2j, 1.5, 0.7
cb = (G1 * c1 + G2 * c2) / (G1 + G2)
x = np.linspace(-1.2, 1.2, 15); X, Y = np.meshgrid(x, x); Z = X + 1j * Y
V = 1j * G1 * (Z - c1) + 1j * G2 * (Z - c2)
ax.quiver(X, Y, V.real, V.imag, color=GREY, scale=40)
for c, gg in ((c1, G1), (c2, G2)):
    ax.plot(c.real, c.imag, "o", color=RED, ms=4 + 4 * gg)
ax.plot(cb.real, cb.imag, "+", color=GREEN, ms=14, mew=2.5)
ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
ax.set_title("the law's generators add exactly: two turns\n= one turn about the weighted pin (+)")
ax = axs[1, 3]
ax.plot(t, [sum(f["charts"]) for f in cr], color="k", drawstyle="steps-post", label="crowd charts")
sh = runs["shear"]
ax.plot([f["t"] for f in sh], [sum(f["charts"]) for f in sh], color=ORANGE, drawstyle="steps-post",
        label="shear-layer charts")
ax.plot([f["t"] for f in pr], [f["charts"] for f in pr], color=RED, drawstyle="steps-post",
        label="pair charts")
ax.set_xlabel("t"); ax.legend(fontsize=8); ax.set_ylim(0, 7)
ax.set_title("counting charts: a variable number,\nchanging only at the four events")
plt.tight_layout(); plt.savefig("figures/5-chart-life-cycle.png", dpi=110); plt.close()

# ---------- 6. the quantum bridges ----------
fig, axs = plt.subplots(1, 3, figsize=(15, 4.8))
x = np.linspace(-1, 1, 17); X, Y = np.meshgrid(x, x); Z = X + 1j * Y
Z[np.abs(Z) < 0.15] = np.nan + 0j
import warnings; warnings.filterwarnings("ignore")
for ax, p, title in ((axs[0], 1j, "6a. φ = z^i (= ψ^i for ψ = z):\na vortex, all turn"),
                     (axs[1], 1.0, "6b. φ = z, the quarter turn back:\na sink, all radial")):
    V = np.conj(-2 * 0.5 * p / Z)
    V = V / np.abs(V)
    ax.quiver(X, Y, V.real, V.imag, color=RED if p == 1j else BLUE)
    ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([]); ax.set_title(title)
ax = axs[2]
ax.axis("off")
rows = [("bridge", "keeps", "loses"),
        ("Madelung\n(Schrödinger → fluid)", "vortices: one\nchart per zero", "viscosity; spin\nin whole steps"),
        ("Wick\n(Schrödinger → heat)", "viscosity-like\nspreading", "the phase, so\nevery vortex"),
        ("Cole–Hopf\n(Burgers → heat)", "the nonlinear term\nand viscosity", "vorticity (curl-free\nonly), pressure"),
        ("Navier–Stokes\nneeds", "vortices and\nviscosity together", "plus pressure for\nincompressibility")]
for i, (a, b, c) in enumerate(rows):
    wgt = "bold" if i in (0, 4) else "normal"
    for xpos, txt in ((0.0, a), (0.37, b), (0.70, c)):
        ax.text(xpos, 0.95 - 0.2 * i, txt, fontsize=8.5, weight=wgt, va="top")
ax.set_title("6c. Each bridge keeps one half of what Navier–Stokes needs")
plt.tight_layout(); plt.savefig("figures/6-quantum-bridges.png", dpi=110); plt.close()
print("figures done")
