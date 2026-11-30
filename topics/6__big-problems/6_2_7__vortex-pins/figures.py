"""Pictures for 6.2.7, one polar pin per vortex. matplotlib + numpy, a few seconds."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from pins import (PINS, SPINS, conj_velocity, velocity, turn_fraction, origin_series, turn, compose, pin_of,
                  run, tracer_exact, pins_in_turn, pins_strang, GROUPINGS, numbers_needed, inside_points)

plt.rcParams.update({"font.size": 10, "axes.titlesize": 11})
RED, BLUE, GREY = "#c0392b", "#2c6fbb", "#888888"
col = lambda g: RED if g > 0 else BLUE


def psi(z, pins=PINS, spins=SPINS, core=0.03):
    """Stream function (its level lines are the streamlines); blobs of radius `core` so the colours stay finite."""
    out = np.zeros(z.shape)
    for c, g in zip(pins, spins):
        r2 = np.abs(z - c) ** 2 + core ** 2
        out += -g / (4 * np.pi) * np.log(r2)
    return out


def mark(ax, pins=PINS, spins=SPINS, s=40):
    for c, g in zip(pins, spins):
        ax.plot(c.real, c.imag, "o", ms=6, color=col(g), mec="k", mew=0.6, zorder=5)


# ---------- 1. the crowd three ways ----------
fig, axs = plt.subplots(1, 3, figsize=(15, 4.8))
x = np.linspace(-1, 1, 400); X, Y = np.meshgrid(x, x); Z = X + 1j * Y
ax = axs[0]
ax.contour(X, Y, psi(Z), levels=40, colors="k", linewidths=0.6)
mark(ax); ax.plot(0, 0, "+", color="green", ms=14, mew=2)
ax.set_aspect("equal"); ax.set_title("1a. Plain x, y: six vortices bunched\nnear the origin (+), red and blue spins")
ax.set_xlabel("x"); ax.set_ylabel("y")
ax = axs[1]
th = np.linspace(-np.pi, np.pi, 500); lr = np.linspace(np.log(0.03), np.log(1.2), 400)
TH, LR = np.meshgrid(th, lr); Zp = np.exp(LR) * np.exp(1j * TH)
ax.contour(TH, LR, psi(Zp), levels=60, colors="k", linewidths=0.6)
for c, g in zip(PINS, SPINS):
    ax.plot(np.angle(c), np.log(abs(c)), "o", ms=6, color=col(g), mec="k", mew=0.6)
ax.axhspan(np.log(np.abs(PINS).min()), np.log(np.abs(PINS).max()), color="orange", alpha=0.15)
ax.set_xlabel("angle about the origin"); ax.set_ylabel("log distance from the origin")
ax.set_title("1b. One pin at the origin (the old view):\nthe crowd smears into a tangled band (orange)")
ax = axs[2]
j = 0; c = PINS[j]
lr = np.linspace(np.log(0.01), np.log(1.2), 400); TH, LR = np.meshgrid(th, lr); Zj = c + np.exp(LR) * np.exp(1j * TH)
ax.contour(TH, LR, psi(Zj, core=0.0), levels=60, colors="k", linewidths=0.6)
for cc, g in zip(PINS, SPINS):
    if cc != c:
        ax.plot(np.angle(cc - c), np.log(abs(cc - c)), "o", ms=6, color=col(g), mec="k", mew=0.6)
ax.axhline(np.log(0.01), color=RED, lw=4)
ax.set_xlabel("angle about vortex 1"); ax.set_ylabel("log distance from vortex 1")
ax.set_title("1c. A pin on vortex 1: near the bottom the\nstreamlines go flat, a pure turn about it")
fig.tight_layout(); fig.savefig("figures/1-the-crowd-three-ways.png", dpi=130); plt.close(fig)

# ---------- 2. one pin makes rings ----------
fig, axs = plt.subplots(1, 2, figsize=(12.5, 5))
ax = axs[0]
radii = np.sort(np.abs(PINS))
for i, r in enumerate(radii[::-1]):
    ax.add_patch(Circle((0, 0), r, fc=plt.cm.YlOrBr(0.15 + 0.12 * i), ec="k", lw=0.5))
for c, g in zip(PINS, SPINS):
    ax.plot([0, c.real], [0, c.imag], ":", color=GREY, lw=0.8)
mark(ax); ax.plot(0, 0, "+", color="green", ms=14, mew=2)
ax.set_xlim(-0.7, 0.7); ax.set_ylim(-0.7, 0.7); ax.set_aspect("equal")
ax.set_title("2a. Seen from one pin, every vortex radius is a seam:\n6 radii, 7 rings, each needing its own series")
ax = axs[1]
rs = np.linspace(0.05, 1.5, 300); thr = np.exp(2j * np.pi * np.arange(256) / 256)
for M, ls in ((4, "-"), (16, "--"), (64, ":")):
    e = [np.median(np.abs(origin_series(r * thr, terms=M) - conj_velocity(r * thr)) / np.abs(conj_velocity(r * thr))) for r in rs]
    ax.semilogy(rs, np.clip(e, 1e-16, 1e8), ls, color="k", label=f"{M} terms")
ax.axvspan(radii[0], radii[-1], color="orange", alpha=0.2, label="the crowd's radii")
ax.set_ylim(1e-16, 1e8); ax.set_xlabel("distance from the origin"); ax.set_ylabel("error of the origin's series")
ax.set_title("2b. Outside the crowd more terms help; inside it\nmore terms make it worse (the series diverges)")
ax.legend(loc="upper right")
fig.tight_layout(); fig.savefig("figures/2-one-pin-makes-rings.png", dpi=130); plt.close(fig)

# ---------- 3. every pin sees a pure turn ----------
fig = plt.figure(figsize=(14, 6.2))
for j, (c, g) in enumerate(zip(PINS, SPINS)):
    ax = fig.add_subplot(2, 4, j + 1 if j < 3 else j + 2)
    lr = np.linspace(np.log(0.005), np.log(0.5), 220); th = np.linspace(-np.pi, np.pi, 260)
    TH, LR = np.meshgrid(th, lr); Zj = c + np.exp(LR) * np.exp(1j * TH)
    ax.contour(TH, LR, psi(Zj, core=0.0), levels=30, colors="k", linewidths=0.5)
    ax.axhline(np.log(0.005), color=col(g), lw=5)
    ax.set_title(f"vortex {j + 1}'s own chart", fontsize=9); ax.set_xticks([]); ax.set_yticks([])
ax = fig.add_subplot(1, 4, 4)
ds = np.logspace(-3, -0.3, 60); ring = np.exp(2j * np.pi * np.arange(200) / 200)
for j, c in enumerate(PINS):
    ax.semilogx(ds, [np.mean(turn_fraction(c + d * ring, c, velocity(c + d * ring))) for d in ds], color=col(SPINS[j]), lw=1)
ax.semilogx(ds, [np.mean(turn_fraction(d * ring, 0, velocity(d * ring))) for d in ds], color="green", lw=2.5, label="about the origin")
ax.axhline(0.5, color=GREY, ls=":"); ax.set_ylim(0, 1.02)
ax.set_xlabel("distance from the pin"); ax.set_ylabel("share of the flow that is a turn")
ax.set_title("3b. Each vortex about its own pin\n(thin) vs the origin (green)"); ax.legend(loc="lower left")
fig.suptitle("3a. One chart per vortex, angle across, log distance up: each goes flat at the bottom (a pure turn)", x=0.38)
fig.tight_layout(); fig.savefig("figures/3-every-pin-a-pure-turn.png", dpi=130); plt.close(fig)

# ---------- 4. two or three pins in tandem ----------
fig, axs = plt.subplots(1, 5, figsize=(17, 4.2), gridspec_kw=dict(width_ratios=[1, 1, 1, 1, 1.6]))
zones = {"far (r = 1.5)": 1.5 * np.exp(2j * np.pi * np.arange(360) / 360),
         "just outside (r = 0.6)": 0.6 * np.exp(2j * np.pi * np.arange(360) / 360),
         "between the vortices": inside_points(1200)}
need = {name: [numbers_needed(z, *v, top=30 if "between" in name else 80) for v in GROUPINGS.values()] for name, z in zones.items()}
for ax, (name, (groups, centres)) in zip(axs[:4], GROUPINGS.items()):
    for i, G in enumerate(groups):
        p = np.mean(PINS[G]) if centres is None else centres[i]
        rad = max(np.max(np.abs(PINS[G] - p)), 0.012)
        ax.add_patch(Circle((p.real, p.imag), rad, fc="orange", alpha=0.25, ec="orange"))
        ax.plot(p.real, p.imag, "+", color="green", ms=10, mew=2)
    ax.add_patch(Circle((0, 0), 0.6, fill=False, ls="--", ec=GREY))
    zi = zones["between the vortices"]; ax.plot(zi.real, zi.imag, ".", color=GREY, ms=0.6)
    mark(ax); ax.set_xlim(-0.75, 0.75); ax.set_ylim(-0.75, 0.75); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(name, fontsize=10)
ax = axs[4]
names = list(GROUPINGS); w = 0.26
for i, (zname, vals) in enumerate(need.items()):
    xs = np.arange(4) + (i - 1) * w
    for xx, v in zip(xs, vals):
        if v is None:
            ax.bar(xx, 130, w, color="none", edgecolor="k", hatch="//")
        else:
            ax.bar(xx, v, w, color=plt.cm.viridis(0.2 + 0.3 * i))
    ax.bar(0, 0, color=plt.cm.viridis(0.2 + 0.3 * i), label=zname)
ax.bar(0, 0, color="none", edgecolor="k", hatch="//", label="never gets there")
ax.set_xticks(range(4)); ax.set_xticklabels(["1 pin", "2 pins", "3 pins", "6 pins"])
ax.set_ylabel("numbers needed for 0.1% error"); ax.set_ylim(0, 175); ax.legend(fontsize=8, loc="upper center", ncol=2)
ax.set_title("4b. Pins at group centres can cost MORE;\nonly a pin on every vortex wins everywhere")
fig.suptitle("4a. Each pin's series only works outside its orange disc. Grey dots: viewing points between the vortices; dashed: r = 0.6", x=0.4)
fig.tight_layout(); fig.savefig("figures/4-two-or-three-pins.png", dpi=130); plt.close(fig)

# ---------- 5. pins in the law's letters ----------
fig, axs = plt.subplots(1, 3, figsize=(15, 4.8))
ax = axs[0]
c = 0.0 + 0.0j; p = 1.0 + 0j
for a, cl in ((0.0, "k"), (0.7, RED), (0.7 + 1.1, BLUE)):
    q = c + (p - c) * np.exp(1j * a); ax.plot(q.real, q.imag, "o", color=cl, ms=8)
t = np.linspace(0, 1.8, 50); ax.plot(np.cos(t), np.sin(t), color=GREY)
ax.plot(0, 0, "+", color="green", ms=14, mew=2)
ax.annotate("turn 0.7", (np.cos(0.35), np.sin(0.35)), xytext=(1.05, 0.35)); ax.annotate("then 1.1", (np.cos(1.25), np.sin(1.25)), xytext=(0.45, 1.05))
ax.set_aspect("equal"); ax.set_xlim(-0.6, 1.5); ax.set_ylim(-0.4, 1.3)
ax.set_title("5a. One pin: turns add, either order.\nThis is the law a + b + k·ab with wall −1/k = the pin")
ax = axs[1]
c1, c2 = 0.0 + 0j, 1.0 + 0j; f, g = turn(1.0, c1), turn(1.0, c2); p = 0.5 + 0.8j
fp = f[0] * p + f[1]; gp = g[0] * p + g[1]
fgp = f[0] * gp + f[1]; gfp = g[0] * fp + g[1]
for (a, b), cl in (((p, gp), BLUE), ((gp, fgp), BLUE), ((p, fp), RED), ((fp, gfp), RED)):
    ax.annotate("", xy=(b.real, b.imag), xytext=(a.real, a.imag), arrowprops=dict(arrowstyle="->", color=cl, lw=1.6))
ax.plot([fgp.real, gfp.real], [fgp.imag, gfp.imag], "k--"); ax.plot(p.real, p.imag, "ko")
for cc in (c1, c2): ax.plot(cc.real, cc.imag, "+", color="green", ms=14, mew=2)
ax.text(0.5 * (fgp + gfp).real + 0.05, 0.5 * (fgp + gfp).imag, "gap = (1−m₁)(1−m₂)(c₁−c₂)", fontsize=9)
ax.set_aspect("equal"); ax.set_title("5b. Two pins: the order matters.\nRed: pin 1 then pin 2. Blue: the other way")
ax = axs[2]
seps = np.linspace(0, 1, 30)
ax.plot(seps, [abs(compose(turn(0.6, 0), turn(0.9, s))[1] - compose(turn(0.9, s), turn(0.6, 0))[1]) for s in seps], "k")
ax.set_xlabel("distance between the two pins"); ax.set_ylabel("size of the gap")
ax.set_title("5c. The gap grows straight with the distance\nbetween pins: zero when they share one (one k)")
fig.tight_layout(); fig.savefig("figures/5-pins-in-the-law.png", dpi=130); plt.close(fig)

# ---------- 6. pairs and the crowd's own pin ----------
fig, axs = plt.subplots(1, 3, figsize=(15, 4.8))
z0 = np.array([0.5 + 0j, -0.5 + 0j])
pth = run(z0, np.array([1.0, 1.0]), 4 * np.pi ** 2 / 2, 400)
ax = axs[0]
for j, cl in ((0, RED), (1, RED)): ax.plot(pth[:, j].real, pth[:, j].imag, color=cl)
ax.plot(0, 0, "+", color="green", ms=14, mew=2); mark(ax, z0, [1, 1]); ax.set_aspect("equal")
ax.set_title("6a. Same spins: the pair circles its mean pin (+)")
pth = run(z0 * 1j * 0.4, np.array([1.0, -1.0]), 6, 300)
ax = axs[1]
for j, cl in ((0, RED), (1, BLUE)): ax.plot(pth[:, j].real, pth[:, j].imag, color=cl)
mark(ax, pth[0], [1, -1]); ax.set_aspect("equal"); ax.annotate("", xy=(2.2, 0), xytext=(1.3, 0), arrowprops=dict(arrowstyle="->"))
ax.set_title("6b. Opposite spins: no pin left (k = 0),\nthe pair walks off in a straight line")
pth = run(PINS, SPINS, 6.0, 3000)
ax = axs[2]
for j in range(6): ax.plot(pth[:, j].real, pth[:, j].imag, color=col(SPINS[j]), lw=0.8)
mark(ax); cv = np.sum(SPINS * PINS) / SPINS.sum(); ax.plot(cv.real, cv.imag, "+", color="green", ms=16, mew=2.5)
ax.set_aspect("equal"); ax.set_title("6c. The six-vortex crowd: paths tangle,\nbut its mean pin (+) never moves")
fig.tight_layout(); fig.savefig("figures/6-pairs-and-the-crowds-pin.png", dpi=130); plt.close(fig)

# ---------- 7. pin by pin, and where pins stop helping ----------
fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.8))
p0 = np.array([0.7 + 0.1j, -0.6 - 0.5j, 0.1 + 0.9j, 0.0 + 0.0j]); hs = np.array([0.08, 0.04, 0.02, 0.01, 0.005])
lie, st = [], []
for h in hs:
    ex = tracer_exact(p0, PINS, SPINS, h, sub=32)
    lie.append(np.abs(pins_in_turn(p0, PINS, SPINS, h) - ex).max()); st.append(np.abs(pins_strang(p0, PINS, SPINS, h) - ex).max())
ax = axs[0]
ax.loglog(hs, lie, "o-", color="k", label="pin after pin: misses ∝ h²")
ax.loglog(hs, st, "s-", color=GREY, label="forward then back: ∝ h³")
ax.set_xlabel("time step h"); ax.set_ylabel("miss after one step"); ax.legend()
ax.set_title("7a. Running the flow one pin at a time:\neach pin turns the tracer about itself")
ax = axs[1]
eps = 1e-9; T = 20.0; steps = 4000; tt = np.linspace(0, T, steps + 1)
for n, cl in ((2, "k"), (3, GREY), (4, BLUE), (6, RED)):
    za = PINS[:n].copy(); zb = za.copy(); zb[0] += eps
    d = np.abs(run(za, SPINS[:n], T, steps) - run(zb, SPINS[:n], T, steps)).max(axis=1) / eps
    ax.semilogy(tt, d, color=cl, label=f"{n} vortices")
ax.set_xlabel("time"); ax.set_ylabel("how much a 10⁻⁹ nudge has grown"); ax.legend()
ax.set_title("7b. Where pins stop helping: with many vortices\nthe motion is chaotic, whatever the chart")
fig.tight_layout(); fig.savefig("figures/7-pin-by-pin-and-the-limit.png", dpi=130); plt.close(fig)
print("figures written")
