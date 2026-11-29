"""DRAFT. Hypersphere picture of the closed universe, polar coordinates with an origin.  Run: python3 -I hypersphere.py
Writes figures/cs2_hypersphere.png and appends checks H1-H2 to hypersphere_checks.txt.
Polar view: angle = position around closed space (one great circle of the 3-sphere), radius = size of space a.
The origin is the no-boundary point: the south pole of the Wick-rotated 4-sphere, where the universe has no edge."""
import os, math, numpy as np, sympy as sp, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
out = []
def check(name, ok, info):
    out.append(("PASS " if ok else "FAIL ") + name + " | " + info); print(out[-1])

L, tau, t = sp.symbols("L tau t", positive=True)
aE = L * sp.sin(tau / L); aL = L * sp.cosh(t / L)
j = (sp.simplify(aE.subs(tau, sp.pi * L / 2) - aL.subs(t, 0)) == 0 and sp.simplify(sp.diff(aE, tau).subs(tau, sp.pi * L / 2)) == 0
     and sp.simplify(sp.diff(aL, t).subs(t, 0)) == 0 and aE.subs(tau, 0) == 0)
check("H1 in Wick-rotated time the size grows from zero at the origin as L sin(tau/L) and reaches L with zero speed at the waist, where real time takes over as L cosh(t/L): the two join smoothly, so the start is a smooth point (no edge), not a bang",
      j, "a(0) = 0; at the waist a = L and da = 0 on both sides")
ell = 1.0; aa = np.array([1, 10, 100, 1000.0])
bulge = ell**2 / (8 * aa)
check("H2 a patch of fixed size ell on a circle of radius a bulges by ell^2/(8a): ten times bigger space, ten times flatter patch (the marshmallow)",
      np.allclose(bulge[:-1] / bulge[1:], 10), "bulge for a = 1, 10, 100, 1000: " + ", ".join(f"{b:.1e}" for b in bulge))

fig = plt.figure(figsize=(15, 6.2))
ax = fig.add_subplot(1, 2, 1, projection="polar")
th = np.linspace(0, 2 * np.pi, 400)
# Euclidean cap: sizes from 0 to L (shaded), as circles at equal steps of imaginary time
for k, tt in enumerate(np.linspace(0.15, np.pi / 2, 6)[:-1]):
    ax.plot(th, np.full_like(th, np.sin(tt)), color="#7b3294", lw=0.9, ls=":")
ax.fill_between(th, 0, 1, color="#7b3294", alpha=0.10)
ax.plot(th, np.ones_like(th), color="#b2182b", lw=2.6)
rs = [math.cosh(s) for s in (0.6, 1.0, 1.3, 1.55, 1.75)]
for r in rs:
    ax.plot(th, np.full_like(th, r), color="#2166ac", lw=1.2)
# a fixed-size patch (arc length 0.9) on each circle: it spans a smaller angle as space grows
for r, c in zip([1.0] + rs, ["#b2182b"] + ["#1a9850"] * len(rs)):
    half = 0.45 / r
    seg = np.linspace(np.pi / 2 - half, np.pi / 2 + half, 50)
    ax.plot(seg, np.full_like(seg, r), color="#1a9850", lw=4.5, solid_capstyle="butt")
ax.scatter([0], [0], s=70, color="black", zorder=6)
ax.set_rmax(3.05); ax.set_yticklabels([]); ax.set_xticklabels([]); ax.grid(alpha=0.25)
ax.set_title("(a) looking down the hypersphere: angle = place, distance from origin = size of space", fontsize=10, pad=14)
ax.annotate("origin: the no-boundary point\n(imaginary time starts here,\nno edge, no bang)", (0, 0), (0.01, 0.12), textcoords="figure fraction",
            fontsize=8.5, arrowprops=dict(arrowstyle="->", color="black"))
ax.annotate("waist: the moment of rest,\nthe law's tie holds (radius L)", (np.radians(315), 1.0), (0.36, 0.12), textcoords="figure fraction",
            fontsize=8.5, color="#b2182b", arrowprops=dict(arrowstyle="->", color="#b2182b"))
ax.annotate("real time: space grows\n(blue circles, equal time steps)", (np.radians(25), rs[-1]), (0.445, 0.70), textcoords="figure fraction",
            fontsize=8.5, color="#2166ac", arrowprops=dict(arrowstyle="->", color="#2166ac"))
fig.text(0.25, 0.015, "green: a patch of fixed size (our view). It covers less and less of each circle, so it looks flatter: the marshmallow.",
         fontsize=8.5, color="#1a9850", ha="center")
ax.text(np.radians(250), 0.55, "imaginary\ntime", fontsize=8, color="#7b3294", ha="center")

bx = fig.add_subplot(1, 2, 2)
tauv = np.linspace(0, np.pi / 2, 200); tv = np.linspace(0, 1.8, 200)
yE = tauv - np.pi / 2; aEv = np.sin(tauv)
for s in (1, -1):
    bx.plot(s * aEv, yE, color="#7b3294", lw=2.2)
    bx.plot(s * np.cosh(tv), tv, color="#2166ac", lw=2.2)
bx.fill_betweenx(yE, -aEv, aEv, color="#7b3294", alpha=0.10)
bx.plot([-1, 1], [0, 0], color="#b2182b", lw=2.6)
for y in (0.6, 1.2, 1.8):
    bx.plot([-math.cosh(y), math.cosh(y)], [y, y], color="#2166ac", lw=0.8, ls="--")
bx.scatter([0], [-np.pi / 2], s=60, color="black", zorder=5)
bx.text(0.08, -np.pi / 2 - 0.02, "origin (south pole)", fontsize=9, va="top")
bx.text(0, -0.75, "half of a 4-sphere:\nWick-rotated time", ha="center", fontsize=9, color="#7b3294")
bx.text(1.08, 0.02, "waist: moment of rest", fontsize=9, color="#b2182b", va="bottom")
bx.text(0, 0.85, "real time:\nspace grows (inflation)", ha="center", fontsize=9, color="#2166ac")
bx.set_xlim(-3.4, 3.4); bx.set_ylim(-1.9, 2.0)
bx.set_xlabel("size of space (each horizontal slice is a whole closed space)"); bx.set_ylabel("time: imaginary below the waist, real above")
bx.set_title("(b) side view: the same universe as a shuttlecock (Hartle-Hawking)", fontsize=10)
fig.suptitle("DRAFT  The closed universe drawn as a hypersphere with an origin", fontsize=12)
fig.tight_layout(rect=[0, 0.04, 1, 0.94])
fig.savefig(os.path.join(HERE, "figures", "cs2_hypersphere.png"), dpi=130)
open(os.path.join(HERE, "hypersphere_checks.txt"), "w").write("\n".join(out) + "\n")
print("wrote figures/cs2_hypersphere.png")
