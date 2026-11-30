"""Pictures for 1.5.5.1, the Mandelbrot set through the law. Writes figures/*.png (matplotlib, numpy, sympy, mpmath)."""
import os
import numpy as np
import sympy as sp
import mpmath
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.makedirs("figures", exist_ok=True)
WALL = "#d62728"


def law(a, b, k):
    return a + b + k * a * b


def escape(C, n=80):
    Z = np.zeros_like(C)
    E = np.zeros(C.shape)
    for _ in range(n):
        with np.errstate(all="ignore"):
            Z = np.where(np.abs(Z) < 4, Z * Z + C, Z)
        E += np.abs(Z) < 2
    return E


def centres(p):
    c = sp.symbols("c")
    P = sp.Integer(0)
    for _ in range(p):
        P = sp.expand(P ** 2 + c)
    if p == 1:
        return [0j]
    mpmath.mp.dps = 50
    rs = mpmath.polyroots([int(a) for a in sp.Poly(P, c).all_coeffs()], maxsteps=200, extraprec=200)
    out = []
    for r in rs:
        z = 0
        for n in range(1, p + 1):
            z = z * z + r
            if abs(z) < 1e-20:
                if n == p:
                    out.append(complex(r))
                break
    return out


# 1. what the law explains in M
xs, ys = np.linspace(-2.2, 0.7, 900), np.linspace(-1.25, 1.25, 780)
C = xs[None, :] + 1j * ys[:, None]
fig, ax = plt.subplots(figsize=(9.5, 7.6))
ax.imshow(escape(C), extent=(xs[0], xs[-1], ys[0], ys[-1]), origin="lower", cmap="Greys_r", alpha=0.85)
th = np.linspace(0, 2 * np.pi, 400)
card = np.exp(1j * th) / 2 - np.exp(2j * th) / 4
ax.plot(card.real, card.imag, color="C0", lw=2, label="main cardioid: |2·lift| = 1 at the fixed point")
circ = -1 + 0.25 * np.exp(1j * th)
ax.plot(circ.real, circ.imag, color="C1", lw=2, label="period-2 bulb: |composed slope 4(c + 1)| = 1")
cols = plt.cm.plasma(np.linspace(0, 0.9, 6))
for p in range(1, 7):
    cs = np.array(centres(p))
    ax.plot(cs.real, cs.imag, "o", ms=8 - p, color=cols[p - 1], label=f"period {p}: wall returns to wall ({len(cs)} centres)")
ax.legend(fontsize=8, loc="lower left")
ax.set_xlabel("c = (k − k′)·s·(1 + k′s)")
ax.set_title("The Mandelbrot set read through the law: each bulb is where the composed slope (a product of 2·lift)\n"
             "is under 1, and its centre is where the orbit from the wall comes back to the wall", fontsize=10)
plt.tight_layout(); plt.savefig("figures/1-bulbs-and-centres.png", dpi=130); plt.close()

# 2. the second dial: the set of shifts is M pulled back
fig, ax = plt.subplots(1, 2, figsize=(13, 5))
for a, (k, kp) in zip(ax, [(1.0, 0.5), (1.0, 1.0)]):
    sx, sy = np.linspace(-3.4, 1.4, 760), np.linspace(-1.7, 1.7, 540)
    S = sx[None, :] + 1j * sy[:, None]
    X = np.full_like(S, -1 / k)
    E = np.zeros(S.shape)
    for _ in range(80):
        with np.errstate(all="ignore"):
            X = np.where(np.abs(X) < 1e6, law(law(X, X, k), S, kp), X)
        E += np.abs((1 + kp * S) * (1 + k * X)) < 2
    a.imshow(E, extent=(sx[0], sx[-1], sy[0], sy[-1]), origin="lower", cmap="magma", vmin=0, vmax=80)
    a.set_xlabel("shift s")
    if k != kp:
        a.plot([0, -1 / kp], [0, 0], "*", ms=14, color=WALL)
        a.plot([-1 / (2 * kp)], [0], "x", ms=10, color="w")
        a.set_title(f"k = {k:g}, k′ = {kp:g}: two copies of M, glued at s = −1/(2k′) (×);\n"
                    "s = 0 and s = −1/k′ (the k′-wall, stars) both land on c = 0", fontsize=9)
    else:
        a.set_title("k′ = k: one dial for both moves, c = 0 for every shift.\nEvery orbit stays bounded: no fractal", fontsize=9)
fig.suptitle("Self-compose at dial k, then shift at dial k′. The Mandelbrot set needs the two dials to differ.", fontsize=11)
plt.tight_layout(rect=(0, 0, 1, 0.93)); plt.savefig("figures/2-the-second-dial.png", dpi=130); plt.close()
print("figures written")
