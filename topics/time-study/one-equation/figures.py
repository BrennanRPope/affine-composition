"""DRAFT figures for one-equation (Nov 28, 2026). Run after checks.py."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
GREEN, BLUE, MAG, ORANGE, GREY = "#2e8b57", "#1f6fd1", "#c2185b", "#e67e22", "#888888"

# ---------- oe1: one equation, four jobs ----------
fig = plt.figure(figsize=(15, 11.5))
fig.suptitle("DRAFT  oe1 · One equation, four jobs:   1 + k·A = exp(−k·E·t/ħ),   k = e^{iθ}\n"
             "the point A = −1/k is where the left side is 0, the one value exp never reaches", fontsize=14)

# A: helix (k = i), axis = -1/k
ax = fig.add_subplot(2, 2, 1, projection="3d")
t = np.linspace(0, 4, 800); x = 2*np.pi*t
L = np.exp(-1j*x)            # lift; A = (L-1)/k with k=i, centred on -1/k = i
A = (L - 1)/1j
ax.plot(t, A.real, A.imag, color=MAG, lw=2, label="real-time chain (k = i): the helix")
ax.plot(t, np.zeros_like(t), np.ones_like(t), color=GREEN, lw=3, ls="--", label="axis: the point −1/k carried along in time")
ax.set_xlabel("time t  (in turns, h/E each)"); ax.set_ylabel("Re A"); ax.set_zlabel("Im A")
ax.set_title("A · Real time: the chain is a helix whose AXIS is −1/k\nturn rate E/ħ; for a mass at rest E = mc², one turn = h/(mc²)", fontsize=11)
ax.legend(loc="upper left", fontsize=8)

# B: A-plane: orbit / spiral / fall (Wick)
ax = fig.add_subplot(2, 2, 2)
xx = np.linspace(0, 12, 1200)
for th, col, lab in [(90, MAG, "θ = 90°: real time, circles it (quantum phase)"),
                     (45, BLUE, "θ = 45°: spirals in"),
                     (0, GREEN, "θ = 0°: imaginary time, falls straight in")]:
    Lz = np.exp(-np.exp(1j*np.deg2rad(th))*xx*(0.5 if th == 45 else 1))
    ax.plot(Lz.real, Lz.imag, color=col, lw=2, label=lab)
ax.plot(0, 0, "o", ms=14, mfc="white", mec="k", mew=2)
ax.annotate("−1/k  (lift = 0)", (0, 0), (0.18, -0.35), fontsize=11, arrowprops=dict(arrowstyle="->"))
ax.set_aspect("equal"); ax.set_xlim(-1.3, 1.3); ax.set_ylim(-1.3, 1.3)
ax.set_xlabel("Re(1 + kA)"); ax.set_ylabel("Im(1 + kA)")
ax.set_title("B · Wick switch: turn k from i to 1 (k·t fixed)\nsize e^{−(Et/ħ)cos θ}, phase −(Et/ħ) sin θ", fontsize=11)
ax.legend(fontsize=8, loc="upper right")

# C: speed limit
ax = fig.add_subplot(2, 2, 3)
v = np.linspace(0, 0.9999, 600)
ax.plot(v, np.sqrt((1-v)/(1+v)), color=GREEN, lw=2.5, label="lift = √((1−v/c)/(1+v/c)) = e^{−η}")
u = 0.0; us = [0.0]
for _ in range(8):
    u = (u + 0.5)/(1 + 0.5*u); us.append(u)
us = np.array(us)
ax.plot(us, np.sqrt((1-us)/(1+us)), "o", color=MAG, ms=8, label="0.5c added again and again: each step multiplies the lift by 1/√3")
ax.axvline(1, color=ORANGE, ls="--"); ax.text(0.965, 0.6, "v = c\nlift = 0\n= −1/k", color=ORANGE, ha="right", fontsize=11)
ax.set_xlabel("speed v / c"); ax.set_ylabel("lift (Doppler factor)")
ax.set_title("C · Speed limit and arrow: c is where the lift hits 0\napproach = the limit; one step onto it = the one-way step (O3, O4)", fontsize=11)
ax.legend(fontsize=8, loc="lower left")

# D: horizon: Lorentzian falls to light cone, Euclidean circles; smooth only at period 2πc/κ
ax = fig.add_subplot(2, 2, 4)
ax.set_aspect("equal")
for f, col, lab in [(0.5, ORANGE, "loop 0.5 × 2πc/κ: cone point"),
                    (1.0, GREEN, "loop 2πc/κ: smooth disc  →  T = ħκ/(2πc k_B)"),
                    (2.0, BLUE, "loop 2 × 2πc/κ: extra angle")]:
    ang = np.linspace(0, 2*np.pi*f, 400)
    rr = 0.35 + 0.3*[0.5, 1.0, 2.0].index(f)
    ax.plot(rr*np.cos(ang), rr*np.sin(ang), color=col, lw=2.5, label=lab)
ax.plot(0, 0, "o", ms=12, mfc="white", mec="k", mew=2)
ax.annotate("horizon = −1/k\n(x − ct = 0)", (0, 0), (-1.25, -1.15), fontsize=10, arrowprops=dict(arrowstyle="->"))
ax.set_xlim(-1.3, 1.3); ax.set_ylim(-1.3, 1.3); ax.axis("off")
ax.set_title("D · Hawking: near a horizon the same lift is x − ct = ρ e^{−κt/c}\n"
             "Wick-turned it circles the horizon; smooth only for one loop length", fontsize=11)
ax.legend(fontsize=8, loc="upper right")
fig.text(0.5, 0.01, "Green = known physics/maths · Blue = numeric check · Magenta = the law's chain (his) · Orange = where it stops / limit",
         ha="center", fontsize=10)
fig.tight_layout(rect=[0, 0.02, 1, 0.94])
fig.savefig("figures/oe1_one_equation_four_jobs.png", dpi=130)

# ---------- oe2: the map ----------
fig, ax = plt.subplots(figsize=(14, 8.5)); ax.axis("off"); ax.set_xlim(0, 14); ax.set_ylim(0, 9)
fig.suptitle("DRAFT  oe2 · What the equation ties, and what it still takes from outside", fontsize=14)
def box(x, y, w, h, txt, col, fs=10.5):
    ax.add_patch(plt.Rectangle((x, y), w, h, fc=col, alpha=0.18, ec=col, lw=2))
    ax.text(x + w/2, y + h/2, txt, ha="center", va="center", fontsize=fs)
box(4.2, 3.8, 5.6, 1.6, "1 + k·A = exp(−k·E·t / ħ)\nk = e^{iθ}      −1/k  ⇔  lift = 0", MAG, 15)
jobs = [(0.2, 6.8, "ARROW\none step onto −1/k erases\n(1000 states → 1); exp never\nreaches 0 by itself", GREEN),
        (3.7, 6.8, "SPEED LIMIT c\nlift = √((1−v/c)/(1+v/c))\nlift → 0 as v → c", GREEN),
        (7.2, 6.8, "WICK SWITCH\nθ = 90°: orbit (real time, i)\nθ = 0°: fall (imaginary time)", GREEN),
        (10.7, 6.8, "HAWKING T\nloop round −1/k closes at\nħβ = 2πc/κ  →  T = ħc³/(8πGMk_B)", GREEN)]
for x, y, txt, col in jobs:
    box(x, y, 3.1, 1.8, txt, col, 10)
    ax.annotate("", (x + 1.55, y), (7, 5.4), arrowprops=dict(arrowstyle="<-", color=GREY))
box(0.2, 0.6, 4.2, 2.3, "HELIX (his picture)\nθ = 90°, E = mc²: the chain winds\nround the axis −1/k, one turn per h/(mc²)\naxis = straight time (GR)\nturns = phase (QM)", MAG, 10)
box(4.9, 0.6, 4.2, 2.3, "MASS / ENERGY in it\nE sets the turn rate (E/ħ)\nfor a hole, M sets the loop (κ = c⁴/4GM)\none loop of its own helix: Mc²β = 2S/k_B", MAG, 10)
box(9.6, 0.6, 4.2, 2.3, "STILL FROM OUTSIDE\nvalues of ħ, c, m (rescaling changes nothing)\nG (in κ), and E ≥ 0 for which way\nthe arrow points", ORANGE, 10)
for x in (2.3, 7.0, 11.7):
    ax.annotate("", (x, 2.9), (7, 3.8), arrowprops=dict(arrowstyle="<-", color=GREY))
fig.text(0.5, 0.02, "c, i, ħ and E (= mc², or Mc² for a hole) all sit in the one exponent naturally; G and the sign of E do not come from the law.",
         ha="center", fontsize=10.5)
fig.savefig("figures/oe2_map.png", dpi=130)
print("ok")
