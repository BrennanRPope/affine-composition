"""Figures for 7.2.10, the textbook side by side. Writes figures/*.png. Every curve comes from sbs.py
or the jet toolkit it imports."""
import math
from fractions import Fraction as Fr
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import sbs

plt.rcParams.update({"font.size": 10})
BLUE, ORANGE, GREEN, RED, GREY = "#2b6cb0", "#dd6b20", "#2f855a", "#c53030", "#718096"
VCOL = {"H": BLUE, "S": "#a0aec0", "N": ORANGE}

# ---------- Fig 1: the verdict map, chapter by chapter ----------
ROWS = [
    ("2 Limits and\nderivatives", [("E01", "S", "(x-1)/(x²-1)"), ("E02", "H", "√(t²+9) limit"),
                                   ("E03", "N", "squeeze"), ("E04", "S", "limit at ∞"),
                                   ("E05", "H", "f′ by definition"), ("E06", "S", "√x by definition")]),
    ("3 Differentiation\nrules", [("E07", "H", "power rule"), ("E08", "H", "eˣ"), ("E09", "H", "product rule"),
                                  ("E10", "S", "quotient rule"), ("E11", "N", "sin θ/θ"), ("E12", "H", "chain rule"),
                                  ("E13", "S", "implicit"), ("E14", "H", "log diff."), ("E15", "S", "ladder"),
                                  ("E16", "S", "linear approx.")]),
    ("4 Applications", [("E17", "N", "closed interval"), ("E18", "N", "MVT"), ("E19", "H", "(tan x−x)/x³"),
                        ("E20", "N", "eˣ/x² at ∞"), ("E21", "S", "fence"), ("E22", "S", "Newton"),
                        ("E23", "S", "motion")]),
    ("5–6 Integrals", [("E24", "H", "Riemann sums"), ("E25", "H", "FTC"), ("E26", "N", "substitution"),
                       ("E27", "S", "ball volume")]),
    ("7 Techniques", [("E28", "S", "by parts"), ("E29", "N", "trig subst."), ("E30", "N", "partial fract."),
                      ("E31", "H", "trapezoid"), ("E32", "N", "improper")]),
    ("9 Differential\nequations", [("E33", "H", "Euler"), ("E34", "S", "separable"), ("E35", "H", "logistic"),
                                   ("E36", "H", "linear 1st order")]),
    ("11 Series", [("E37", "H", "geometric"), ("E38", "N", "ratio test"), ("E39", "S", "series product")]),
]
fig, ax = plt.subplots(figsize=(14, 6.2))
for r, (chap, items) in enumerate(ROWS):
    y = len(ROWS) - 1 - r
    ax.text(-0.15, y + 0.4, chap, ha="right", va="center", fontsize=9.5, fontweight="bold")
    for i, (eid, v, lab) in enumerate(items):
        ax.add_patch(FancyBboxPatch((i * 1.3, y + 0.06), 1.2, 0.72, boxstyle="round,pad=0.02",
                                    fc=VCOL[v], ec="white", alpha=0.95 if v != "S" else 0.8))
        ax.text(i * 1.3 + 0.6, y + 0.55, eid, ha="center", va="center", fontsize=8,
                color="white" if v != "S" else "black", fontweight="bold")
        ax.text(i * 1.3 + 0.6, y + 0.28, lab, ha="center", va="center", fontsize=7.2,
                color="white" if v != "S" else "black")
tally = {v: sum(1 for _, it in ROWS for _, vv, _ in it if vv == v) for v in "HSN"}
for j, (v, name) in enumerate([("H", "law helps"), ("S", "same work"), ("N", "law doesn't help")]):
    ax.add_patch(FancyBboxPatch((j * 3.2, -1.0), 0.5, 0.4, boxstyle="round,pad=0.02", fc=VCOL[v], ec="white"))
    ax.text(j * 3.2 + 0.65, -0.8, f"{name}: {tally[v]}", va="center", fontsize=10)
ax.set_xlim(-2.3, 13.2); ax.set_ylim(-1.2, len(ROWS)); ax.axis("off")
ax.set_title("Figure 1. 39 worked examples in Stewart's order. Blue: the law helps (mostly by giving a reason). "
             "Grey: the same work. Orange: no help (a bound).", fontsize=10.5)
fig.tight_layout(); fig.savefig("figures/1-verdict-map.png", dpi=130); plt.close(fig)

# ---------- Fig 2: the derivative from the definition keeps a corner (E05) ----------
fig, ax = plt.subplots(1, 2, figsize=(12, 4.4))
f = lambda x: x * x - 8 * x + 9
a = 6.0
xs = np.linspace(4.5, 9.2, 200)
ax[0].plot(xs, f(xs), color=GREY, lw=3, alpha=.5, label="f(x) = x² − 8x + 9")
for k, col in [(2.5, ORANGE), (1.2, GREEN), (0.0, BLUE)]:
    m = float(sbs.e05_definition_quotient(Fr(6), Fr(k).limit_denominator(10))) if k else 2 * a - 8
    ax[0].plot(xs, f(a) + m * (xs - a), color=col, lw=1.6,
               label=(f"step k = {k}: slope {m:g} = 4 + k" if k else "k = 0: tangent, slope 4"))
    if k:
        ax[0].plot([a, a + k], [f(a), f(a + k)], "o", color=col)
ax[0].set_ylim(-6, 20); ax[0].legend(fontsize=8.5, loc="upper left")
ax[0].set_title("A. Secant lines over a step k, at a = 6", fontsize=10)
ks = np.linspace(0, 3, 50)
ax[1].plot(ks, [float(sbs.e05_definition_quotient(Fr(6), Fr(kk).limit_denominator(1000))) for kk in ks],
           color=BLUE, lw=2.2, label="exact quotient (f(a+k) − f(a))/k = 2a − 8 + k")
ax[1].fill_between(ks, 4, 4 + ks, color=ORANGE, alpha=.25, label="the corner: k (what the limit throws away)")
ax[1].axhline(4, color=GREY, ls="--", lw=1)
ax[1].plot([0], [4], "o", color=BLUE, ms=8); ax[1].text(0.1, 4.12, "f′(6) = 4", fontsize=9)
ax[1].set_xlabel("step k"); ax[1].set_ylabel("slope"); ax[1].legend(fontsize=8.5, loc="upper left")
ax[1].set_title("B. The quotient is a straight line in k; the derivative is its value at k = 0", fontsize=10)
fig.suptitle("Figure 2. §2.7 the derivative from the definition: no limit needed to see it, only a corner to drop",
             fontsize=11)
fig.tight_layout(); fig.savefig("figures/2-definition-corner.png", dpi=130); plt.close(fig)

# ---------- Fig 3: one jet pass instead of three rounds of L'Hopital (E19) ----------
x = sbs.Jet.var(5, 0, Fr(0))
num = sbs.SIN0 / sbs.COS0 - x
den = x * x * x
fig, ax = plt.subplots(1, 2, figsize=(12, 4.2), gridspec_kw={"width_ratios": [1.25, 1]})
idx = np.arange(6)
ax[0].bar(idx - 0.18, [float(c) for c in num.c], 0.36, color=BLUE, label="tan x − x")
ax[0].bar(idx + 0.18, [float(c) for c in den.c], 0.36, color=GREY, label="x³")
ax[0].axvspan(-0.5, 2.5, color=ORANGE, alpha=.12)
ax[0].text(1.0, 0.85, "both sit on the wall\nto depth 3 (rungs 0–2 are 0)", ha="center", fontsize=9)
ax[0].annotate("1/3 ÷ 1 = 1/3", (3, 1 / 3), (3.6, 0.65), arrowprops=dict(arrowstyle="->"), fontsize=10)
ax[0].set_xticks(idx); ax[0].set_xticklabels([f"x^{j}" for j in idx]); ax[0].set_ylim(0, 1.1)
ax[0].legend(fontsize=9, loc="upper right"); ax[0].set_title("A. The jet: one pass, read the first rung that isn't 0", fontsize=10)
ax[1].axis("off")
steps = ["(tan x − x)/x³ → 0/0", "L'Hôpital 1: (sec²x − 1)/(3x²) → 0/0",
         "L'Hôpital 2: 2sec²x tan x/(6x) → 0/0", "L'Hôpital 3: (4sec²x tan²x + 2sec⁴x)/6 → 2/6 = 1/3"]
for i, s in enumerate(steps):
    ax[1].text(0.02, 0.85 - i * 0.22, s, fontsize=9.5, transform=ax[1].transAxes,
               bbox=dict(boxstyle="round", fc="#edf2f7", ec=GREY))
ax[1].set_title("B. The textbook: three rounds, each a new derivative", fontsize=10)
fig.suptitle("Figure 3. §4.4 a 0/0 limit is a division on the wall: the jet strips the common depth in one go",
             fontsize=11)
fig.tight_layout(); fig.savefig("figures/3-one-pass-limit.png", dpi=130); plt.close(fig)

# ---------- Fig 4: the logistic is a line in 1/P; the linear ODE is a line in y0 (E35, E36) ----------
fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
r_, K, P0 = 0.08, 1000.0, 100.0
ts = np.linspace(0, 80, 300)
Pt = K / (1 + (K / P0 - 1) * np.exp(-r_ * ts))
ax[0].plot(ts, Pt, color=GREY, lw=3, alpha=.5, label="P(t) = 1000/(1 + 9e^(−0.08t))")
tg = np.arange(0, 81, 8)
Pg = [sbs.e35_logistic_P(P0, r_, K, t, 1.0) for t in tg]
ax[0].plot(tg, Pg, "o", color=BLUE, label="one exact step per year (a line in 1/P)")
ax[0].plot([40], [sbs.e35_logistic_P(P0, r_, K, 40, 1.0)], "o", color=ORANGE, ms=9, label="P(40) ≈ 731.6")
ax[0].set_xlabel("t (years)"); ax[0].legend(fontsize=8); ax[0].set_title("A. §9.4 logistic growth", fontsize=10)
ax[1].plot(np.exp(-r_ * ts), 1 / Pt, color=BLUE, lw=2.2)
ax[1].plot(np.exp(-r_ * tg), 1 / np.array(Pg), "o", color=BLUE)
ax[1].set_xlabel("e^(−0.08 t)"); ax[1].set_ylabel("u = 1/P")
ax[1].set_title("B. In u = 1/P the same curve is a straight line:\nu = 1/K + (1/P0 − 1/K) e^(−rt)", fontsize=10)
xx = np.linspace(0, 1.6, 100)
for y0 in [0, 1, 2, 3, 4]:
    ax[2].plot(xx, 2 + (y0 - 2) * np.exp(-xx ** 3), color=BLUE if y0 != 2 else ORANGE, lw=1.8,
               label=f"y0 = {y0}" if y0 in (0, 2, 4) else None)
ax[2].set_xlabel("x"); ax[2].legend(fontsize=8)
ax[2].set_title("C. §9.5 y′ + 3x²y = 6x²: every answer is\ny = m·y0 + b, m = e^(−x³), b = 2(1 − m)", fontsize=10)
fig.suptitle("Figure 4. Two differential equations whose answers are lines y = mx + b in the right coordinate",
             fontsize=11)
fig.tight_layout(); fig.savefig("figures/4-ode-answers-are-lines.png", dpi=130); plt.close(fig)

# ---------- Fig 5: Riemann sums are exact sums back at step k (E24) ----------
fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
n = 5
xs = np.linspace(0, 1, 200)
ax[0].plot(xs, xs ** 2, color=GREY, lw=3, alpha=.6)
for i in range(1, n + 1):
    ax[0].add_patch(plt.Rectangle(((i - 1) / n, 0), 1 / n, (i / n) ** 2, fc=BLUE, alpha=.35, ec=BLUE))
L, R = sbs.e24_riemann(n)
ax[0].set_title(f"A. Right sum, n = {n}: S at step 1/5 gives R = {R} exactly", fontsize=10)
ns = [2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 50]
ax[1].plot([1 / m for m in ns], [float(sbs.e24_riemann(m)[1] - Fr(1, 3)) for m in ns], "o", color=BLUE,
           label="R_n − 1/3, exact, from the sum back")
kk = np.linspace(0, 0.5, 100)
ax[1].plot(kk, kk / 2 + kk ** 2 / 6, color=ORANGE, label="k/2 + k²/6 (the corners)")
ax[1].set_xlabel("step k = 1/n"); ax[1].legend(fontsize=9)
ax[1].set_title("B. The overshoot is all corner, and it is 0 at k = 0", fontsize=10)
fig.suptitle("Figure 5. §5.1 area under x²: falling powers make the Riemann sum exact, no Σi² formula",
             fontsize=11)
fig.tight_layout(); fig.savefig("figures/5-riemann-exact.png", dpi=130); plt.close(fig)

# ---------- Fig 6: a geometric series is the fixed point of a line (E37) ----------
fig, ax = plt.subplots(figsize=(6.2, 5))
parts, fixed = sbs.e37_geometric(Fr(5), Fr(-2, 3), 9)
ss = np.linspace(0, 5.5, 50)
ax.plot(ss, 5 - 2 / 3 * ss, color=BLUE, lw=2, label="the line s → 5 − (2/3)s")
ax.plot(ss, ss, color=GREY, ls="--", label="s = s")
pts, s = [], 0.0
for p in parts:
    pts += [(s, float(p)), (float(p), float(p))]
    s = float(p)
cx, cy = zip(*([(0, 0)] + pts))
ax.plot(cx, cy, color=ORANGE, lw=1.2, label="partial sums, one step of the line each")
ax.plot([3], [3], "o", color=RED, ms=8)
ax.annotate("sum = b/(1 − m) = 3", (3, 3), (4.0, 4.4), fontsize=10, arrowprops=dict(arrowstyle="->"))
ax.set_xlabel("partial sum s_n"); ax.set_ylabel("s_(n+1)"); ax.legend(fontsize=8.5, loc="lower left")
ax.set_title("Figure 6. §11.2 Σ 5(−2/3)^(n−1): the sum is where the line\ncrosses s = s", fontsize=10.5)
fig.tight_layout(); fig.savefig("figures/6-geometric-fixed-point.png", dpi=130); plt.close(fig)
print("wrote 6 figures")
