"""Figures for 7.2.9, the jet solver. Writes figures/*.png. Uses jets.py for every curve it can."""
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from jets import Jet, solve, forward, backward, symmetric

plt.rcParams.update({"font.size": 10})
BLUE, ORANGE, GREEN, RED, GREY = "#2b6cb0", "#dd6b20", "#2f855a", "#c53030", "#718096"

# ---------- Fig 1: a jet is samples k apart; k -> 0 merges them into the Taylor jet ----------
fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
t = np.linspace(-0.3, 2.3, 300)
for a_, k in zip(ax, (0.6, 0.25, 0.0)):
    a_.plot(t, np.exp(t), color=GREY, lw=4, alpha=.35, label="the curve e^t")
    if k:
        j = Jet.from_samples([math.exp(i * k) for i in range(4)], k)
        a_.plot([i * k for i in range(4)], j.samples(), "o", color=BLUE, ms=8, label="4 samples, k apart")
        title = f"A{'' if k == .6 else 'B'}. k = {k}: the jet is 4 samples"
    else:
        j = Jet([1, 1, 1 / 2, 1 / 6], 0)
        a_.plot([0], [1], "o", color=BLUE, ms=8, label="samples merged at t = 0")
        title = "C. k = 0: value, rate, curvature, ... at one point"
    a_.plot(t, [j.at(x) for x in t], color=BLUE, label="the jet's curve (Newton form)")
    r = [round(x, 2) for x in j.rungs()]
    a_.set_title(title + f"\nrungs {r}", fontsize=9)
    a_.set_ylim(0, 9); a_.legend(fontsize=8, loc="upper left"); a_.set_xlabel("t")
ax[0].set_title("A. k = 0.6: the jet is 4 samples\nrungs " + str([round(x, 2) for x in Jet.from_samples([math.exp(i * .6) for i in range(4)], .6).rungs()]), fontsize=9)
ax[1].set_title("B. k = 0.25: closer together\nrungs " + str([round(x, 2) for x in Jet.from_samples([math.exp(i * .25) for i in range(4)], .25).rungs()]), fontsize=9)
fig.tight_layout(); fig.savefig("figures/1-jet-is-samples.png", dpi=140); plt.close(fig)

# ---------- Fig 2: the product rule's corner is the law ----------
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
f, g, df, dg = 3.0, 2.0, 1.2, 0.8
a_ = ax[0]
a_.add_patch(Rectangle((0, 0), f, g, color=BLUE, alpha=.25)); a_.text(f / 2, g / 2, "f·g", ha="center", fontsize=12)
a_.add_patch(Rectangle((f, 0), df, g, color=GREEN, alpha=.35)); a_.text(f + df / 2, g / 2, "Δf·g", ha="center")
a_.add_patch(Rectangle((0, g), f, dg, color=ORANGE, alpha=.35)); a_.text(f / 2, g + dg / 2, "f·Δg", ha="center")
a_.add_patch(Rectangle((f, g), df, dg, color=RED, alpha=.5)); a_.text(f + df / 2, g + dg / 2, "Δf·Δg\ncorner", ha="center", fontsize=8)
a_.set_xlim(-.2, 4.6); a_.set_ylim(-.2, 3.2); a_.set_aspect("equal"); a_.axis("off")
a_.set_title("A. One step of a rectangle f × g: the new area has a corner\nΔ(fg) = f·Δg + g·Δf + Δf·Δg")
a_ = ax[1]
rf, rg = df / f, dg / g
ks = np.linspace(0, 1, 50)
a_.plot(ks, rf + rg + ks * rf * rg, color=RED, lw=2, label="rate of f·g = r_f ∘ₖ r_g")
a_.axhline(rf + rg, color=GREY, ls="--", label="r_f + r_g (calculus, k = 0)")
a_.set_xlabel("step k (the dial)"); a_.set_ylabel("relative rate per unit step")
a_.set_title("B. Divide by f·g·k: relative rates combine by the law\nr_fg = r_f + r_g + k·r_f·r_g; the corner fades as k → 0")
a_.legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/2-product-rule-corner-is-the-law.png", dpi=140); plt.close(fig)

# ---------- Fig 3: exponential growth, one solver, two settings ----------
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
t = np.linspace(0, 2, 200)
a_ = ax[0]
a_.plot(t, np.exp(t), color=GREY, lw=4, alpha=.35, label="e^t")
for k, c in ((0.5, ORANGE), (0.25, GREEN), (0.1, BLUE)):
    n = int(2 / k)
    y = solve(lambda t, y: y, 1.0, n, k)
    xs = [i * k for i in range(n + 1)]
    a_.step(xs, y.samples(), where="post", color=c, alpha=.4)
    a_.plot(xs, y.samples(), "o-", color=c, ms=3, label=f"solve(y' = y, k = {k}): slope m = {1 + k:g} per step")
a_.set_title("A. At step k the solver multiplies by the lift m = 1 + k each step\n(the law's power; Euler's polygon)")
a_.legend(fontsize=7); a_.set_xlabel("t")
a_ = ax[1]
y0 = solve(lambda t, y: y, 1.0, 8, 0)
for m in (1, 2, 3, 5, 8):
    a_.plot(t, [Jet(y0.c[:m + 1], 0).at(x) for x in t], label=f"k = 0, {m + 1} rungs")
a_.plot(t, np.exp(t), color=GREY, lw=4, alpha=.35, label="e^t")
a_.set_title("B. At k = 0 the same code gives the Taylor jet\n1, 1, 1, 1, ...: each rung fixed by one round")
a_.legend(fontsize=7); a_.set_xlabel("t")
fig.tight_layout(); fig.savefig("figures/3-growth-one-solver-two-settings.png", dpi=140); plt.close(fig)

# ---------- Fig 4: the oscillator: three steps, one circle ----------
fig, ax = plt.subplots(1, 2, figsize=(11, 4.6))
a_ = ax[0]
th = np.linspace(0, 2 * np.pi, 200)
a_.plot(np.cos(th), np.sin(th), color=GREY, lw=4, alpha=.3, label="exact: the circle")
k, om = 0.35, 1.0
for step, c, name in ((forward, RED, "explicit: m = 1 + ikω"), (backward, BLUE, "implicit: m = lift of the law's inverse"),
                      (symmetric, GREEN, "half each way: |m| = 1")):
    z, pts = 1 + 0j, [1 + 0j]
    for _ in range(36):
        z *= step(1j * om, k); pts.append(z)
    a_.plot([p.real for p in pts], [p.imag for p in pts], "o-", ms=3, color=c, label=name)
z1 = forward(1j * om, k)
a_.annotate("", xy=(z1.real, z1.imag), xytext=(1, 0), arrowprops=dict(arrowstyle="->", color=RED, lw=2))
a_.set_aspect("equal"); a_.legend(fontsize=7, loc="lower left"); a_.set_xlim(-2.3, 2.3); a_.set_ylim(-2.3, 2.3)
a_.set_title("A. x'' = −x as one turning rate iω, k = 0.35\nthe explicit step runs off along the tangent")
a_ = ax[1]
lam = np.linspace(-3, 3, 400)
a_.plot(lam, (1 + 0.5 * lam) * (1 - 0.5 * lam), color=RED, label="explicit: m(λ)·m(−λ) = 1 − k²λ²")
a_.plot(lam, np.ones_like(lam), color=GREEN, lw=2, label="half each way: m(λ)·m(−λ) = 1")
a_.set_xlabel("rate λ (k = 1)"); a_.set_ylim(-1.5, 1.6)
a_.set_title("B. Step forward, then the same step with time reversed:\nonly the symmetric step comes back to where it began")
a_.legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/4-oscillator-three-steps.png", dpi=140); plt.close(fig)

# ---------- Fig 5: the heat equation: stability is staying off the wall ----------
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
N = 32; h = 2 * np.pi / N
q = np.arange(0, N // 2 + 1)
lamq = -(4 / h ** 2) * np.sin(q * h / 2) ** 2
a_ = ax[0]
for frac, c in ((0.15, GREEN), (0.25, ORANGE), (0.5, BLUE), (0.6, RED)):
    kk = frac * h ** 2
    a_.plot(q, 1 + kk * lamq, "o-", ms=3, color=c, label=f"explicit, k = {frac} h²")
a_.plot(q, [symmetric(l, 0.6 * h ** 2) for l in lamq], "s--", ms=3, color=GREY, label="symmetric, k = 0.6 h²")
a_.axhline(0, color="k", lw=2); a_.text(0.5, 0.05, "the wall m = 0: the step erases the mode", fontsize=8)
a_.axhline(-1, color="k", ls=":"); a_.text(0.5, -0.95, "the mirror m = −1", fontsize=8)
a_.set_xlabel("mode q (wiggles around the ring)"); a_.set_ylabel("lift m of one step")
a_.set_title("A. u_t = u_xx: each mode decays at its own rate;\nk = h²/4 puts the top mode on the wall, past h²/2 it blows up")
a_.legend(fontsize=7, loc="lower left")
a_ = ax[1]
z = np.linspace(-4, 1, 400)
a_.fill_between(z, -1, 1, where=np.abs(1 + z) <= 1, color=BLUE, alpha=.15)
a_.plot(z, 1 + z, color=RED, label="explicit lift 1 + kλ")
a_.plot(z, (1 + z / 2) / (1 - z / 2), color=GREEN, label="symmetric lift (1 + kλ/2)/(1 − kλ/2)")
a_.axhline(0, color="k", lw=2); a_.axvline(-1, color="k", ls=":")
a_.set_ylim(-3.2, 1.6); a_.set_xlabel("kλ (step × decay rate)")
a_.set_title("B. The explicit step is stable on a disc centred on the wall (kλ = −1);\nthe symmetric step never leaves (−1, 1)")
a_.legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/5-heat-stability-is-the-wall.png", dpi=140); plt.close(fig)

# ---------- Fig 6: Kovalevskaya: k -> 0 in space breaks the time jet ----------
fig, ax = plt.subplots(figsize=(6, 4))
J = 14
j = np.arange(1, J + 1)
ax.semilogy(j, [math.factorial(2 * x) / math.factorial(x) for x in j], "o-", color=RED, label="no space step (k = 0): (2j)!/j!")
for h_, c in ((0.5, BLUE), (0.25, GREEN)):
    ax.semilogy(j, [(4 / h_ ** 2) ** x / math.factorial(x) for x in j], "o-", color=c, label=f"space step h = {h_}: ≤ (4/h²)^j / j!")
ax.set_xlabel("rung j of the time jet"); ax.set_ylabel("size of the j-th Taylor coefficient")
ax.set_title("Heat with u₀ = 1/(1 + x²): the time jet diverges at k = 0\nbut converges for any finite space step")
ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/6-heat-needs-a-finite-step.png", dpi=140); plt.close(fig)

# ---------- Fig 7: contest scoreboard and the Gaussian's polar move ----------
fig, ax = plt.subplots(1, 2, figsize=(12, 4.6), gridspec_kw={"width_ratios": [1.15, 1]})
rows = [("#4  polynomial", "uniform, exact", GREEN), ("#11 sin²x cos²x", "uniform, 1e-12", GREEN),
        ("#3 #13 #17 #18 #19 check answer", "uniform check", GREEN), ("Gaussian, the number", "uniform, 1e-12", GREEN),
        ("#5  √(12 − 3x²)", "uniform but slow (1e-4)", ORANGE), ("#2  e^|x|", "split at the kink first", ORANGE),
        ("#14 (x − ⌊x⌋)²", "split at every jump", ORANGE), ("#9  log x from 0", "stuck at the wall; x = e^(−u)", RED),
        ("#12 sin(π√x)/√x from 0", "stuck at the wall; x = u²", RED), ("Gaussian, why √π", "needs the polar move", RED)]
a_ = ax[0]
for i, (p, v, c) in enumerate(rows):
    y = len(rows) - i
    a_.add_patch(Rectangle((0, y - .4), 1, .8, color=c, alpha=.3))
    a_.text(.02, y, p, va="center", fontsize=9); a_.text(.55, y, v, va="center", fontsize=9)
a_.set_xlim(0, 1); a_.set_ylim(.4, len(rows) + .6); a_.axis("off")
a_.set_title("A. MIT Integration Bee 2013 (qualifying) through the jets\ngreen: one move; orange: a human split; red: a human change of view")
a_ = ax[1]
X, Y = np.meshgrid(np.linspace(-2.5, 2.5, 300), np.linspace(-2.5, 2.5, 300))
a_.contourf(X, Y, np.exp(-(X ** 2 + Y ** 2)), levels=12, cmap="Blues")
for r in (0.5, 1.0, 1.5, 2.0):
    a_.add_patch(plt.Circle((0, 0), r, fill=False, color=ORANGE, lw=1))
for ang in np.linspace(0, 2 * np.pi, 12, endpoint=False):
    a_.plot([0, 2.4 * np.cos(ang)], [0, 2.4 * np.sin(ang)], color=ORANGE, lw=.6)
a_.set_aspect("equal"); a_.set_xticks([]); a_.set_yticks([])
a_.set_title("B. e^(−x²)·e^(−y²) = e^(−r²): squares → rings.\nEach ring has area 2πr·dr, and ∫ e^(−r²) r dr = 1/2, so I² = π")
fig.tight_layout(); fig.savefig("figures/7-contest-and-gaussian.png", dpi=140); plt.close(fig)

# ---------- Fig 8: related rates, the cone filling ----------
fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
a_ = ax[0]
a_.plot([-2, 0, 2], [4, 0, 4], color="k")
for hh, c in ((1, GREY), (2, GREY), (3, BLUE)):
    a_.fill_between([-hh / 2, hh / 2], [hh, hh], [0, 0], color=c, alpha=0)
    a_.plot([-hh / 2, hh / 2], [hh, hh], color=c, lw=2 if hh == 3 else 1)
a_.fill([-1.5, 0, 1.5], [3, 0, 3], color=BLUE, alpha=.2)
a_.annotate("surface: a plane slicing the cone,\nradius h/2, area π h²/4", xy=(1.5, 3), xytext=(0.3, 3.6), fontsize=8,
            arrowprops=dict(arrowstyle="->"))
a_.text(-1.95, 1.0, "inflow Q = 2 m³/min\nh′ = Q / area", fontsize=9)
a_.set_aspect("equal"); a_.axis("off"); a_.set_title("A. A cone-shaped tank filling (radius 2 m, height 4 m)\nthe rate is the inflow spread over the slice")
a_ = ax[1]
tt = np.linspace(0.001, 8 * np.pi / 3, 300)
a_.plot(tt, (24 * tt / np.pi) ** (1 / 3), color=GREY, lw=4, alpha=.35, label="exact h = (24t/π)^(1/3)")
t3 = np.pi * 27 / 24
hj = solve(lambda t, h: 2 / (np.pi * h * h / 4), 3.0, 4, 0)
loc = np.linspace(t3 - 2.5, t3 + 2.5, 100)
a_.plot(loc, [hj.at(x - t3) for x in loc], color=BLUE, label="the jet at depth 3 m (4 rungs)")
a_.plot([t3], [3], "o", color=BLUE)
a_.text(t3 + 0.2, 2.6, f"rate 8/(9π) = {8 / (9 * np.pi):.3f} m/min", fontsize=8)
a_.axvline(8 * np.pi / 3, color=GREEN, ls=":"); a_.text(8 * np.pi / 3 - 2.4, 0.4, "full at 8π/3 min", color=GREEN, fontsize=8)
a_.set_xlabel("t (min)"); a_.set_ylabel("depth h (m)"); a_.set_ylim(0, 4.3); a_.legend(fontsize=8, loc="lower right")
a_.set_title("B. One solve gives the rate and its slowing at once;\nat t = 0 the slice has no area: the wall")
fig.tight_layout(); fig.savefig("figures/8-cone-related-rates.png", dpi=140); plt.close(fig)

# ---------- Fig 9: the three simplest PDEs ----------
fig, ax = plt.subplots(1, 3, figsize=(14, 3.8))
M = 50
shape = np.array([max(0, 5 - abs(i - 10)) for i in range(M)], float)
a_ = ax[0]
for steps, c in ((0, GREY), (10, BLUE), (20, BLUE)):
    a_.plot(np.roll(shape, steps), color=c, lw=2 if steps else 3, alpha=1 if steps else .5)
u = shape.copy()
for _ in range(40):
    u = u - 0.5 * (u - np.roll(u, 1))
a_.plot(u, color=ORANGE, label="half the step: smears")
a_.set_title("A. Transport u_t + c·u_x = 0: a tent slides along.\nAt step = cell / c it is exact; at half that, it smears")
a_.legend(fontsize=8); a_.set_xlabel("cell")
a_ = ax[1]
Nh, L = 128, 20.0; hx = L / Nh; x = (np.arange(Nh) - Nh / 2) * hx
qm = 2 * np.pi * np.fft.fftfreq(Nh, d=hx); lam_q = -(4 / hx ** 2) * np.sin(qm * hx / 2) ** 2
kt = 0.01; mlift = (1 + kt * lam_q / 2) / (1 - kt * lam_q / 2)
u0 = np.exp(-x ** 2 / 2) / np.sqrt(2 * np.pi)
for T, c in ((0, RED), (0.5, ORANGE), (1.5, GREEN), (4, BLUE)):
    uT = np.real(np.fft.ifft(np.fft.fft(u0) * mlift ** round(T / kt)))
    a_.plot(x, uT, color=c, lw=2, label=f"t = {T}")
    a_.plot(x, np.exp(-x ** 2 / (4 * (0.5 + T))) / np.sqrt(4 * np.pi * (0.5 + T)), "k:", lw=1)
a_.set_xlim(-8, 8); a_.legend(fontsize=8)
a_.set_title("B. Heat u_t = u_xx: a hot spot spreads.\nEach wiggle decays by its step's lift; dotted: the heat kernel")
a_ = ax[2]
Ms = 40
pl = np.array([i / 10 if i <= 10 else (Ms - i) / 30 for i in range(Ms + 1)])
ext = lambda i: pl[i % (2 * Ms)] if i % (2 * Ms) <= Ms else -pl[2 * Ms - i % (2 * Ms)]
prev = pl.copy(); now = np.array([(ext(i - 1) + ext(i + 1)) / 2 for i in range(Ms + 1)]); now[0] = now[-1] = 0
snaps = {0: pl.copy()}
for n in range(2, 41):
    nxt = np.zeros(Ms + 1); nxt[1:-1] = now[2:] + now[:-2] - prev[1:-1]
    prev, now = now, nxt
    if n in (10, 25, 40):
        snaps[n] = now.copy()
for (n, v), c in zip(snaps.items(), (GREY, BLUE, ORANGE, GREEN)):
    a_.plot(v, "o-", ms=2, color=c, label=f"step {n}")
a_.axhline(0, color="k", lw=.5); a_.legend(fontsize=8); a_.set_xlabel("cell")
a_.set_title("C. Wave u_tt = c²u_xx: a plucked string.\nAt the write speed the steps are d'Alembert exactly")
fig.tight_layout(); fig.savefig("figures/9-three-simplest-pdes.png", dpi=140); plt.close(fig)
print("wrote 9 figures")
