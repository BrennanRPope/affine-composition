"""Labeled pictures for the three mappings and the Bell mechanism (figures 4-7), drawn with canvas.py.
Reads mappings_results.json and bell_results.json."""
import json, numpy as np
from canvas import Canvas, RED, BLUE, INK, GREY

M = json.load(open("mappings_results.json")); Bj = json.load(open("bell_results.json"))
GREEN, ORANGE = "#3a9a5a", "#d08a30"


class Axes:
    def __init__(self, c, L, T, W, H, xr, yr, xt, yt, xlabel, ylabel, fmt="{:g}"):
        self.c, self.L, self.T, self.W, self.H, self.xr, self.yr = c, L, T, W, H, xr, yr
        c.rect(L, T, W, H, stroke=GREY)
        for v in xt:
            c.line(self.X(v), T + H, self.X(v), T + H + 5); c.text(self.X(v), T + H + 19, fmt.format(v), 12)
        for v in yt:
            c.line(L - 5, self.Y(v), L, self.Y(v)); c.text(L - 8, self.Y(v) + 4, fmt.format(v), 12, "end")
        c.text(L + W/2, T + H + 40, xlabel, 13); c.text(L, T - 10, ylabel, 13, "start")

    def X(self, v): return self.L + (v - self.xr[0])/(self.xr[1] - self.xr[0])*self.W
    def Y(self, v): return self.T + self.H - (v - self.yr[0])/(self.yr[1] - self.yr[0])*self.H
    def curve(self, xs, ys, col, w=2.5): self.c.polyline([(self.X(a), self.Y(b)) for a, b in zip(xs, ys)], col, w)
    def dots(self, xs, ys, col, r=4):
        for a, b in zip(xs, ys): self.c.circle(self.X(a), self.Y(b), r, col)
    def hline(self, y, col, label=None):
        self.c.line(self.L, self.Y(y), self.L + self.W, self.Y(y), col, dash=True)
        if label: self.c.text(self.L + self.W - 6, self.Y(y) - 6, label, 11, "end", col)


def legend(c, x, y, items):
    for i, (col, lab, kind) in enumerate(items):
        yy = y + 20*i
        if kind == "dot": c.circle(x + 15, yy, 4, col)
        else: c.line(x, yy, x + 30, yy, col, 3)
        c.text(x + 38, yy + 4, lab, 12, "start")


# 4. Mapping 1: two vortices composed by the law, run in the true wave equation
c = Canvas(820, 500)
c.text(410, 30, "Mapping 1: build two vortices by composing their waves with the law, then let the wave equation run", 15, weight="bold")
ds = [r["d"] for r in M["gp"]]; sp = [r["speed"] for r in M["gp"]]
ax = Axes(c, 90, 80, 680, 320, (3, 13), (0, 0.32), (4, 6, 8, 10, 12), (0, 0.1, 0.2, 0.3), "distance between the two cores (in healing lengths)", "speed of the pair")
xs = np.linspace(3.3, 13, 100); ax.curve(xs, 1/xs, BLUE); ax.dots(ds, sp, RED, 6)
legend(c, 470, 110, [(RED, "measured: cores followed as the wall points", "dot"), (BLUE, "point-vortex crowd (the lens): speed 1/d", "line")])
c.text(410, 470, "Within 5% once the cores are 6 healing lengths apart; 20% fast at 4, where the two cores overlap.", 12, color=GREY)
c.text(410, 488, "A core is where the element reaches the wall −1/k (lift 0), the law's absorbing element.", 12, color=GREY)
c.save("figures/4-mapping1-cores-at-the-wall")

# 5. Mapping 2: one k predicts "at least one of n"
c = Canvas(1000, 520)
c.text(500, 30, "Mapping 2: the law as the rule for \"at least one of n\" vortices in half the disk", 15, weight="bold")
ax = Axes(c, 80, 80, 400, 320, (0, 10), (0.45, 1.01), (0, 2, 4, 6, 8, 10), (0.5, 0.6, 0.7, 0.8, 0.9, 1.0), "n, how many same-spin vortices", "chance at least one is in the half")
U = {int(u["betaN"]): u for u in M["union"]}
for bn, col in ((0, GREY), (-25, ORANGE), (-120, RED)):
    u = U[bn]; n = np.arange(1, 11)
    ax.curve(n, np.array(u["law"])[1:], col, 2); ax.dots(n, np.array(u["actual"])[1:], col, 4)
c.text(330, 162, "random crowd: k = −1", 12, "start", GREY)
c.text(300, 210, "−β·N = +25: k = −1.04", 12, "start", ORANGE)
c.text(200, 385, "clumped: k = −1.99, the wall", 12, "start", RED)
legend(c, 200, 320, [(INK, "measured", "dot"), (INK, "the law, one k fitted from pairs", "line")])
ax2 = Axes(c, 590, 80, 360, 320, (-130, 130), (-2.1, -0.9), (-120, -60, 0, 60, 120), (-2.0, -1.5, -1.0), "temperature setting −β·N (negative temperature to the right)", "k fitted from pairs")
x = [-u["betaN"] for u in M["union"]]; kk = [u["k"] for u in M["union"]]
ax2.curve(x, kk, BLUE); ax2.dots(x, kk, BLUE); ax2.hline(-1, GREY, "independent chances: −1"); ax2.hline(-2, RED); c.text(ax2.X(-125), ax2.Y(-1.93), "every same spin together: −2 (wall)", 11, "start", RED)
c.text(500, 470, "One k per setting predicts n = 3 to 10 within 3.4%, except at the clumping point itself (11%), where the crowd", 12, color=GREY)
c.text(500, 488, "flips between two states. k runs from −1 (randomness) to −2 (order), where the element sits at the wall.", 12, color=GREY)
c.save("figures/5-mapping2-one-k-for-at-least-one")

# 6. Mapping 3: deterministic motion vs random sampling
c = Canvas(820, 500)
c.text(410, 30, "Mapping 3, the hidden rotation: no dice, only each vortex circling the others", 15, weight="bold")
D = M["det"]; xv = [-d["betaN"] for d in D]
ax = Axes(c, 90, 80, 680, 320, (-10, 70), (-2.1, -0.9), (0, 25, 40, 60), (-2.0, -1.5, -1.0), "Onsager's temperature setting, −β·N (negative temperature to the right)", "k fitted from pairs")
ax.dots(xv, [d["k_sampling"] for d in D], BLUE, 7); ax.dots(xv, [d["k_det"] for d in D], RED, 4)
legend(c, 120, 300, [(BLUE, "random sampling (dice)", "dot"), (RED, "deterministic motion, time averages", "dot")])
c.text(410, 470, "Crowds started from samples and moved only by their own flow give the same k, so the randomness can be carried", 12, color=GREY)
c.text(410, 488, "by deterministic rotation. Every vortex feels every other at once: the rotation is shared, not local.", 12, color=GREY)
c.save("figures/6-mapping3-deterministic-rotation")

# 7. Bell at the heart
c = Canvas(1000, 520)
c.text(500, 30, "Bell at the heart: the cosine comes from composing the two half-turns of one shared rotation", 15, weight="bold")
ax = Axes(c, 80, 80, 400, 320, (-np.pi, np.pi), (-1.05, 1.05), (-3, -2, -1, 0, 1, 2, 3), (-1, -0.5, 0, 0.5, 1), "angle between the two settings (radians)", "correlation")
d = np.linspace(-np.pi, np.pi, 200); ax.curve(d, -np.cos(d), BLUE); ax.curve(Bj["local_curve_d"], Bj["local_curve_E"], ORANGE, 2)
legend(c, 170, 100, [(BLUE, "shared rotation, composed: −cos", "line"), (ORANGE, "each side alone (local)", "line")])
ax2 = Axes(c, 590, 80, 360, 320, (0, 1.6), (0, 3.0), (0, 0.4, 0.8, 1.2, 1.6), (0, 1, 2, 2.83), "churn on the shared phase (radians)", "CHSH value")
ax2.curve(Bj["churn_sigma"], Bj["churn_chsh_predicted"], BLUE); ax2.dots(Bj["churn_sigma"], Bj["churn_chsh_sampled"], RED, 3)
ax2.hline(2 * np.sqrt(2), GREEN, "2√2, Tsirelson"); ax2.hline(2, ORANGE, "2, any local mechanism")
c.line(ax2.X(0.8326), ax2.Y(0), ax2.X(0.8326), ax2.Y(2), GREY, dash=True); c.text(ax2.X(0.8326) + 5, ax2.Y(0.3), "√(ln 2)", 11, "start", GREY)
c.text(500, 470, "Sampled outcomes: 2.830 with the shared rotation, 2.000 with each side alone. Bob's rate stays 1/2 whatever Alice picks:", 12, color=GREY)
c.text(500, 488, "no signal. Churn shrinks the averaged lift by e^(−churn²/2), and Bell's violation is gone past churn = √(ln 2) ≈ 0.83.", 12, color=GREY)
c.save("figures/7-bell-at-the-heart")
print("wrote figures 4-7")
