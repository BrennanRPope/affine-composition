"""Labeled pictures for the vortex temperature test (figures 1-3), drawn with canvas.py (SVG + PNG, no plotting
library).  Reads results.json and snapshots.npz."""
import json, numpy as np
from canvas import Canvas, RED, BLUE, INK, GREY

R = json.load(open("results.json")); S = np.load("snapshots.npz")


# 1. Three snapshots
c = Canvas(1080, 560)
c.text(540, 30, "One crowd of 20 swirls (10 spin one way, 10 the other) at three settings of Onsager's temperature", 17, weight="bold")
panels = [("b120", "Positive temperature", "opposite spins pair up", "k·N = −120"),
          ("b0", "Infinite temperature: the middle", "complete randomness", "k = 0"),
          ("b-120", "Negative temperature", "same spins clump into two big swirls", "k·N = +120")]
for p, (key, t1, t2, t3) in enumerate(panels):
    cx, cy, rad = 180 + 360*p, 230, 140
    c.circle(cx, cy, rad, "#f6f6f2", GREY)
    for (x, y), sg in zip(S[key], S["s"]):
        c.circle(cx + rad*x, cy - rad*y, 7, RED if sg > 0 else BLUE)
    c.text(cx, cy + rad + 30, t1, 15, weight="bold"); c.text(cx, cy + rad + 50, t2, 14); c.text(cx, cy + rad + 72, "dial: " + t3, 14)
c.circle(400, 512, 7, RED); c.text(412, 517, "spin +1", 13, "start")
c.circle(500, 512, 7, BLUE); c.text(512, 517, "spin −1", 13, "start")
c.text(540, 545, "Dial = the scaling dial k with the lift set to the Boltzmann weight, so k = −β. Unit disk with a solid wall; last sample of each run.", 12, color=GREY)
c.save("figures/1-three-temperatures")

# 2. Order along the dial (x = k·N = −beta·N)
W, H, L, T, PW, PH = 900, 520, 90, 70, 760, 340
x = -np.array(R["betaN"]); same = np.array(R["same_spin_neighbour"]); dip = np.array(R["dipole"])
X = lambda v: L + (v + 130)/260*PW
Y = lambda v: T + PH - v/1.1*PH
c = Canvas(W, H)
c.text(W/2, 32, "Order along the dial: same-spin neighbours and the crowd's dipole", 17, weight="bold")
c.rect(L, T, PW, PH, stroke=GREY)
for v in (-120, -60, 0, 60, 120):
    c.line(X(v), T + PH, X(v), T + PH + 6); c.text(X(v), T + PH + 22, f"{v:+d}" if v else "0", 12)
for v in (0, 0.25, 0.5, 0.75, 1.0):
    c.line(L - 6, Y(v), L, Y(v)); c.text(L - 10, Y(v) + 4, f"{v:.2f}", 12, "end")
c.line(X(0), T, X(0), T + PH, dash=True)
c.line(L, Y(9/19), L + PW, Y(9/19), RED, dash=True); c.text(L + 8, Y(9/19) - 6, "pure chance: 9/19", 11, "start", RED)
for vals, col in ((same, RED), (dip/2, BLUE)):
    c.polyline([(X(a), Y(b)) for a, b in zip(x, vals)], col, 2.5)
    for a, b in zip(x, vals): c.circle(X(a), Y(b), 4, col)
c.line(L + 20, T + 18, L + 50, T + 18, RED, 3); c.text(L + 58, T + 22, "share whose nearest neighbour has the same spin", 12, "start")
c.line(L + 20, T + 38, L + 50, T + 38, BLUE, 3); c.text(L + 58, T + 42, "dipole, scaled so two clumps at the wall = 1", 12, "start")
c.text(X(0), T + PH + 44, "scaling dial k·N = −β·N   (k = 0 is infinite temperature: complete randomness)", 13)
c.text(X(-80), T + PH - 12, "positive temperature: pairs", 12, color=GREY); c.text(X(85), T + 70, "negative temperature: clumps", 12, color=GREY)
c.text(W/2, H - 18, "20 vortices in a disk, 300 samples per setting. The jump between k·N = +40 and +60 is the clumping Onsager predicted.", 12, color=GREY)
c.save("figures/2-order-along-the-dial")

# 3. Does the crowd's energy compose by the law?
A = R["across_clumped"]
plain = float(np.mean([r["err_plain_sum"] for r in R["nonadditivity"] if "err_root_rule" in r]))
rules = [("plain addition", plain), ("the law, one k", A["err_law"]), ("scale up, ×%.2f" % A["scale_c"], A["err_scale"]),
         ("add square roots", A["err_root_rule"])]
W, H, L, T, PW = 860, 470, 220, 80, 560
c = Canvas(W, H)
c.text(W/2, 32, "Joining two halves of a clumped crowd: which rule gives the energy?", 17, weight="bold")
c.text(W/2, 54, "error of each rule as a share of the joined energy (smaller is better), pooled over k·N = +60, +90, +120", 12, color=GREY)
mx = max(v for _, v in rules); best = min(v for _, v in rules)
for i, (lab, v) in enumerate(rules):
    y = T + 20 + i*70; w = v/mx*PW
    c.rect(L, y, w, 38, "#3a9a5a" if v == best else ("#d08a30" if "law" in lab else "#999999"))
    c.text(L - 12, y + 25, lab, 14, "end"); c.text(L + w + 8, y + 25, f"{100*v:.1f}%", 14, "start")
c.text(W/2, T + 340, "The law's cross term k·E_A·E_B is beaten by a plain scale factor: the energy of a long-range crowd grows", 12)
c.text(W/2, T + 358, "with its size squared, so joining halves multiplies it rather than adding a product term.", 12)
c.save("figures/3-energy-composition")
print("wrote 3 figures (svg + png)")
