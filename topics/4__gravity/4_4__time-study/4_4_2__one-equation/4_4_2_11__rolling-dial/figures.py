"""DRAFT. Picture for the rolling-dial round. Run checks.py first, then: python3 -I figures.py"""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
HERE = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(HERE, "results.json")))
cv = np.load(os.path.join(HERE, "curves.npz")); z = cv["z"]; wh = np.load(os.path.join(HERE, "hde_w.npy"))
P = r["predictions"]; H = r["hde"]["c1"]; C = r["cpl_best"]
fig, (A, B) = plt.subplots(1, 2, figsize=(14, 5.8))

A.axhline(-1, color="0.3", lw=1.8, label="cosmological constant (w = −1)")
A.fill_between(z, cv["low"], cv["high"], color="#1f77b4", alpha=0.25)
A.plot(z, cv["best"], color="#1f77b4", lw=2.4, label="rolling dial (law's exponential), slope range shaded")
A.plot(z, wh, color="#d62728", lw=2.4, label="dial set by the horizon's size (law's tie, c = 1)")
A.fill_between(z, -1.3, -1, color="0.85", zorder=0)
A.text(1.6, -1.12, "below −1: no single rolling\nfield can get here", fontsize=9, color="0.35")
A.set_xlim(0, 2.5); A.set_ylim(-1.25, -0.4)
A.set_xlabel("redshift z (looking back in time →)"); A.set_ylabel("dark energy's w (pressure / energy)")
A.set_title("A. How each way of rolling makes dark energy change", fontsize=11)
A.legend(fontsize=9, loc="upper left")

B.axvline(-1, color="0.8", lw=0.8); B.axhline(0, color="0.8", lw=0.8)
w0s = np.linspace(-1.2, -0.6, 50)
B.fill_between(w0s, -3, np.minimum(-1 - w0s, 1.2), where=w0s > -1, color="0.88", zorder=0)
B.text(-0.78, -1.05, "past w crossed −1\n(rules out a single\nrolling dial)", fontsize=8.5, color="0.35")
B.plot([-1], [0], "s", color="0.2", ms=9, label="cosmological constant")
xs = [P[k]["w0"] for k in ("low", "best", "high")]; ys = [P[k]["wa"] for k in ("low", "best", "high")]
B.plot(xs, ys, "-o", color="#1f77b4", lw=2.5, ms=6, label="rolling dial (slope range)")
B.plot([H["w0"]], [H["wa"]], "D", color="#d62728", ms=9, label="horizon-sized dial (c = 1)")
B.plot([C["w0"]], [C["wa"]], "*", color="k", ms=14, label="best free fit: supernovae + DESI BAO")
for (dw0, dwa, ls) in [(0.03, 0.2, "--"), (0.02, 0.07, ":")]:
    B.add_patch(Ellipse((P["best"]["w0"], P["best"]["wa"]), 2 * dw0, 2 * dwa, fill=False, ls=ls, color="#1f77b4", lw=1.5))
B.text(-0.86, -0.34, "Euclid-class 1σ sizes\n(dashed: alone; dotted: with CMB)", fontsize=8.5, color="#1f77b4")
B.set_xlim(-1.15, -0.65); B.set_ylim(-1.3, 0.7)
B.set_xlabel("w0 (dark energy today)"); B.set_ylabel("wa (how fast w changes)")
B.set_title("B. The two law-based rolls land on opposite sides of a cosmological constant", fontsize=11)
B.legend(fontsize=8.5, loc="upper left")
fig.suptitle("DRAFT · rd1. Letting the dial roll: the law's exponential bends w down into the past; the law's tie sized "
             "by the horizon bends it up", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(HERE, "figures", "rd1_rolling_dial.png"), dpi=130)
print("saved")
