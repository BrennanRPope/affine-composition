"""DRAFT. he1: the helix-and-entropy pick. Run after checks.py: python3 -I figures.py"""
import os, json, math
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "results.json")))
sb = {float(k): v for k, v in R["sn_bao_profile"].items()}
pr = {float(k): v for k, v in json.load(open(os.path.join(HERE, "slope_profile.json"))).items()}
fig, (A, B) = plt.subplots(1, 2, figsize=(15, 5.8))
fig.suptitle("DRAFT · he1. The law's helix rescaling and the entropy-style floor pick the same slope, √(2/3) = 0.816. The data allow it but don't favour it", fontsize=12.5)
pick = math.sqrt(2 / 3)
A.axvspan(0, pick, color="#eeeeee"); A.text(0.03, 11.2, "below the floor:\nthe censorship rule forbids these\n(a plain constant included)", fontsize=9, color="#555")
k1 = sorted(sb); A.plot(k1, [sb[k] - min(sb.values()) for k in k1], "o-", color="#e3a44a", lw=2.5, label="supernovae + BAO")
k2 = sorted(pr); A.plot(k2, [pr[k] - min(pr.values()) for k in k2], "o-", color="#c0392b", lw=2.5, label="supernovae + BAO + CMB")
A.axvline(pick, color="#1f77b4", lw=2.5); A.text(pick + 0.02, 12.6, "law's pick\n√(2/3) = 0.816", color="#1f77b4", fontsize=10)
A.axhline(1, color="gray", ls=":", lw=0.8); A.axhline(4, color="gray", ls=":", lw=0.8)
A.text(1.18, 1.3, "1σ", color="gray", fontsize=9, ha="right"); A.text(1.18, 4.3, "2σ", color="gray", fontsize=9, ha="right")
A.set_xlim(0, 1.2); A.set_ylim(0, 14); A.set_xlabel("dial slope λ (0 = cosmological constant)"); A.set_ylabel("chi-squared worse than each data set's best")
A.set_title("A. Where the pick sits: on the best fit without the CMB, 1.5σ off with it"); A.legend(loc="center right")
B.plot([-1], [0], "s", color="#333", ms=10, label="cosmological constant")
B.plot([-0.897], [-0.149], "D", color="#1f77b4", ms=10, label="law's pick (slope 0.816)")
B.plot([-0.956], [-0.066], "o", color="#c0392b", ms=8, label="data's best with CMB (slope ~0.55)")
for (sw, sa, ls) in [(0.03, 0.2, "--"), (0.02, 0.07, ":")]:
    B.add_patch(Ellipse((-0.897, -0.149), 2 * sw, 2 * sa, fill=False, ec="#1f77b4", ls=ls, lw=1.8))
B.text(-1.055, 0.13, "Euclid-class 1σ around the pick\n(dashed: alone; dotted: with CMB)", color="#1f77b4", fontsize=9)
B.axhline(0, color="#ccc", lw=0.8); B.axvline(-1, color="#ccc", lw=0.8)
B.set_xlim(-1.06, -0.8); B.set_ylim(-0.45, 0.2); B.set_xlabel("w0 (dark energy today)"); B.set_ylabel("wa (how fast w changes)")
B.set_title("B. How it gets settled: w0 = −0.90 vs −1 is 3 to 5σ apart at Euclid precision"); B.legend(loc="lower left")
fig.tight_layout(rect=[0, 0, 1, 0.93]); fig.savefig(os.path.join(HERE, "figures", "he1_helix_entropy.png"), dpi=110); print("saved")
