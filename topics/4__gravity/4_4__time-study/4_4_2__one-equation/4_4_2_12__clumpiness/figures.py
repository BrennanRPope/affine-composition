"""DRAFT. cl1: could clumping drive the rolling dial? Run after checks.py: python3 -I figures.py"""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
d = np.load(os.path.join(HERE, "curves.npz")); z = d["z"]
def norm(y): return (y - y[-1]) / (y[0] - y[-1])
fig, (A, B) = plt.subplots(1, 2, figsize=(15, 5.8))
fig.suptitle("DRAFT · cl1. Clumping and the rolling dial: the timing lines up with clusters, but the energy is 100,000x short", fontsize=13)
A.plot(z, norm(-d["rho_0"]), color="#1f77b4", lw=3, label="rolling dial's energy given up (slope 0.55, with CMB)")
A.plot(z, norm(-d["rho_1"]), color="#1f77b4", lw=1.5, ls="--", label="same, slope 0.818")
A.plot(z, norm(d["fc_1"]), color="#c0392b", lw=2.5, label="matter in clusters (>1e14 suns)")
A.plot(z, norm(d["fc_0"]), color="#e3a44a", lw=2.5, label="matter in galaxies (>1e12 suns)")
A.axhline(0.5, color="gray", lw=0.7, ls=":")
A.text(2.0, 0.52, "half done", ha="center", fontsize=9, color="gray")
A.set_xlim(3, 0); A.set_xlabel("redshift z (time runs left to right →)"); A.set_ylabel("share of the change since z = 3 that has happened")
A.set_title("A. Timing: the dial lets go when clusters form, not when galaxies do")
A.legend(loc="upper left", fontsize=9)
R = json.load(open(os.path.join(HERE, "results.json")))
kin = float(d["kin"][0])
info = [v["info"] for k, v in R.items() if k.startswith("S2")][0]
full = float(info.split("clumping energy ")[1].split(";")[0]) * kin
change = float(info.split("clumping energy ")[2]) * kin
vals = [kin, change, full]
labs = ["energy of motion in\neverything that clumped", "energy the dial has\ngiven up since z = 3", "all of dark\nenergy today"]
cols = ["#c0392b", "#1f77b4", "#555"]
B.bar(range(3), vals, color=cols, width=0.6); B.set_yscale("log")
for i, v in enumerate(vals): B.text(i, v * 1.6, (f"{v:.1e}".replace("e-0", " x 10^-").replace("e+0", " x 10^")), ha="center", fontsize=11, fontweight="bold")
B.set_xticks(range(3)); B.set_xticklabels(labs, fontsize=10)
B.set_ylabel("energy, as a share of matter's rest energy"); B.set_ylim(3e-7, 30)
B.text(0.5, 3e-4, "gap: about 100,000x", ha="center", fontsize=11, bbox=dict(fc="white", ec="gray"))
B.set_title("B. Size: clumping can't pay for the dial by energy")
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(HERE, "figures", "cl1_clumpiness.png"), dpi=110); print("saved")
