"""DRAFT. Picture for the sharpen round. Run: python3 figures.py"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from model import *

cols = {2: "#1f77b4", 3: "#2ca02c", 4: "#ff7f0e", 6: "#9467bd"}
fig, (a, b) = plt.subplots(1, 2, figsize=(14, 5.8))

chi = np.linspace(0.05, 0.95, 400)
for D in COUNTS:
    a.plot(chi, N_gr(chi, D), color=cols[D], lw=2.2, label=f"D = {D} states per step")
for n in range(0, 16):
    a.axhline(n, color="0.85", lw=0.8, zorder=0)
a.axvspan(0.47, 0.79, color="0.6", alpha=0.25, label="GW150914 spin today\n(ringdown only, 0.63 ± 0.16)")
a.axvline(0.63, color="0.4", lw=1, ls="--")
a.set_ylim(0, 15); a.set_xlim(0.05, 0.95)
a.set_xlabel("final spin of the black hole")
a.set_ylabel("where GR's main tone sits on the ladder\n(line spacings above the first m = 2 line)")
a.set_title("A. A count passes only where its curve sits on a whole number\n(grey lines) at the measured spin", fontsize=11)
a.legend(fontsize=9, loc="upper right")

X = np.logspace(0, 1.8, 60)
for D in COUNTS:
    s1, _ = sigma_N(1.0, D, n=60000)
    b.loglog(X, s1 / X, color=cols[D], lw=2.2, label=f"D = {D}: needs ×{s1/TOL:.0f}")
b.axhline(TOL, color="crimson", lw=1.5, ls="--")
b.text(1.05, TOL * 0.78, "clean enough to tell on-line from off-line (±0.125 spacing at 2σ)", color="crimson", fontsize=9)
b.axvline(1, color="0.3", lw=1)
b.text(1.06, 3.2, "GW150914\n(ringdown SNR ≈ 14)", fontsize=9)
b.axvline(100 / 14, color="teal", lw=1, ls=":")
b.text(100 / 14 * 1.04, 1.6, "ringdown SNR 100:\nEinstein Telescope /\nCosmic Explorer, yearly", fontsize=9, color="teal")
b.axvspan(120 / 14, 175 / 14, color="teal", alpha=0.15)
b.text(120 / 14 * 1.02, 0.03, "Cosmic Explorer,\nmedian of the\nloudest 100", fontsize=8, color="teal")
b.set_xlabel("how many times cleaner than GW150914 (errors shrink as 1/SNR, illustrative)")
b.set_ylabel("spread of the tone's place on the ladder (line spacings)")
b.set_title("B. How clean a ringdown has to be, for each count", fontsize=11)
b.legend(fontsize=9, loc="lower left")
b.set_ylim(0.02, 8)

fig.suptitle("DRAFT · sh1. Sharpening the black-hole line test: today's data span several lines; "
             "telling the counts apart needs a ringdown ~15–40× cleaner", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig("figures/sh1_sharpen_line_test.png", dpi=130)
print("saved")
