"""DRAFT figures for the Kerr-lines round."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open("results.json"))
GREEN, MAG, BLUE, RED, GRAY = "#2e9e4f", "#c2189b", "#1f6fb4", "#c8343a", "#888888"
def kerr(j):
    rp = 1 + np.sqrt(1 - j**2); return np.sqrt(1 - j**2)/(2*rp)/(2*np.pi), j/(2*rp)
main = lambda j: 1.5251 - 1.1568*(1 - j)**0.1292

js = np.linspace(0, 0.99, 300); T, Om = kerr(js)
fig, ax = plt.subplots(figsize=(9, 5))
ax.plot(js, 2*Om, color=GRAY, ls="--", label="edge: 2 × spin rate of the horizon")
for n in range(1, 6):
    ax.plot(js, n*T*np.log(3) + 2*Om, color=MAG, lw=1.2, label="lines if D = 3 (m = 2, n = 1…5)" if n == 1 else None)
    ax.plot(js, n*T*np.log(2) + 2*Om, color=GREEN, lw=1, alpha=0.7, label="lines if D = 2" if n == 1 else None)
ax.plot(js, main(js), color=BLUE, lw=3, label="main ringing tone (l = m = 2), what LIGO measures")
ax.axvline(0.68, color=RED, ls=":", label="GW150914's remnant, spin 0.68")
ax.set_xlabel("black-hole spin  a/M"); ax.set_ylabel("frequency × mass  (ωM)")
ax.legend(fontsize=8, loc="upper left")
ax.set_title("kl1. Spinning black holes: the count's lines ride up with spin and squeeze together (K1, K2).\n"
             "Near full spin they crowd onto the main tone, so fast spinners hide the count", fontsize=10)
plt.tight_layout(); plt.savefig("figures/kl1_lines_vs_spin.png", dpi=150); plt.close()

fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.4))
d = R["D_needed"]; axs[0].semilogy(d["j"], d["D"], color=BLUE, lw=2, label="count that puts line 1 on the main tone")
for D, c in [(2, GREEN), (3, MAG), (4, "#e08a1e"), (6, RED)]:
    axs[0].axhline(D, color=c, ls=":", lw=1); x = R["cross_spin"][str(D)]
    axs[0].plot(x, D, "o", color=c, label=f"D = {D} meets it at spin ≈ {x:.2f}")
axs[0].set_xlabel("spin a/M"); axs[0].set_ylabel("count D"); axs[0].legend(fontsize=8)
axs[0].set_title("a. No single count sits on the main tone for every spin:\neach count meets it at one spin only (K5). Fit less reliable above spin 0.95", fontsize=10)
f0 = R["GW150914_main_Hz"]
axs[1].axvspan(f0 - 8, f0 + 8, color=BLUE, alpha=0.3, label=f"main tone ≈ {f0:.0f} Hz (band ±8 Hz, illustrative)")
for D, c, h in [(2, GREEN, 0.8), (3, MAG, 0.6)]:
    axs[1].vlines(R["GW150914_lines_Hz_m2"][str(D)], 0, h, color=c, lw=2, label=f"lines if D = {D}")
axs[1].set_xlim(170, 290); axs[1].set_ylim(0, 1.25); axs[1].set_yticks([]); axs[1].set_xlabel("frequency (Hz)"); axs[1].legend(fontsize=8)
axs[1].set_title("b. GW150914's remnant: the lines would sit 11–17 Hz apart,\nright around the measured tone (K3, K4)", fontsize=10)
fig.suptitle("kl2. Where a fixed count would land for real black holes", y=1.03)
plt.tight_layout(); plt.savefig("figures/kl2_real_holes.png", dpi=150, bbox_inches="tight"); plt.close()
