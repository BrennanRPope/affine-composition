"""DRAFT. cm1: the CMB test. Run: python3 -I figures.py (after fits.py, robust.py)."""
import sys, os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import fits as f
F = json.load(open(os.path.join(HERE, "fits.json")))
fig, (A, B) = plt.subplots(1, 2, figsize=(15, 5.8))
fig.suptitle("DRAFT · cm1. The CMB test: the horizon-sized dial fails; the rolling dial survives but its edge shrinks", fontsize=13)

names = [("lcdm", "cosmological\nconstant"), ("roll_free", "rolling dial\n(slope free: 0.55)"), ("roll_0818", "rolling dial\n(slope 0.818)"),
         ("hde_free", "horizon dial\n(c free: 0.69)"), ("hde_c1", "horizon dial\n(c = 1, the law's)")]
L = F["lcdm"]; parts = [("sn", "supernovae", "#7aa6c2"), ("bao", "DESI BAO", "#e3a44a"), ("cmb", "Planck CMB", "#c0392b")]
x = np.arange(len(names)); bottom = np.zeros(len(names))
for key, lab, col in parts:
    v = np.array([F[k][key] - L[key] for k, _ in names])
    pos = np.clip(v, 0, None); neg = np.clip(v, None, 0)
    A.bar(x, pos, bottom=bottom, color=col, label=lab, width=0.6)
    A.bar(x, neg, color=col, width=0.6)
    bottom += pos
for i, (k, _) in enumerate(names):
    t = F[k]["total"] - L["total"]
    A.text(i, max(bottom[i], 0) + 3, f"{t:+.1f}", ha="center", fontsize=11, fontweight="bold")
A.axhline(0, color="k", lw=0.8)
A.set_xticks(x); A.set_xticklabels([n for _, n in names], fontsize=9)
A.set_ylabel("chi-squared worse than a cosmological constant")
A.set_title("A. How much worse each model fits supernovae + BAO + CMB together")
A.legend(loc="upper left"); A.set_ylim(-8, 130)

z = np.logspace(-1, np.log10(1100), 400); a = 1 / (1 + z)
Om = 0.31; Or = f.Omr(Om, 0.14)
def share(E): e = E(a); return 1 - (Om * a ** -3 + Or * a ** -4) / e ** 2
B.loglog(z, share(f.E_lcdm(Om, Or)), color="#333", lw=2, label="cosmological constant")
B.loglog(z, share(f.E_roll(Om, Or, 0.818)), color="#1f77b4", lw=2, ls="--", label="rolling dial (slope 0.818)")
B.loglog(z, share(f.E_hde(Om, Or, 1.0)), color="#d62728", lw=2.5, label="horizon-sized dial (c = 1)")
B.axvline(1090, color="gray", lw=0.8); B.text(1000, 2e-1, "CMB\nreleased", ha="right", fontsize=9, color="gray")
B.annotate("about 15x more dark energy\nthan a cosmological constant at z = 10:\nthe horizon was smaller, so the dial was bigger",
           xy=(10, 0.026), xytext=(0.15, 3e-5), fontsize=9.5, color="#d62728", arrowprops=dict(arrowstyle="->", color="#d62728"))
B.set_xlabel("redshift z (looking back in time →)"); B.set_ylabel("dark energy's share of the universe")
B.set_title("B. Why it fails: too much dark energy in the past shortens the distance to the CMB")
B.set_ylim(1e-9, 1.2); B.legend(loc="lower left")
fig.tight_layout(rect=[0, 0, 1, 0.94])
os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
fig.savefig(os.path.join(HERE, "figures", "cm1_cmb_test.png"), dpi=110)
print("saved")
