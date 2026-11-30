"""DRAFT. cd1: the coupled dial. Run after fits.py: python3 -I figures.py"""
import sys, os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import model as m
F = json.load(open(os.path.join(HERE, "fits.json")))["lam_free"]
B = sorted(float(k) for k in F); T = np.array([F[str(b)]["total"] for b in B]); T -= T.min(); L = [F[str(b)]["lam"] for b in B]
fig, (A, C) = plt.subplots(1, 2, figsize=(15, 5.8))
fig.suptitle("DRAFT · cd1. Letting the dial trade energy with dark matter: the data want no trading, and trading stops the roll", fontsize=13)
A.plot(B, T, "o-", color="#c0392b", lw=2.5, label="fit penalty (left axis)")
A.axhline(1, color="gray", ls=":", lw=0.8); A.axhline(4, color="gray", ls=":", lw=0.8)
A.text(0.148, 1.4, "1 sigma", ha="right", fontsize=9, color="gray"); A.text(0.148, 4.4, "2 sigma", ha="right", fontsize=9, color="gray")
A.set_ylim(0, 30); A.set_xlabel("coupling: how strongly dark matter trades energy with the dial")
A.set_ylabel("chi-squared worse than the best fit (SN + BAO + CMB)")
A2 = A.twinx(); A2.plot(B, L, "s--", color="#1f77b4", lw=2, label="best slope of the dial (right axis)")
A2.set_ylabel("best slope of the dial (0 = no roll)", color="#1f77b4"); A2.set_ylim(0, 0.7)
h1, l1 = A.get_legend_handles_labels(); h2, l2 = A2.get_legend_handles_labels(); A.legend(h1 + h2, l1 + l2, loc="upper left")
A.set_title("A. More trading fits worse, and the roll dies by coupling 0.03")
z = np.logspace(-2, np.log10(1100), 300); a = 1 / (1 + z)
Om, h, ob = 0.313, 0.674, 0.0225; Or = m.F.Omr(Om, Om * h * h); Ob = ob / h ** 2
for beta, lam, col, lab in [(0.0, 0.545, "#333", "no trading (rolling dial alone)"), (0.02, 0.284, "#1f77b4", "coupling 0.02 (allowed at 2 sigma)"), (0.1, 0.0, "#c0392b", "coupling 0.1 (ruled out)")]:
    E = m.make(Om, Ob, Or, lam, beta); mass = E.mass(a) / E.mass(np.array([1 / 1101]))[0]
    C.semilogx(z, 100 * (mass - 1), color=col, lw=2.5, label=lab)
C.invert_xaxis(); C.set_xlabel("redshift z (time runs left to right →)"); C.set_ylabel("change in a dark-matter particle's mass since the CMB (%)")
C.set_title("B. What trading would mean: dark matter slowly losing mass to the dial"); C.legend(loc="lower left")
fig.tight_layout(rect=[0, 0, 1, 0.94]); fig.savefig(os.path.join(HERE, "figures", "cd1_coupled_dial.png"), dpi=110); print("saved")
