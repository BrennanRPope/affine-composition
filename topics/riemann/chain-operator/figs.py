"""Figures for chain-operator."""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
S = json.load(open("scan.json")); R = json.load(open("roots.json"))
odd = [9.53369526, 12.17300832, 14.35859487]; even = [13.77975135]
fig, (A, B, C) = plt.subplots(1, 3, figsize=(16, 5.2), gridspec_kw={"width_ratios": [1.2, 1.2, 0.9]})

a = np.array(S["0.25"])
A.semilogy(a[:, 0], a[:, 1], color="#b5531a", lw=1.6, label="|det(1 − L)|")
A.semilogy(a[:, 0], a[:, 2], color="0.7", lw=1.0, label="|det(1 + L)|")
for g in S["gamma_half"]:
    if g < 16.5: A.axvline(g, color="#1f6fb5", ls=":", lw=1)
A.set_xlabel("Im s"); A.set_title("A. Along Re s = 1/4: the determinant dips to zero\n"
                                  "at ζ's zeros halved (dotted: γₙ/2; grid spacing limits dip depth)", fontsize=10)
A.legend(fontsize=8.5, frameon=False, loc="lower left")

b = np.array(S["0.5"])
B.semilogy(b[:, 0], b[:, 1], color="#b5531a", lw=1.6, label="|det(1 − L)| (even)")
B.semilogy(b[:, 0], b[:, 2], color="#2a8a4a", lw=1.4, label="|det(1 + L)| (odd)")
for r in odd: B.axvline(r, color="#2a8a4a", ls=":", lw=1)
for r in even: B.axvline(r, color="#b5531a", ls=":", lw=1)
B.set_xlabel("Im s"); B.set_title("B. Along Re s = 1/2: dips at the drum notes\n"
                                  "(Maass eigenvalues, dotted); shallow extra dips are\nshadows of the ζ zeros sitting 1/4 to the left", fontsize=10)
B.legend(fontsize=8.5, frameon=False, loc="lower left")

C.axvline(0.5, color="#2a8a4a", lw=1); C.axvline(0.25, color="#1f6fb5", lw=1)
C.plot([0.5] * 4, odd + even, "s", color="#2a8a4a", ms=7, label="drum notes: on Re s = 1/2\nbecause the Laplacian is self-adjoint")
C.plot([0.25] * len(R), [r["gamma"] / 2 for r in R], "o", color="#1f6fb5", ms=7,
       label="ζ zeros: on Re s = 1/4 only if RH;\nnothing in the operator forces it")
C.annotate("", xy=(0.36, 12.5), xytext=(0.25, 12.5), arrowprops=dict(arrowstyle="->", color="0.5"))
C.text(0.37, 12.2, "an off-line ζ zero\nwould sit here,\nand det would\nstill be fine", fontsize=8, color="0.4")
C.set_xlim(0.1, 0.65); C.set_ylim(0, 17); C.set_xlabel("Re s"); C.set_ylabel("Im s")
C.set_title("C. Two kinds of zeros, one determinant", fontsize=10)
C.legend(fontsize=7.8, frameon=False, loc="lower right")
fig.tight_layout(); fig.savefig("figures/figA_chain_operator.png", dpi=125)
print("ok")
