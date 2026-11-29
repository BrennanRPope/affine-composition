"""DRAFT picture for decohere/ (Nov 28, 2026)."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open("results.json"))
fig, ax = plt.subplots(1, 3, figsize=(15, 4.8))
# A: two orders of two flips
g = np.linspace(0, 1, 101)
ax[0].plot(g, (1 - g)/2, color="#c2185b", lw=2.5)
for gg, p in R["D4"]["table"]: ax[0].plot(gg, p, "o", color="#c2185b")
ax[0].annotate("order recorded:\nodds of the two\norders just average", (0.02, 0.5), (0.25, 0.42), fontsize=9,
               arrowprops=dict(arrowstyle="->", color="grey"))
ax[0].annotate("no record of order:\nAB and BA cancel", (1, 0), (0.05, 0.04), fontsize=9, arrowprops=dict(arrowstyle="->", color="grey"))
ax[0].set_xlabel("overlap g of the two orders' records"); ax[0].set_ylabel("odds that both flips happened")
ax[0].set_title("A. Order-averaging cancels only while\nthe order is unrecorded (D4)")
# B: records composing by the law at k = -1 toward -1/k
n = np.arange(0, 41)
x = 0.08
A = 1 - (1 - x)**n
ax[1].plot(n, A, "o-", ms=3, color="#1565c0", label="weak records, x = 0.08 each")
Ap = A.copy(); Ap[15:] = 1
ax[1].plot(n, Ap, "s--", ms=3, color="#ef6c00", label="record 15 is perfect (x = 1)")
ax[1].axhline(1, color="k", lw=1); ax[1].text(0.5, 1.02, "-1/k = 1: full decoherence (lift 0)", fontsize=9)
ax[1].set_ylim(0, 1.12); ax[1].set_xlabel("number of records"); ax[1].set_ylabel("A = x1 o x2 o ...  (law at k = -1)")
ax[1].set_title("B. Records compose by the law and head for -1/k;\none perfect record lands on it and stays (D2, D3)")
ax[1].legend(loc="lower right", fontsize=8)
# C: interference share vs g, 256 histories
tab = np.array(R["D5"]["table"])
ax[2].plot(tab[:, 0], tab[:, 1], "o-", color="#2e7d32", lw=2)
ax[2].axhline(0, color="k", lw=0.8)
ax[2].set_xlabel("overlap g of each step's record"); ax[2].set_ylabel("interference share of the odds")
ax[2].set_title("C. 256 two-axis histories: interference fades\nas records sharpen, gone at g = 0 (D5)")
fig.suptitle("DRAFT · When do histories stop adding? When they leave records. The records' overlap composes by the law; full decoherence is -1/k",
             fontsize=11)
fig.tight_layout(); fig.savefig("figures/dc1_records.png", dpi=130)
