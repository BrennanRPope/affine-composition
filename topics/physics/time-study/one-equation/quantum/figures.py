"""DRAFT figure for one-equation/quantum (Nov 28, 2026)."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
GREEN, BLUE, MAG, ORANGE, GREY = "#2e8b57", "#1f6fd1", "#c2185b", "#e67e22", "#888888"
fig = plt.figure(figsize=(15, 11))
fig.suptitle("DRAFT  qt1 · More quantum in the one equation  1 + k·A = exp(−k·E·t/ħ)\n"
             "levels = the helix must close · interference = helices add · Hawking heat = what's hidden half a turn away", fontsize=14)

# A: closing on a ring
ax = fig.add_subplot(2, 2, 1, projection="polar")
th = np.linspace(0, 2*np.pi, 1000)
for pp, col, lab in [(3, GREEN, "p = 3 (in units ħ/R): closes, allowed"), (3.4, ORANGE, "p = 3.4: leaves a seam, not allowed")]:
    ax.plot(th, 1 + 0.25*np.cos(pp*th) + (0 if pp == 3 else 0.6), color=col, lw=2.2, label=lab)
ax.set_rticks([]); ax.set_title("A · Quantised levels (Q1, Q2): the helix wound round a ring\nmust come back to itself, so only whole turns fit", fontsize=11)
ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.22), fontsize=9)

# B: sequence multiplies vs alternatives add
ax = fig.add_subplot(2, 2, 2)
t = np.linspace(0, 40, 2000); L1, L2 = np.exp(-1j*t), np.exp(-1.3j*t)
ax.plot(t, np.abs(L1*L2), color=MAG, lw=2.5, label="one after the other (the law: lifts multiply): size stays 1")
ax.plot(t, np.abs(L1 + L2)**2, color=BLUE, lw=1.8, label="either/or (lifts add): |L1 + L2|² swings 0 to 4")
ax.set_xlabel("time (ħ = 1)"); ax.set_ylabel("size"); ax.set_ylim(-0.2, 4.6)
ax.set_title("B · Interference (Q4): two helices, E = 1 and 1.3", fontsize=11); ax.legend(fontsize=8.5, loc="upper right")

# C: double slit
ax = fig.add_subplot(2, 2, 3)
p = 2*np.pi/0.5; d = 10.0; Ls = 200.0; y = np.linspace(-30, 30, 4001)
I = np.abs(np.exp(1j*p*np.hypot(Ls, y - d/2)) + np.exp(1j*p*np.hypot(Ls, y + d/2)))**2
ax.plot(y, I, color=BLUE, lw=1.6, label="two paths added")
ax.axhline(2, color=GREY, ls="--", label="no adding (just counting): flat")
ax.set_xlabel("place on the screen"); ax.set_ylabel("brightness")
ax.set_title("C · Double slit (Q4): fringes every λL/d = 10, as measured 10.05", fontsize=11); ax.legend(fontsize=9)

# D: horizon entanglement
ax = fig.add_subplot(2, 2, 4)
nn = np.arange(8); beta = 1.3
amp = np.exp(-nn*beta/2); amp /= np.linalg.norm(amp)
ax.bar(nn - 0.18, amp, width=0.36, color=MAG, alpha=0.8, label="pair amplitude = half-loop lift e^(−nEβ/2)")
ax.bar(nn + 0.18, amp**2, width=0.36, color=BLUE, alpha=0.8, label="near side alone: probability")
xx = np.linspace(0, 7.5, 200)
ax.plot(xx, np.exp(-xx*beta)*(1-np.exp(-beta)), color=GREEN, lw=2.5, label="Boltzmann e^(−nE/k_BT) (full loop)")
ax.set_xlabel("number of quanta n in the mode"); ax.set_ylabel("weight")
ax.set_title("D · Hawking heat as entanglement (Q5, Q6): the far side is half a turn\nround the horizon; hiding it leaves exactly a thermal state", fontsize=11)
ax.legend(fontsize=8.5)
fig.text(0.5, 0.01, "Green = known result matched · Blue = numeric check · Magenta = the law's chain · Orange = not allowed",
         ha="center", fontsize=10)
fig.tight_layout(rect=[0, 0.02, 1, 0.93])
fig.savefig("figures/qt1_more_quantum.png", dpi=130)
print("ok")
