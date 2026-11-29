"""DRAFT picture for record-arrow/ (Nov 28, 2026)."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open("results.json"))
rng = np.random.default_rng(3)
fig, ax = plt.subplots(1, 3, figsize=(15, 4.8))
# A: overlap from a blank moment, both directions
w = rng.uniform(0.5, 1.5, 40)*np.sqrt(2/40)
t = np.linspace(-6, 6, 601); g = np.prod(np.cos(np.outer(t, w)), axis=1)
ax[0].plot(t, g, color="#1565c0", lw=2.5)
ax[0].axhline(0, color="k", lw=0.8); ax[0].axvline(0, color="grey", ls=":")
ax[0].text(0.15, 1.02, "blank moment\n(no records)", fontsize=9)
ax[0].annotate("", (-4, 0.15), (-0.8, 0.15), arrowprops=dict(arrowstyle="->", color="#c2185b", lw=2))
ax[0].annotate("", (4, 0.15), (0.8, 0.15), arrowprops=dict(arrowstyle="->", color="#c2185b", lw=2))
ax[0].text(-5.8, 0.22, "records form\ntoward the past", fontsize=9, color="#c2185b")
ax[0].text(2.6, 0.22, "records form\ntoward the future", fontsize=9, color="#c2185b")
ax[0].text(-5.8, -0.1, "overlap 0 = -1/k", fontsize=9)
ax[0].set_ylim(-0.2, 1.2); ax[0].set_xlabel("time"); ax[0].set_ylabel("record overlap g")
ax[0].set_title("A. From a blank start, records point away\nfrom it in both directions (R2)")
# B: sticking and echo vs size of the surroundings
st = R["R3"]["stick"]; ec = R["R4"]["echo"]
ax[1].semilogx([int(n) for n in st], list(st.values()), "o-", color="#2e7d32", lw=2, label="share of time the record stays at -1/k (R3)")
ax[1].semilogx([int(n) for n in ec], list(ec.values()), "s-", color="#ef6c00", lw=2, label="echo after a 5%-off reversal (R4)")
ax[1].set_xlabel("number of spins holding the record"); ax[1].set_ylabel("share / overlap")
ax[1].set_ylim(-0.05, 1.08); ax[1].legend(fontsize=8, loc="center left")
ax[1].set_title("B. Big surroundings make records stick\nand make undoing them fail (R3, R4)")
# C: photon record odds both sides, bounded-below bath
Nm = 200; wk = np.linspace(0.5, 1.5, Nm); gk = 0.02
H = np.diag(np.r_[1.0, wk]); H[0, 1:] = gk; H[1:, 0] = gk
ev, V = np.linalg.eigh(H)
ts = np.linspace(-40, 40, 401)
P = np.array([1 - abs((V[0]**2*np.exp(-1j*ev*s)).sum())**2 for s in ts])
ax[2].plot(ts, P, color="#6a1b9a", lw=2.5)
ax[2].axvline(0, color="grey", ls=":")
ax[2].set_xlabel("time"); ax[2].set_ylabel("odds a photon record exists")
ax[2].set_title("C. Field in its lowest state (energy bounded below):\nthe atom's record still forms both ways (R6)")
fig.suptitle("DRAFT · Records don't pick time's direction by themselves: they point away from a blank moment. Big surroundings make them stick.",
             fontsize=11)
fig.tight_layout(); fig.savefig("figures/ra1_record_arrow.png", dpi=130)
