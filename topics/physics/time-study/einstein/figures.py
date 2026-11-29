"""DRAFT figures for the Einstein-equation round. Reads results.json."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open("results.json"))
col = {"gives": "#2e9e4f", "partly": "#e08a1e", "no": "#c8343a"}

# jc1 scorecard
sc = R["scorecard"]
fig, ax = plt.subplots(figsize=(9, 4.6))
for i, (item, verdict, chk) in enumerate(sc[::-1]):
    c = col[verdict.split()[0]]
    ax.barh(i, 1, color=c, alpha=0.85)
    ax.text(0.02, i, item, va="center", color="white", fontsize=11, weight="bold")
    ax.text(0.98, i, f"{verdict}  ({chk})", va="center", ha="right", color="white", fontsize=10)
ax.set_xlim(0, 1); ax.set_yticks([]); ax.set_xticks([])
for s in ax.spines.values(): s.set_visible(False)
ax.set_title("jc1. Jacobson's inputs to Einstein's equation: what the chain gives\n"
             "green = the chain gives it (known physics, read through the chain)   orange = partly   red = no", fontsize=11)
plt.tight_layout(); plt.savefig("figures/jc1_scorecard.png", dpi=150); plt.close()

# jc2 turn chain closes, boost chain does not
p = R["J1_paths"]; N = len(p["turn"]) - 1
ang = np.array([2*np.arctan(x) for x in p["turn"]]); ang = np.unwrap(ang)
fig, axs = plt.subplots(1, 2, figsize=(10, 4.4))
th = np.linspace(0, 2*np.pi, 300)
axs[0].plot(np.cos(th), np.sin(th), color="#bbbbbb", lw=1)
axs[0].plot(np.cos(ang), np.sin(ang), "o", ms=3, color="#2e9e4f", label="turn chain (d = +1): 64 steps")
axs[0].plot([1], [0], "*", ms=16, color="#c2189b", label="start = end: closes at 2π")
axs[0].set_aspect("equal"); axs[0].legend(loc="lower center", fontsize=8, bbox_to_anchor=(0.5, -0.32))
axs[0].set_title("a. Imaginary time: the chain closes after one turn.\nSmoothness then gives T = a/2π (Unruh)", fontsize=10)
axs[0].set_xticks([]); axs[0].set_yticks([])
axs[1].plot(range(N + 1), p["boost"], color="#1f6fb4", label="boost chain (d = −1)")
axs[1].axhline(1, ls="--", color="#c8343a", label="light speed: never reached, never returns")
axs[1].set_xlabel("steps"); axs[1].set_ylabel("composed speed"); axs[1].legend(fontsize=8)
axs[1].set_title("b. Real time: the same chain never closes.\ni flips one into the other", fontsize=10)
fig.suptitle("jc2. Where the 2π in Unruh's temperature comes from (check J1, J2)", y=1.02)
plt.tight_layout(); plt.savefig("figures/jc2_closing.png", dpi=150, bbox_inches="tight"); plt.close()

# jc3 area law and its cutoff-dependent constant
c = R["J5_curves"]; L = c["L"]
fig, ax = plt.subplots(figsize=(7.5, 4.4))
for m, colr in zip(["0.05", "0.2", "0.8"], ["#c8343a", "#e08a1e", "#1f6fb4"]):
    ax.plot(L, c[m], "o-", color=colr, label=f"gap (mass × spacing) = {m}")
ax.set_xscale("log", base=2); ax.set_xlabel("block size (sites)"); ax.set_ylabel("entanglement entropy of the block")
ax.legend(fontsize=9)
ax.set_title("jc3. Neighbour-only chain: entropy stops growing (an area law, J5),\n"
             "but where it stops depends on the cutoff, so the chain doesn't fix η = 1/4G (J6)", fontsize=10)
plt.tight_layout(); plt.savefig("figures/jc3_area_law.png", dpi=150); plt.close()
