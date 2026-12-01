"""Figure for 4.4.29.14, drawn from results.json and figure_data.json (run checks.py first)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = json.load(open("results.json")); S = json.load(open("figure_data.json"))
INK, MUTED = "#222222", "#6b6b6b"
C = ["#c2553a", "#2f6db5", "#3d8a6b"]
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "text.color": INK, "axes.labelcolor": INK})
fig, axs = plt.subplots(1, 4, figsize=(20, 4.6), gridspec_kw={"width_ratios": [1.2, 1, 1, 1.1]})
def tidy(ax):
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

ax = axs[0]
sec = R["S2 the held electron is the lowest state with its counts (3, 3)"]["sector_3_3"]
names = list(sec)[::-1]; vals = [sec[n] for n in names]
ax.barh(range(len(names)), vals, color=[C[2] if n.startswith("held") else "#b9b9b9" for n in names], height=0.6)
for i, v in enumerate(vals): ax.text(v + 0.4, i, f"{v:.2f}", va="center", fontsize=8.5)
ax.set_yticks(range(len(names))); ax.set_yticklabels(names, fontsize=8.5); ax.set_xlabel("energy (rope units)"); ax.set_xlim(0, 45); tidy(ax)
ax.set_title("(a) Every arrangement with the electron's turn counts (3, 3):\nthe held electron is the cheapest, so it has nowhere to go", fontsize=9.5, loc="left")

ax = axs[1]
ch = R["S3 heavier tangles fall into lighter ones with the same counts"]["channels"]
for i, (k, (a, b, d)) in enumerate(ch.items()):
    ax.plot([0, 1], [a, b], "o-", color=C[0], lw=1.6)
    ax.text(1.05, b, k.split("->")[1].strip(), va="center", fontsize=8.5); ax.text(-0.05, a, k.split("->")[0].strip(), va="center", ha="right", fontsize=8.5)
ax.set_xlim(-0.6, 1.9); ax.set_xticks([0, 1]); ax.set_xticklabels(["before", "after"]); ax.set_ylabel("energy"); tidy(ax)
ax.set_title("(b) Heavier tangles do have a way down with the\nsame counts, and the (2,2) really splits in two", fontsize=9.5, loc="left")

ax = axs[2]
p = S["pull"]; d = np.array(p["d"])
ax.plot(d, np.array(p["whole"]) - p["whole"][0], "o-", color=C[1], label="lose a whole (1,1) strand")
ax.plot(d, np.array(p["half"]) - p["half"][0], "o-", color=C[0], label="split a strand, pull half away")
ax.set_xlabel("distance the leaving piece is pulled"); ax.set_ylabel("extra energy"); ax.legend(frameon=False, fontsize=8.5); tidy(ax)
ax.set_title("(c) Two ways out: a whole strand levels off; half a strand\nkeeps costing more (held in, like a quark)", fontsize=9.5, loc="left")

ax = axs[3]
for i, (T, ts) in enumerate(sorted(S["surv"].items(), key=lambda x: float(x[0]))):
    ts = np.array(ts); n = len(ts); surv = 1 - np.arange(1, n + 1) / (n + 1)
    r = R["S5 under a small jiggle, escape times are exponential: a fixed half-life"][T if T in R["S5 under a small jiggle, escape times are exponential: a fixed half-life"] else str(float(T))]
    ax.semilogy(ts, surv, color=C[i], lw=1.6, label=f"jiggle {float(T):g}: half-life {r['half_life']:.0f}")
    tt = np.linspace(r["lag"], ts.max(), 50); ax.semilogy(tt, np.exp(-(tt - r["lag"]) / r["tau"]), "--", color=C[i], lw=0.9)
ax.set_xlabel("time"); ax.set_ylabel("fraction still held"); ax.set_ylim(0.008, 1.1); ax.legend(frameon=False, fontsize=8.5); tidy(ax)
a = R["S6 the half-life grows exponentially with edge height over jiggle (Arrhenius)"]
ax.set_title(f"(d) Radioactivity in the point model: straight lines on a log\nscale = a fixed half-life; it grows like e^(barrier/jiggle)", fontsize=9.5, loc="left")
fig.tight_layout(); fig.savefig("figures/sd1_stability_and_decay.png", dpi=150, bbox_inches="tight"); plt.close(fig)
print("figure written")
