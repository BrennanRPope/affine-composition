import json, math, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
r = json.load(open("results.json"))
fig, ax = plt.subplots(1, 3, figsize=(16, 5.2), gridspec_kw={"width_ratios": [1.4, 1.1, 1.2]})
# (a) four-leaf turned in 45-degree steps
a = ax[0]; a.set_aspect("equal"); a.axis("off")
th = np.linspace(0, 2*np.pi, 400)
labels = ["+", "x", "-+ (= + flipped)", "-x (= x flipped)"]
for k in range(4):
    cx = k*2.6
    rr = 0.9*np.cos(2*(th - k*np.pi/4))
    a.fill(cx + np.abs(rr)*np.cos(th)*(rr > 0), np.abs(rr)*np.sin(th)*(rr > 0), color="#3b6ea5", alpha=.8)
    a.fill(cx + np.abs(rr)*np.cos(th)*(rr < 0), np.abs(rr)*np.sin(th)*(rr < 0), color="#d1813a", alpha=.8)
    a.text(cx, -1.35, f"turn {45*k} deg\n{labels[k]}", ha="center", va="top", fontsize=9)
a.text(3.9, 1.45, "The wave's pattern turned by i (45 deg) four times:\n4 pictures, but only 2 independent (+ and x)",
       ha="center", fontsize=10.5, weight="bold")
a.set_xlim(-1.2, 9.0); a.set_ylim(-2.3, 2.0)
a.set_title("(a) i's 4 is phases of 2 states", fontsize=11)
# (b) votes
b = ax[1]; v = r["votes"]; names = list(v); vals = [v[n] for n in names]
cols = ["#4a9a5b" if x == 2 else "#b54a4a" for x in vals]
b.barh(range(len(names)), vals, color=cols); b.set_yticks(range(len(names))); b.set_yticklabels(names, fontsize=9)
b.invert_yaxis(); b.set_xlim(0, 4.8); b.set_xlabel("states per step")
for i, x in enumerate(vals): b.text(x + .08, i, str(x), va="center", fontsize=10)
b.set_title("(b) Counted as states, everything says 2", fontsize=11)
# (c) alpha axis
c = ax[2]; c.axvspan(2.3, 36.1, color="#cfe0f3", label="LIGO-Virgo range (Laghi 2021)")
c.axvline(15.6, color="#7a9cc6", ls="--", lw=1, label="LIGO-Virgo middle, 15.6")
a2 = r["alpha2"]; a3 = 4*math.log(3)
c.plot([a2], [0.5], "*", ms=20, color="#4a9a5b", label=f"2 states: 4 ln 2 = {a2:.2f}")
c.plot([a3], [0.5], "o", ms=10, color="#888", label=f"Hod's 3: 4 ln 3 = {a3:.2f}")
c.plot([4*math.log(4)], [0.5], "s", ms=8, color="#b54a4a", label=f"raw i, 4: 4 ln 4 = {4*math.log(4):.2f}")
c.set_xscale("log"); c.set_xlim(1, 50); c.set_ylim(0, 1); c.set_yticks([])
c.set_xlabel("area step alpha (Planck areas)")
c.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), fontsize=8.5, ncol=1, frameon=False)
c.set_title("(c) 2 states: alpha = 2.77, low edge of LIGO", fontsize=11)
fig.suptitle("Four or two? Counting states, not phases, the time helix picks 2   (DRAFT)", fontsize=13, weight="bold")
fig.tight_layout(); fig.savefig("figures/ft1_four_or_two.png", dpi=130, bbox_inches="tight")
