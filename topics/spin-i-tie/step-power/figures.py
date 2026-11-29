# DRAFT figure for round 21 (step-power). Reads results.json. Run: python3 -I figures.py
import json, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
R = json.load(open("results.json"))
fig, ax = plt.subplots(1, 3, figsize=(16.5, 5.3), gridspec_kw={"width_ratios": [1, 1.15, 1.15]})
# A: the step's path in the complex x plane
a = ax[0]; t = np.linspace(0, 2*np.pi, 300)
for s, c in [(0.25, "#c9b6e4"), (0.5, "#a98bd1"), (0.75, "#8a63bd")]:
    a.plot(0.5 - np.cos(t)/2, -s*np.sin(t)/2, color=c, lw=1.4)
a.plot(0.5 - np.cos(t)/2, -np.sin(t)/2, color="#6a4c93", lw=2.6, label="complex step (s = 1): keeps the square")
a.plot([0, 1], [0, 0], color="#e76f51", lw=4, label="coin step (s = 0): keeps plain odds")
a.text(0.5, 0.05, "in between: keeps nothing", ha="center", fontsize=9, color="#8a63bd")
a.set_aspect("equal"); a.set_xlim(-0.15, 1.15); a.set_ylim(-0.75, 0.75)
a.set_xlabel("real part of the step x"); a.set_ylabel("imaginary part of x")
a.set_title("A. The law's step (1 − x)·keep + x·flip", fontsize=11); a.legend(fontsize=8, loc="lower center")
# B: heat map over dial k and power q
b = ax[1]; k = np.array(R["S3_k"]); q = np.array(R["S3_q"]); D = np.log10(np.maximum(np.array(R["S3_drift"]), 1e-16))
im = b.imshow(D.T, origin="lower", aspect="auto", cmap="magma_r", extent=[-0.5, len(k) - 0.5, q[0] - 0.125, q[-1] + 0.125])
b.set_xticks(range(len(k))); b.set_xticklabels([f"{v:g}" for v in k], rotation=90, fontsize=7)
i = int(np.argmin(np.abs(k + 2))); b.plot(i, 2, "*", color="#2a9d8f", ms=18, mec="white")
b.set_xlabel("dial k"); b.set_ylabel("power q in odds = |amplitude|^q")
b.set_title("B. Complex step: only k = −2 with q = 2 keeps odds", fontsize=11)
cb = fig.colorbar(im, ax=b, fraction=0.046); cb.set_label("log10 worst drift of total odds")
# C: bending the step from coin to complex
c = ax[2]; s = R["S5_s"]
c.plot(s, np.maximum(R["S5_q1_prob"], 1e-16), color="#e76f51", lw=2.2, marker="o", ms=4, label="plain odds (q = 1)")
c.plot(s, np.maximum(R["S5_q2_amp"], 1e-16), color="#6a4c93", lw=2.2, marker="s", ms=4, label="the square (q = 2)")
c.set_yscale("log"); c.set_ylim(1e-16, 3)
c.set_xlabel("bend s: 0 = coin step, 1 = complex step"); c.set_ylabel("worst drift of total odds")
c.set_title("C. Each end keeps one kind of odds", fontsize=11); c.legend(fontsize=9, loc="center")
fig.suptitle("DRAFT · Round 21: the kind of step picks the odds. Coin steps keep plain odds; complex steps at k = −2 keep the square", fontsize=12.5)
fig.tight_layout(rect=[0, 0, 1, 0.93]); fig.savefig("figures/sp21_step_power.png", dpi=130)
