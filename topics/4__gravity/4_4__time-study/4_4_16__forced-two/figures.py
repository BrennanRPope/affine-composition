import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
r = json.load(open("results.json"))
fig, ax = plt.subplots(1, 3, figsize=(16, 5.4), gridspec_kw={"width_ratios": [1.1, 1, 1.2]})
# (a) horizon line and what keeps it fixed
a = ax[0]; a.set_aspect("equal"); a.set_xlim(-0.2, 3.2); a.set_ylim(-0.2, 3.4)
a.plot([0, 3], [0, 3], color="#d1813a", lw=3, label="horizon line (moves at c)")
x = np.linspace(0.05, 3, 200)
for c in (0.6, 1.2): a.plot(np.sqrt(x**2 + c**2), x, color="#3b6ea5", lw=1, alpha=.6)
a.plot([], [], color="#3b6ea5", lw=1, label="Unruh clocks (boost paths)")
th = np.linspace(0.3, 2*np.pi - 0.3, 100); cx, cy = 1.8, 1.8
a.plot(cx + 0.35*np.cos(th) - 0.25*np.sin(th)*0, cy + 0.12*np.sin(th) + 0.35*np.cos(th)*0.0, color="#4a9a5b", lw=2)
a.annotate("", xy=(cx + 0.35*np.cos(th[-1]), cy + 0.12*np.sin(th[-1])), xytext=(cx + 0.35*np.cos(th[-5]), cy + 0.12*np.sin(th[-5])),
           arrowprops=dict(arrowstyle="->", color="#4a9a5b", lw=2))
a.text(1.95, 0.7, "twist about the line\n(labels the states)", color="#4a9a5b", fontsize=9)
a.annotate("2 null shifts\n(must do nothing\nfor finite states)", xy=(1.0, 1.0), xytext=(0.05, 2.4), fontsize=9, color="#555",
           arrowprops=dict(arrowstyle="->", color="#555"))
a.set_xlabel("space x"); a.set_ylabel("time t"); a.legend(loc="lower right", fontsize=8.5)
a.set_title("(a) What keeps a horizon step fixed:\nthe twist + 2 shifts (P2, P3, P4)", fontsize=11)
# (b) states by twist
b = ax[1]; hs = list(r["counts"]); cs = [r["counts"][h] for h in hs]
b.bar(range(len(hs)), cs, color=["#888"] + ["#4a9a5b"]*(len(hs) - 1))
b.set_xticks(range(len(hs))); b.set_xticklabels(["0\n(no winding)", "1/2", "1\n(light)", "3/2", "2\n(the wave)"])
for i, c in enumerate(cs): b.text(i, c + .05, str(c), ha="center", fontsize=11)
b.set_ylim(0, 2.6); b.set_xlabel("twist h of the step"); b.set_ylabel("states per step")
b.set_title("(b) Any winding gives 2 (h and -h,\npaired by the d-flip); none gives 1 (P5)", fontsize=11)
# (c) the chain of reasoning
c = ax[2]; c.axis("off")
box = dict(boxstyle="round,pad=0.5", fc="#eef3f8", ec="#3b6ea5")
steps = [("Chain's speed limit is a fixed point (P1)", "#eef3f8"),
         ("Horizon steps ride null lines (P2)", "#eef3f8"),
         ("Only the twist can label them (P3, P4)", "#eef3f8"),
         ("d-flip pairs h, -h: 2 or 1 states (P5)", "#eef3f8"),
         ("1 state gives no area step at all (P6)", "#fdf0e3"),
         ("Stepped horizon = winding = 2 states\nalpha = 4 ln 2 = 2.77", "#e6f2e8")]
for i, (t, col) in enumerate(steps):
    y = 0.93 - i*0.17
    c.text(0.5, y, t, ha="center", va="center", fontsize=10, bbox=dict(boxstyle="round,pad=0.45", fc=col, ec="#999"))
    if i < len(steps) - 1: c.annotate("", xy=(0.5, y - 0.11), xytext=(0.5, y - 0.055), arrowprops=dict(arrowstyle="->", color="#555"))
c.set_title("(c) What the law forces, step by step", fontsize=11)
fig.suptitle("Does the law force 2 states per step?  Yes, if horizon steps wind at all   (DRAFT)", fontsize=13, weight="bold")
fig.tight_layout(); fig.savefig("figures/fo1_forced_two.png", dpi=130, bbox_inches="tight")
