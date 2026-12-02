"""Draws figures/b3d1_binding_in_3d.png from scan_results.json."""
import json, math, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
S = json.load(open("scan_results.json"))
INK, MUTED = "#1a1a1a", "#6b6b6b"; BLUE, ORANGE, GREEN, GREY = "#2a6fdb", "#e08a1e", "#0f9d74", "#9a9a9a"
fig = plt.figure(figsize=(14, 8.4))
def tidy(ax):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.grid(color="#e7e7e7", lw=0.6)

# 1. one strand alone, bigger and bigger boxes
ax = fig.add_axes([0.06, 0.55, 0.26, 0.33]); tidy(ax)
Rs = sorted(S["lone"], key=float); x = [float(r) for r in Rs]
for key, c, lab in (("full", GREY, "full strand"), ("odd", BLUE, "odd strand (a quark alone)")):
    y = [S["lone"][r][key][0] - S["lone"][Rs[0]][key][0] for r in Rs]; ax.plot(x, y, "-o", color=c, lw=2, label=lab)
y3 = [(S["lone"][r]["three_odd"][0] - S["lone"][Rs[0]]["three_odd"][0]) / 9 for r in Rs]
ax.plot(x, y3, "--o", color=ORANGE, lw=2, label="three odd strands (cost / 9)")
xx = np.linspace(8, 27, 50); ax.plot(xx, math.pi / 2 * np.log(xx / 8), ":", color=INK, lw=1.2, label="(pi/2) log of box size")
ax.set_xscale("log"); ax.minorticks_off(); ax.set_xticks(x); ax.set_xticklabels([f"{r:g}" for r in x])
ax.set_xlabel("box radius (cells of 0.5)", fontsize=9.5); ax.set_ylabel("extra cost per length", fontsize=9.5)
ax.legend(fontsize=8.3, frameon=False, loc="upper left")
ax.set_title("1. Alone in a bigger and bigger box", loc="left", fontsize=12, color=INK)

# 2. quark and antiquark
ax = fig.add_axes([0.40, 0.55, 0.26, 0.33]); tidy(ax)
for R, c in (("16", "#9bb7ea"), ("24", BLUE)):
    d = sorted(S["qqbar"][R], key=float); ax.plot([float(v) for v in d], [S["qqbar"][R][v][0] for v in d], "-o", color=c, lw=2, label=f"box radius {R}")
ax.set_xscale("log"); ax.minorticks_off(); ax.set_xticks([2, 3, 4, 6, 8, 12]); ax.set_xticklabels(["2", "3", "4", "6", "8", "12"])
ax.set_xlabel("distance apart (cells of 0.5)", fontsize=9.5); ax.set_ylabel("cost per length", fontsize=9.5)
ax.legend(fontsize=8.5, frameon=False, loc="upper left")
ax.set_title("2. A quark and an antiquark", loc="left", fontsize=12, color=INK)
ax.text(0.03, 0.62, "same cost in either box;\nkeeps rising, slowly", transform=ax.transAxes, fontsize=8.5, color=MUTED)

# 3. pulling one strand out of a held trio
ax = fig.add_axes([0.73, 0.55, 0.24, 0.33]); tidy(ax)
for key, c, lab in (("quark_pull", BLUE, "odd strand out of a quark"), ("full_pull", GREY, "full strand out of an electron-like trio")):
    d = sorted(S[key]["24"], key=float); y = [S[key]["24"][v][0] for v in d]
    ax.plot([float(v) for v in d], [v - y[0] for v in y], "-o", color=c, lw=2, label=lab)
ax.axhline(0, color=INK, lw=0.6)
ax.set_xlabel("how far it is pulled (cells of 0.5)", fontsize=9.5); ax.set_ylabel("cost change per length", fontsize=9.5)
ax.legend(fontsize=8.3, frameon=False, loc="center right")
ax.set_title("3. Pulling one strand out", loc="left", fontsize=12, color=INK)
ax.text(0.03, 0.88, "both level off: no string", transform=ax.transAxes, fontsize=8.5, color=MUTED)

# 4. the reading
fig.text(0.06, 0.42, "What it comes to", fontsize=13, color=INK)
fig.text(0.06, 0.38,
 "An odd strand carries a leftover turn between the two coils. Alone, that turn costs more the bigger the space (panel 1),\n"
 "so a quark can never stand alone. Next to an antiquark the turns cancel and the cost stays fixed, growing only slowly as\n"
 "they part (panel 2). That is a real binding, but only quark with antiquark. Three quarks add their turns instead of\n"
 "cancelling (cost about 9 times a lone one's growth), so a proton isn't held as a neutral whole. The odd strand isn't\n"
 "tied to its own full partners by a string either: pulling it out costs a little at first, then nothing more (panel 3).\n\n"
 "So the crowd's binding counts quarks minus antiquarks (zero means neutral), the 'hands free' kind that round 2 ruled out\n"
 "because it has no neutral three-quark state.",
 fontsize=10.5, color=INK, va="top", linespacing=1.5)
fig.savefig("figures/b3d1_binding_in_3d.png", dpi=120)
