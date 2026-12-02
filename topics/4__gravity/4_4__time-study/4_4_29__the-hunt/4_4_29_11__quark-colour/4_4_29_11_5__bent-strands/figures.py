"""Draws figures/bs1_bent_strands.png from scan_results.json and snapshots.npz."""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, cube
S = json.load(open("scan_results.json")); N = np.load("snapshots.npz")
INK, MUTED = "#1a1a1a", "#6b6b6b"
fig = plt.figure(figsize=(15, 9.2))
def tidy(ax):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.grid(color="#e7e7e7", lw=0.6)

# 1. side views: each coil's dip in its colour (red, green, blue), looking across the strands
COL = np.eye(3); x, z = N["x"], N["z"]   # a coil's dip shows in its colour; dips together mix (green + blue: cyan; all three: grey)
for i, (key, lab) in enumerate((("red out", "red pulled out 6 from green + blue"), ("bunch out", "the whole bunch bent out 6"))):
    ax = fig.add_axes([0.04, 0.53 - 0.42 * i, 0.20, 0.34])
    dip = np.clip(1 - N[key].astype(float), 0, 1) ** 0.7
    m = dip.max(axis=0)[..., None]; mix = np.tensordot(dip, COL, axes=(0, 0)) / (dip.sum(axis=0)[..., None] + 1e-9)
    img = np.clip(1 - m + m * 0.85 * mix, 0, 1)                         # (x, z, 3)
    ax.imshow(img, origin="lower", extent=[z.min(), z.max(), x.min(), x.max()], aspect="auto", interpolation="bilinear")
    ax.set_ylim(-3, 9); ax.set_xlabel("along the strands", fontsize=9); ax.set_ylabel("sideways", fontsize=9)
    ax.set_title(f"1{'ab'[i]}. {lab}", loc="left", fontsize=11, color=INK)
fig.text(0.04, 0.93, "1. Side views: where each coil dips to zero (red; green + blue show cyan; all three grey)", fontsize=12, color=INK)

# 2. cost against how far it is pulled
ax = fig.add_axes([0.32, 0.53, 0.30, 0.34]); tidy(ax)
W = lambda k, d: S[k][d]["wound"] - S[k][d]["holes only"]
ds = ["0.0", "2.0", "4.0", "6.0"]; dv = [float(d) for d in ds]
red = [W("red out", d) - W("red out", "0.0") for d in ds]; bun = [W("bunch out", d) - W("red out", "0.0") for d in ds]
xs = [float(k) for k in S["flat separation"]]; sv = list(S["flat separation"].values())
dd = np.linspace(0, 6, 61); pred = [cube.predicted(d, xs, sv)[0] for d in dd]
ax.plot(dv, red, "o", color="#d33a2c", ms=8, label="red pulled out (measured)", zorder=3)
ax.plot(dd, pred, "-", color="#d33a2c", lw=1.6, label="flat colour cost summed along the strand")
ax.plot(dd, [6 * np.interp(d, xs, sv) for d in dd], ":", color="#d33a2c", lw=1.4, label="top of the bulge alone (the flat case)")
ax.plot(dv, bun, "s--", color="#555555", ms=7, lw=1.3, label="whole bunch bent (measured)")
ax.set_xlabel("how far it is pulled (cells of 0.5)", fontsize=9.5); ax.set_ylabel("extra cost", fontsize=9.5)
ax.legend(fontsize=8.4, frameon=False, loc="upper left")
ax.set_title("2. Cost against distance", loc="left", fontsize=12, color=INK)

# 3. the flat cost per length
ax = fig.add_axes([0.70, 0.53, 0.27, 0.34]); tidy(ax)
ax.plot(xs, sv, "-o", color="#d33a2c", lw=2)
ax.set_xlabel("red held this far from green + blue", fontsize=9.5); ax.set_ylabel("extra cost per unit length", fontsize=9.5)
ax.set_title("3. The flat case: a log, not a line", loc="left", fontsize=12, color=INK)

fig.text(0.32, 0.40, "What it comes to", fontsize=13, color=INK)
fig.text(0.32, 0.365,
 "In 3D a strand never ends, so a quark is never a point: pulling the red strand away from green and blue drags out two\n"
 "legs as well as the top of the bulge. Every bit of red that is apart from its partners pays the flat cost of round 5\n"
 "(panel 3, rising like a log of the distance). Summed along the legs, that makes the total rise about in step with the\n"
 "distance (panel 2): string-like, and the string is the pulled-out red strand itself, with no separate tube of field.\n\n"
 "But bending the whole neutral bunch the same way costs even more (panel 2, grey). So a cost that rises with distance\n"
 "is not special to colour here: strands are lines that cost more when stretched. What colour adds is the log per length.",
 fontsize=10.3, color=INK, va="top", linespacing=1.5)
fig.savefig("figures/bs1_bent_strands.png", dpi=120)
