"""Draws figures/tc1_three_coils.png from scan_results.json and snapshots.npz."""
import json, math, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
S = json.load(open("scan_results.json")); N = np.load("snapshots.npz")
INK, MUTED = "#1a1a1a", "#6b6b6b"
fig = plt.figure(figsize=(15, 9.4))
def tidy(ax):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.grid(color="#e7e7e7", lw=0.6)

# 1. let go: each coil's dip drawn in its own colour (red, green, blue coils)
X, Y = N["X"], N["Y"]; ext = [X.min(), X.max(), Y.min(), Y.max()]
TINT = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float)  # what each coil's dip takes away from white
rows = (("baryon rgb", "red + green + blue"), ("three red", "three red"), ("meson r rbar", "red + anti-red"))
steps = (0, 150, 600, 3000)
for i, (key, lab) in enumerate(rows):
    for j, s in enumerate(steps):
        ax = fig.add_axes([0.035 + 0.118 * j, 0.66 - 0.205 * i, 0.112, 0.19])
        dip = np.clip(1 - N[f"{key}|{s}"].astype(float), 0, 1) ** 0.7
        img = np.clip(1 - np.tensordot(dip, TINT, axes=(0, 0)), 0, 1)
        ax.imshow(np.transpose(img, (1, 0, 2)), origin="lower", extent=ext, interpolation="bilinear")
        ax.set_xlim(-14, 14); ax.set_ylim(-14, 14); ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_color("#cccccc")
        e = next(m["energy"] for m in S["moves"][key] if m["step"] == s)
        ax.text(0.04, 0.05, f"cost {e:.1f}", transform=ax.transAxes, fontsize=8, color=MUTED)
        if i == 0: ax.set_title("start" if s == 0 else f"{s} steps", fontsize=9.5, color=INK)
        if j == 0: ax.set_ylabel(lab, fontsize=9.5, color=INK)
fig.text(0.035, 0.885, "1. Let go from 4 apart: where each coil dips to zero, in its colour", fontsize=12, color=INK)

# 2. cost against box size, with the pi |leftover|^2 rate each bunch should approach
ax = fig.add_axes([0.555, 0.47, 0.42, 0.40]); tidy(ax)
Rs = ["12", "18", "27"]; x = np.array([float(r) for r in Rs])
SER = (("quark r", "one quark", "#d33a2c", 2 / 3), ("diquark rg", "red + green (acts as anti-blue)", "#e08a1e", 2 / 3),
       ("meson r gbar", "red + anti-green", "#8a4fd0", 2), ("three red", "three red", "#7a1f16", 6),
       ("baryon rgb", "red + green + blue (flat: neutral)", "#0f9d74", 0), ("meson r rbar", "red + anti-red (flat: neutral)", "#9a9a9a", 0))
for key, lab, c, l2 in SER:
    y = np.array([S["lone"][r][key][0] for r in Rs]); y -= y[0]
    ax.plot(x, y, "-o", color=c, lw=2, label=f"{lab}")
    if l2: xx = np.array([18.0, 27.0]); ax.plot(xx, y[1] + math.pi * l2 * np.log(xx / 18), ":", color=c, lw=1.3)
ax.set_xscale("log"); ax.minorticks_off(); ax.set_xticks(x); ax.set_xticklabels([f"{r:g}" for r in x])
ax.set_xlabel("box radius (cells of 0.5)", fontsize=9.5); ax.set_ylabel("extra cost per length (from box 12)", fontsize=9.5)
ax.legend(fontsize=8.6, frameon=False, loc="upper left")
ax.set_title("2. Cost as the space grows (dotted: the far rate, pi times leftover squared)", loc="left", fontsize=12, color=INK)

# 3. the reading
fig.text(0.555, 0.37, "What it comes to", fontsize=13, color=INK)
fig.text(0.555, 0.335,
 "Three equal coils share one link turn. A quark winds one coil, so it carries a third of a\n"
 "turn of the shared field. One quark alone costs more the bigger the space: it can't stand\n"
 "alone. Red, green and blue together cost the same in any space (panel 2, flat green line)\n"
 "and, let go, they pull into one place (panel 1, top row): the three cancel. Three reds\n"
 "don't; they push apart. Red with anti-red cancels; red with anti-green doesn't.\n\n"
 "This is round 2's surviving kind of colour: three places whose turns sum to zero. But the\n"
 "pull is gentle, rising with the log of distance, not a string; and the coils are chosen\n"
 "equal to get it (a forced fit). Straight strands only.",
 fontsize=10.3, color=INK, va="top", linespacing=1.5)
fig.savefig("figures/tc1_three_coils.png", dpi=120)
