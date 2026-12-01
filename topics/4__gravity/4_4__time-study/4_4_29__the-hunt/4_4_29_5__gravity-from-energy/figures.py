"""Figure for 4.4.29.5, drawn from results.json (run checks.py first)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = json.load(open("results.json"))
INK, MUTED, GRID = "#222222", "#6b6b6b", "#d9d9d9"
POS, NEG, ACC = "#c2553a", "#2f6db5", "#3d8a6b"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "text.color": INK, "axes.labelcolor": INK})
XI = 3.0
fig, axs = plt.subplots(1, 4, figsize=(15, 3.9))

ax = axs[0]
prof = np.array(R["prof"]); r = np.arange(1, len(prof) + 1)
g = np.arange(-40, 41); Y, X = np.meshgrid(g, g, indexing="ij"); rs = np.hypot(X, Y)
w2 = 1 - np.interp(rs, r, prof)
im = ax.imshow(w2, cmap="Greys_r", vmin=0, vmax=1, extent=[-40, 40, -40, 40])
ax.set_xticks([]); ax.set_yticks([])
ax.set_title("(a) A tangle thins the coils round it\n(dark = thin). A −1 tangle: the same picture", fontsize=9.5, loc="left")

ax = axs[1]
rad = np.array(R["radii"])
ax.plot(rad, R["def_p"], "o", color=POS, label="measured, +1 and −1 alike")
rr = np.linspace(8, 30, 50); ax.plot(rr, XI ** 2 / rr ** 2, color=INK, lw=1, label="ξ²/r²: the misfit energy × ξ²")
ax.set_xscale("log"); ax.set_yscale("log"); ax.minorticks_off(); ax.set_xticks(rad); ax.set_xticklabels([str(x) for x in rad])
ax.set_xlabel("distance r"); ax.set_ylabel("thinning 1 − width²"); ax.legend(frameon=False, fontsize=8)
ax.set_title("(b) The thinning falls as 1/r²,\nthe same for either sign", fontsize=9.5, loc="left")

ax = axs[2]
ds = np.array(R["ds"]); Ep = np.array(R["Ep"])
ax.plot(ds, Ep, "o-", color=ACC, label="sign-blind pull (energy)")
ax.plot(ds, 2 * np.pi * np.log(ds / ds[-1]) + Ep[-1], "--", color=MUTED,
        label="charge-like pull, +1 with −1 (2π ln d), for scale")
ax.set_xlabel("separation d"); ax.set_ylabel("interaction energy"); ax.legend(frameon=False, fontsize=8, loc="lower right")
ax.set_title("(c) Every tangle draws every other in,\nbut it fades fast: energy ~ d^−1.75", fontsize=9.5, loc="left")

ax = axs[3]
rad2 = np.array([30, 60, 90])
ax.plot(rad2, R["same"], "o-", color=POS, label="+1 and +1: falls as 1/r²")
ax.plot(rad2, R["neutral"], "o-", color=NEG, label="+1 and −1: falls as 1/r⁴")
ax.set_xscale("log"); ax.set_yscale("log"); ax.minorticks_off(); ax.set_xticks(rad2); ax.set_xticklabels([str(x) for x in rad2])
ax.set_xlabel("distance from the pair"); ax.set_ylabel("thinning far away"); ax.legend(frameon=False, fontsize=8)
ax.set_title("(d) Miss: a neutral pair's thinning cancels\nfar away, though its energy doesn't", fontsize=9.5, loc="left")
for a in axs[1:]:
    a.spines["top"].set_visible(False); a.spines["right"].set_visible(False)
fig.tight_layout()
fig.savefig("figures/ge1_sign_blind_pull.png", dpi=150, bbox_inches="tight"); plt.close(fig)
print("figure written")
