"""Figure for 4.4.29.9, drawn from results.json (run checks.py first)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S = json.load(open("results.json"))["store"]
INK, MUTED = "#222222", "#6b6b6b"
C1, C2, C3 = "#c2553a", "#2f6db5", "#3d8a6b"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "text.color": INK, "axes.labelcolor": INK})
fig, axs = plt.subplots(1, 3, figsize=(15, 4.4))

ax = axs[0]
x = np.linspace(-6, 6, 400)
for v, col in ((0.0, C1), (0.5, C2), (0.9, C3)):
    s = np.sqrt(1 - v * v); psi = 1j * v + s * np.tanh(s * x)
    turn = 2 * np.degrees(np.arccos(v))
    ax.plot(x, abs(psi) ** 2, color=col, label=f"speed {v}: turns {turn:.0f}°, min width² {v*v:.2f}")
ax.set_xlabel("position"); ax.set_ylabel("width²"); ax.set_ylim(-0.03, 1.45); ax.legend(frameon=False, fontsize=8.5, loc="upper center")
ax.set_title("(a) The rope's dark solitons: dips that keep their shape.\nThe still one is a half turn through zero width",
             fontsize=9.5, loc="left")

ax = axs[1]
c = S["cut"]; r = np.array(c["r"])
ax.plot(r, c["tangle"], "o", ms=3, color=C2, label="cut through a tangle (relaxed)")
ax.plot(r, c["soliton"], color=C1, label="black soliton, same stiffness")
ax.set_xlabel("distance from the centre (grid steps)"); ax.set_ylabel("width"); ax.legend(frameon=False, fontsize=8.5, loc="lower right")
ax.set_title("(b) A line through a tangle crosses a half turn through zero width;\nthe tangle heals slowly (1/r²), the soliton fast", fontsize=9.5, loc="left")

ax = axs[2]
w = np.array(S["snake"]["final_width"])
ax.imshow(w.T, origin="lower", cmap="Greys_r", vmin=0, vmax=1.2, extent=[-24, 24, -24, 24])
ax.set_xlabel("x"); ax.set_ylabel("y")
cnt = dict(zip(S["snake"]["times"], S["snake"]["counts"]))
ax.set_title(f"(c) Two black stripes at t = 80: they rippled and broke\ninto tangles, {cnt[80.0][0]} turning one way and {cnt[80.0][1]} the other (dark dots)",
             fontsize=9.5, loc="left")
for a in axs[:2]:
    a.spines["top"].set_visible(False); a.spines["right"].set_visible(False)
fig.tight_layout(); fig.savefig("figures/st1_solitons_and_tangles.png", dpi=150, bbox_inches="tight"); plt.close(fig)
print("figure written")
