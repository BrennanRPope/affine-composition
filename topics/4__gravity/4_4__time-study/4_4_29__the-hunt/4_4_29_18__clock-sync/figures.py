"""Figure for 4.4.29.18, drawn from results.json and figure_data.json (run checks.py first)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = json.load(open("results.json")); S = json.load(open("figure_data.json"))
INK, MUTED = "#222222", "#6b6b6b"
C = ["#c2553a", "#2f6db5", "#3d8a6b", "#b98a2e"]
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "text.color": INK, "axes.labelcolor": INK})
fig, axs = plt.subplots(1, 4, figsize=(20, 4.9), gridspec_kw={"width_ratios": [1, 1, 1, 1.25]})
def tidy(ax): ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

ax = axs[0]
r = np.array(S["Z2"]["r"]); gr = np.array(S["Z2"]["grad"])
ax.loglog(r, gr, "o", color=C[1], label="slope of the clock offset (lattice)")
ax.loglog(r, gr[0] * (r / r[0]) ** -2, "-", color=MUTED, lw=1, label="1/r² (Newton)")
r4 = np.array(S["Z4"]["r"]); hx = np.abs(S["Z4"]["Hxx"])
ax.loglog(r4, hx, "s", color=C[0], label="slope of the slope (tidal)")
ax.loglog(r4, hx[0] * (r4 / r4[0]) ** -3, "--", color=MUTED, lw=1, label="1/r³")
ax.set_xlabel("distance from the knot"); ax.legend(frameon=False, fontsize=8.5); tidy(ax)
ax.set_title("(a) Rung 1 of the clock offset is a 1/r² pull,\nrung 2 is tidal, 1/r³", fontsize=9.5, loc="left")

ax = axs[1]
d = np.array(S["Z3"]["d"])
ax.plot(d, S["Z3"]["like"], "o-", color=C[2], label="both clocks slowed (like)")
ax.plot(d, S["Z3"]["opp"], "o-", color=C[0], label="one slowed, one sped up")
dd = np.linspace(d[0], d[-1], 50); ax.plot(dd, -1 / (4 * np.pi * dd) + (S["Z3"]["like"][-1] + 1 / (4 * np.pi * d[-1])), ":", color=MUTED, lw=1, label="−1/(4πd) + c")
ax.axhline(0, color=MUTED, lw=0.6); ax.set_xlabel("distance between the knots"); ax.set_ylabel("energy between them")
ax.legend(frameon=False, fontsize=8.5); tidy(ax)
ax.set_title("(b) Two knots, each with its own jet: like offsets\nattract, opposite repel; forces equal and opposite", fontsize=9.5, loc="left")

ax = axs[2]
hy = np.array(S["Z4"]["Hyy"]); hxx = np.array(S["Z4"]["Hxx"])
ax.plot(r4, hxx, "o-", color=C[0], label="along the line (stretch)")
ax.plot(r4, hy, "o-", color=C[1], label="across (squeeze)")
ax.plot(r4, -hxx / 2, ":", color=MUTED, lw=1, label="−½ × along (Newton)")
ax.axhline(0, color=MUTED, lw=0.6); ax.set_xlabel("distance from the knot"); ax.legend(frameon=False, fontsize=8.5); tidy(ax)
ax.set_title("(c) Tidal shape: stretch two along the line,\nsqueeze one across, nothing left over", fontsize=9.5, loc="left")

ax = axs[3]; ax.axis("off")
rows = [("Newton's 1/r² pull", "pass", "rung 1, r^-2.06"),
        ("attracts, grows with mass", "pass*", "*if every mass slows its clock"),
        ("tidal 1/r³, stretch 2 : squeeze 1", "pass", "rung 2"),
        ("a crowd adds up", "pass", "1, 2, 4 knots: 1x, 2x, 4x"),
        ("clocks run slow near mass", "split", "rate sync yes, phase sync no"),
        ("PPN β = 1 (Mercury, MESSENGER)", "pass", "law's ladder: rate = exp(−U)"),
        ("light bending 1.75″ (γ = 1)", "fail", "clocks alone leave space flat"),
        ("Mercury 43″ per century", "fail", "a third of it without γ"),
        ("strength of G vs electric", "open", "set by offset size: borrowed"),
        ("a shared clock", "screens", "Yukawa: rules it out")]
col = {"pass": C[2], "pass*": C[2], "fail": C[0], "split": C[3], "open": MUTED, "screens": C[0]}
for i, (a, b, c) in enumerate(rows):
    y = 0.93 - i * 0.092
    ax.text(0.0, y, a, fontsize=9.2, va="center")
    ax.text(0.56, y, b, fontsize=9.2, va="center", color="white", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", fc=col[b], ec="none"))
    ax.text(0.70, y, c, fontsize=8.3, va="center", color=MUTED)
ax.set_title("(d) Scorecard against measured gravity", fontsize=9.5, loc="left")
fig.suptitle("Local clocks that tend to agree: the sync pull is Newton's, its next rung is tidal, but clocks alone can't bend light", fontsize=11.5, x=0.01, ha="left")
fig.tight_layout(rect=[0, 0, 1, 0.95]); fig.savefig("figures/cs1_clock_sync.png", dpi=110)
