# Pictures for 4.4.26.1, can a hidden writer beat Bell with its order unseen, and the edges of no-signalling.
# Floating point; the checks are in checks.py, whose results.json this reads.
import json, math, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
R = json.load(open("results.json"))
SHOW, CLOSED, QM = "#c0392b", "#7f8c8d", "#2471a3"
TS = 2 * math.sqrt(2)

# ---------------------------------------------------------------- hb1: the ways out, and where each one ends
rows = [
    ("H1", "a hidden signal, finite speed",  "the correlation falls as detectors move apart",  SHOW,
     "its speed and order show (not seen: v > 10^4 c)"),
    ("—",  "a hidden signal, infinite speed", "a preferred frame, kept out of sight",           CLOSED,
     "not the law's writer: its writes stop at the cone"),
    ("H3", "writing the future",              "the source already knows the settings",          CLOSED,
     f"needs {R['H3']['I_at_tsirelson']:.3f} bits; the law's log gives 0 (H4)"),
    ("H2", "stop commuting, inside a site",   "no hidden writer at all: the quantum way",       QM,
     "order hidden across sites, shown within one"),
]
fig, ax = plt.subplots(figsize=(12, 3.9)); ax.axis("off")
ax.set_xlim(0, 12); ax.set_ylim(-1.0, len(rows) + 0.9)
for x, h in ((0.15, ""), (0.6, "way out of Bell's bound"), (3.6, "what it needs"), (7.5, "where it ends")):
    ax.text(x, len(rows) + 0.4, h, fontweight="bold")
for i, (lab, w, need, col, end) in enumerate(rows):
    y = len(rows) - 1 - i
    ax.add_patch(FancyBboxPatch((0.05, y - 0.38), 11.9, 0.76, boxstyle="round,pad=0.02", fc=col, alpha=0.13, ec=col))
    ax.text(0.15, y, lab, va="center", fontweight="bold", color=col)
    ax.text(0.6, y, w, va="center"); ax.text(3.6, y, need, va="center")
    ax.text(7.5, y, end, va="center", color=col, fontweight="bold")
for j, (c, t) in enumerate(((SHOW, "the writer would show"), (CLOSED, "closed to the law's writer"),
                            (QM, "works, with no hidden writer"))):
    ax.add_patch(FancyBboxPatch((0.2 + 3.9 * j, -0.85), 0.3, 0.3, boxstyle="round,pad=0.02", fc=c, alpha=0.5, ec=c))
    ax.text(0.65 + 3.9 * j, -0.7, t, va="center")
ax.set_title("A hidden writer of the scalar law cannot reach quantum odds and stay unseen", fontweight="bold")
fig.tight_layout(); fig.savefig("figures/hb1_ways_out.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- hb2: a finite-speed writer shows its speed
r = np.array(R["H1"]["ratios"]); c = np.array(R["H1"]["chsh_curve"])
fig, ax = plt.subplots(figsize=(7.5, 4.2))
ax.axhline(TS, color=QM, ls="--", lw=1); ax.text(3.0, TS + 0.03, "quantum, 2√2 (what experiments see)", color=QM, ha="right")
ax.axhline(2, color=CLOSED, ls="--", lw=1); ax.text(3.0, 2.03, "Bell's bound, 2", color=CLOSED, ha="right")
ax.plot(r, c, "o-", color=SHOW, label="hidden writer whose bit travels at speed v")
ax.set_xlabel("detector distance / (v × timing window)"); ax.set_ylabel("|CHSH|")
ax.set_ylim(1.8, 3.05)
ax.annotate("the bit arrives in time:\nquantum odds", (0.05, TS), (0.35, 2.55), arrowprops=dict(arrowstyle="->"))
ax.annotate("the bit is too late:\nthe writer is caught", (2.0, 2.0), (1.6, 2.35), arrowprops=dict(arrowstyle="->"))
ax.set_title("H1: push the detectors apart and a finite-speed writer shows itself", fontweight="bold")
ax.legend(loc="lower left", frameon=False)
fig.tight_layout(); fig.savefig("figures/hb2_reach.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- hb3: what writing the future costs, and what the law pays
S = np.array(R["H3"]["rd_S"]); I = np.array(R["H3"]["rd_I"]); Iq = R["H3"]["I_at_tsirelson"]
fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={"width_ratios": [2.2, 1]})
ax.plot(S, I, color=SHOW, lw=2)
ax.axvline(2, color=CLOSED, ls="--", lw=1); ax.axvline(TS, color=QM, ls="--", lw=1)
ax.plot([TS], [Iq], "o", color=QM); ax.annotate(f"quantum odds need\n{Iq:.3f} bits", (TS, Iq), (2.2, 0.2),
                                                arrowprops=dict(arrowstyle="->"))
ax.text(1.95, 0.12, "free up to Bell's bound", rotation=90, ha="right", color=CLOSED)
ax.set_xlabel("|CHSH| reached by a local writer"); ax.set_ylabel("bits the source must know of the later settings")
ax.set_title("H3: the price of writing the future", fontweight="bold")
bx.bar(["needed for\nquantum odds", "the law's log\ngives (H4)"], [Iq, 0.0], color=[QM, SHOW])
bx.text(1, 0.002, "exactly 0\n(1576 placements)", ha="center", va="bottom", color=SHOW, fontweight="bold")
bx.set_ylabel("bits"); bx.set_title("H4: the law doesn't pay it", fontweight="bold")
fig.tight_layout(); fig.savefig("figures/hb3_future_cost.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- hb4: the lean toward the future, only in hindsight
alpha = math.pi / 8; pre = np.array([math.cos(alpha), math.sin(alpha)]); eps, sig = 0.05, 1.0
q = np.linspace(-4, 4, 1601)
def g(x): return (2 * math.pi * sig ** 2) ** -0.25 * np.exp(-x ** 2 / (4 * sig ** 2))
a0, a1 = pre[0] * g(q - eps), pre[1] * g(q + eps)
fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.5, 4.3))
for phi, col in zip((0.0, 0.8, 1.6, 2.4), ("#1abc9c", "#9b59b6", "#e67e22", "#34495e")):
    u = np.array([math.cos(phi), math.sin(phi)]); v = np.array([-math.sin(phi), math.cos(phi)])
    tot = np.abs(u[0] * a0 + u[1] * a1) ** 2 + np.abs(v[0] * a0 + v[1] * a1) ** 2
    ax.plot(q, tot, color=col, lw=3 - 0.6 * (phi / 0.8), alpha=0.8, label=f"later choice φ = {phi:.1f}")
ax.set_xlabel("earlier pointer reading"); ax.set_ylabel("how often")
ax.set_title("Before the later choice: one record, whatever comes", fontweight="bold")
ax.legend(frameon=False, fontsize=8)
phis = np.linspace(0, math.pi, 721); means, wvs = [], []
for phi in phis:
    u = np.array([math.cos(phi), math.sin(phi)])
    d = np.abs(u[0] * a0 + u[1] * a1) ** 2; p0 = d.sum()
    means.append((q * d).sum() / p0 / eps if p0 * (q[1] - q[0]) > 2e-3 else np.nan)
    den = u @ pre; wvs.append((u @ np.diag([1, -1]) @ pre) / den if abs(den) > 0.05 else np.nan)
bx.axhspan(-1, 1, color=CLOSED, alpha=0.15); bx.text(2.3, -0.8, "the qubit's own values, ±1", color=CLOSED, fontsize=8)
bx.plot(phis, wvs, color=QM, lw=1, ls="--", label="weak value (Aharonov–Albert–Vaidman), under the red")
bx.plot(phis, means, color=SHOW, lw=2, label="earlier readings sorted by the later outcome")
bx.set_ylim(-6, 6); bx.set_xlabel("later choice φ (radians)"); bx.set_ylabel("mean earlier reading / ε")
bx.set_title("After it: sorted by the future, the past leans", fontweight="bold")
bx.legend(frameon=False, fontsize=8, loc="lower left")
fig.suptitle("H6: the future leaves a lean in the earlier record, readable only in hindsight", fontweight="bold")
fig.tight_layout(); fig.savefig("figures/hb4_hindsight.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- hb5: how far ahead a local reader of the log sees
hz = R["H7"]["horizon_p7"]
fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={"width_ratios": [1.2, 1]})
for h, row in enumerate(hz):
    ax.step(range(len(row)), np.array(row) + 0.04 * h, where="post", lw=2, label=f"reader {2 * h + 1} cells wide")
ax.set_xlabel("writes ahead"); ax.set_ylabel("bits the reader holds about the cell (mod 7, max log2 6)")
ax.set_title("H7: it sees exactly h writes ahead, then nothing", fontweight="bold"); ax.legend(frameon=False)
ax.text(3.5, 1.0, "lines nudged apart to be seen;\neach drops to exactly 0", fontsize=8, color=CLOSED)
h = 3; W = 15
bx.set_xlim(-W / 2, W / 2); bx.set_ylim(-1.5, 8)
bx.fill_between([-h - 0.5, h + 0.5], -1, 0, color=QM, alpha=0.35)
bx.text(0, -0.5, "the reader's block", ha="center", va="center", fontsize=8)
bx.fill([-h - 0.5, h + 0.5, 0], [0, 0, h + 0.5], color=QM, alpha=0.2)
bx.text(0, 1.2, "known by\nsimulation", ha="center", fontsize=8, color=QM)
bx.plot([-h - 0.5, -h - 0.5 - 7.5], [0, 7.5], color=CLOSED, ls=":"); bx.plot([h + 0.5, h + 0.5 + 7.5], [0, 7.5], color=CLOSED, ls=":")
bx.text(0, 5.5, "can be changed by cells the\nreader never saw: 0 bits", ha="center", fontsize=8, color=SHOW)
bx.set_xlabel("cell"); bx.set_ylabel("write"); bx.set_title("Its domain of dependence", fontweight="bold")
fig.tight_layout(); fig.savefig("figures/hb5_reader_horizon.png", dpi=130); plt.close(fig)
print("wrote 5 figures")
