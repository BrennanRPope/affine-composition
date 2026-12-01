# Pictures for 4.4.28, is collapse the law writing a new log entry. Reruns checks.py (under a second) for its data.
import math, runpy, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
G_ = runpy.run_path("checks.py")
R = G_["R"]
LAW, OUT, QM, PAY, GREY = "#2471a3", "#c0392b", "#7d3c98", "#1e8449", "#7f8c8d"

# ---------------------------------------------------------------- cw1: the ledger
rows = [
    ("the weight of each path, e^(iS/ħ)", "the law at k = i; the action is its flat coordinate (C1, C2)", LAW),
    ("alternatives add, steps multiply", "the law's own sum over histories (4.4.2.1)", LAW),
    ("a record kills interference for good", "records compose at k = −1; full record = −1/k (4.4.2.3)", LAW),
    ("collapse", "sum only the paths through what the log has written (C3)", LAW),
    ("the future's lean", "seen only in hindsight; averages back to Born (C8)", LAW),
    ("odds = |amplitude|²", "forced by a mixing turn plus one assumption (3.3.1)", QM),
    ("energy balanced at each write", "only with a payer: a partner or a big reservoir (C4 to C6)", QM),
    ("which outcome gets written", "not supplied: the dice stay hidden (4.4.26)", OUT),
    ("when a write happens", "not supplied; Diósi–Penrose would set it from ħ and G (C7)", OUT),
]
fig, ax = plt.subplots(figsize=(12, 5.2)); ax.axis("off")
ax.set_xlim(0, 12); ax.set_ylim(-1.1, len(rows) + 0.8)
ax.text(0.15, len(rows) + 0.25, "piece of collapse", fontweight="bold"); ax.text(4.6, len(rows) + 0.25, "where it comes from", fontweight="bold")
for i, (a, b, col) in enumerate(rows):
    y = len(rows) - 1 - i
    ax.add_patch(FancyBboxPatch((0.05, y - 0.38), 11.9, 0.76, boxstyle="round,pad=0.02", fc=col, alpha=0.12, ec=col))
    ax.text(0.15, y, a, va="center", fontweight="bold", color=col); ax.text(4.6, y, b, va="center")
for j, (c, t) in enumerate(((LAW, "from the law"), (QM, "from the law plus a condition"), (OUT, "from outside the law"))):
    ax.add_patch(FancyBboxPatch((0.2 + 3.9 * j, -0.95), 0.3, 0.3, boxstyle="round,pad=0.02", fc=c, alpha=0.5, ec=c))
    ax.text(0.65 + 3.9 * j, -0.8, t, va="center")
ax.set_title("Collapse as the law writing a new entry: the bookkeeping fits, the dice and the clock don't come from the law",
             fontweight="bold")
fig.tight_layout(); fig.savefig("figures/cw1_ledger.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- cw2: collapse = paths through the record
H = G_["ring"](121); xs = np.arange(121); psi0 = G_["psi0"]
tgrid = np.linspace(0, 30, 121)
dens = np.array([np.abs(G_["evolve"](H, t) @ psi0) ** 2 for t in tgrid])
D3 = G_["C3_DATA"]
fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
ax = axs[0]
ax.imshow(dens, origin="lower", aspect="auto", extent=[0, 120, 0, 30], cmap="Blues")
ax.plot([30 + 2 * math.sin(0.9) * t for t in tgrid], tgrid, color=OUT, lw=1.2, ls="--", label="classical line x0 + v t")
ax.axhline(12, color=PAY, lw=1); ax.fill_betweenx([11.4, 12.6], 0, 51, color=PAY, alpha=0.35)
ax.text(2, 13.0, "t1: the log writes \"left side\"", color=PAY, fontweight="bold")
ax.axhline(30, color="k", lw=0.8); ax.text(2, 28.5, "t2: the next write", fontweight="bold")
ax.set_xlabel("place"); ax.set_ylabel("time"); ax.legend(loc="lower right", fontsize=8)
ax.set_title("A: all the paths, summed (shade = odds)", fontweight="bold")
ax = axs[1]
ax.plot(xs, D3["no_record"], color=GREY, lw=1.2, label="no record at t1: all paths, cross term kept")
ax.plot(xs, D3["odds_collapse"], color=OUT, lw=3, alpha=0.5, label="collapse at t1, then evolve")
ax.plot(xs, D3["odds_paths"], color=LAW, lw=1.2, ls="--", label="sum only paths through the record")
ax.set_xlim(20, 121); ax.set_xlabel("place at t2"); ax.set_ylabel("odds of the next write")
ax.legend(fontsize=8, loc="upper left")
ax.set_title(f"B: the two blue/red curves agree to {R['C3']['conditioning_err']:.0e}", fontweight="bold")
fig.suptitle("Collapse needs no extra event: it is the path sum restricted to what the log has already written (C3)",
             fontweight="bold")
fig.tight_layout(); fig.savefig("figures/cw2_paths_through_record.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- cw3: Feynman's weight is the law
fig, axs = plt.subplots(1, 3, figsize=(13, 4.0))
ax = axs[0]
rr = np.random.default_rng(3)
for _ in range(40):
    steps = rr.choice([-1, 0, 1], size=12); p = np.concatenate([[0], np.cumsum(steps)])
    ax.plot(p, np.arange(13), color=LAW, alpha=0.25)
ax.plot([0, 0], [0, 12], color=OUT, lw=2)
ax.set_xlabel("place"); ax.set_ylabel("step"); ax.set_title("A: every path, weight = product of lifts 1 + i·a", fontweight="bold")
ax.text(-5.5, 11, "each step: 1 + i·a_j\n(\"nothing\" + \"the step\")", fontsize=8)
ax = axs[1]
Ns = [10, 20, 40, 80, 160, 320]
ax.loglog(Ns, R["C1"]["naive_errors"], "o-", color=LAW, label="a_j = S/N (naive steps)")
ax.axhline(max(R["C1"]["worst_exact"], 1e-16), color=PAY, ls="--", label="a_j = (e^(i dS)−1)/i: exact")
ax.set_xlabel("steps N"); ax.set_ylabel("|lift of composite − e^(iS)|"); ax.legend(fontsize=8)
ax.set_title("B: composing by the law gives e^(iS)", fontweight="bold")
ax = axs[2]
ax.loglog([100, 200, 400, 800, 1600], R["C2"]["ring_errors"], "o-", color=LAW)
ax.set_xlabel("time steps N"); ax.set_ylabel("distance from exact e^(−iHt)")
ax.set_title(f"C: lattice path sum converges, slope {R['C2']['ring_slope']:.2f}", fontweight="bold")
fig.suptitle("Feynman's path weight is the law at k = i, and the action is the law's flat coordinate log(1 + k·a)/k",
             fontweight="bold")
fig.tight_layout(); fig.savefig("figures/cw3_feynman_is_the_law.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- cw4: popping in and out
out = G_["out"]; ts = G_["ts"]
fig, axs = plt.subplots(1, 2, figsize=(12, 4.0))
for ax, d, ttl in ((axs[0], 0.0, "A: start and end energies match"), (axs[1], 0.3, "B: end level 0.3 off")):
    ax.plot(ts, out[d]["Pf"], color=LAW, label="end level |f>")
    ax.plot(ts, out[d]["Pv"], color=OUT, label="\"virtual\" middle level |v>")
    ax.plot(ts, out[d]["E"] - out[d]["E"][0], color=PAY, ls="--", label="total energy change")
    ax.set_xlabel("time"); ax.set_ylabel("share"); ax.set_ylim(-0.05, 1.05); ax.legend(fontsize=8, loc="center right")
    ax.set_title(ttl, fontweight="bold")
fig.suptitle("\"Popping in and out\": the middle level is only ever ~1% full, the energy books never move, "
             "and the books must balance start to end", fontweight="bold")
fig.tight_layout(); fig.savefig("figures/cw4_popping.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- cw5: the write, its energy, its cost
fig, axs = plt.subplots(1, 4, figsize=(16, 4.0))
ax = axs[0]
vr = R["C4"]["visibility_rows"]; n = 3; row = vr[n - 1]
ax.bar(["before", "after\nthe write", "undo with\nall copies", "undo with\none missing"], row[1:],
       color=[GREY, OUT, PAY, OUT])
for j, v in enumerate(row[1:]): ax.text(j, v + 0.02, f"{v:.0f}", ha="center")
ax.set_ylim(0, 1.12)
ax.set_ylabel("interference visibility"); ax.set_title("A: an append, undoable only whole", fontweight="bold")
ax = axs[1]
wr = R["C5"]["way_rows"]; M = [r[0] for r in wr]
ax.loglog(M, [r[1] for r in wr], "o-", color=GREY, label="flat reservoir: 1/M")
ax.loglog(M, [r[2] for r in wr], "o-", color=LAW, label="best reservoir: ~1/M²")
ax.set_xlabel("reservoir size M (levels)"); ax.set_ylabel("chance the write is wrong"); ax.legend(fontsize=8)
ax.set_title("B: energy-exact write of X (WAY)", fontweight="bold")
ax = axs[2]
hits = np.arange(0, 21); per = 1 / (4 * 2.0 ** 2)
ax.plot(hits, per * hits, color=OUT, lw=2, label="system energy (both)")
ax.plot(hits, per * hits, color=OUT, ls=":", label="GRW total: rises, no payer")
ax.plot(hits, -per * hits, color=PAY, label="partner's energy (write)")
ax.plot(hits, 0 * hits, color=LAW, ls="--", label="write total: flat")
ax.set_xlabel("hits / writes"); ax.set_ylabel("energy change (ħ = m = 1)"); ax.legend(fontsize=7)
ax.set_title("C: GRW heats; a write with a payer doesn't", fontweight="bold")
ax = axs[3]
D7 = G_["C7_DATA"]
ax.loglog(D7["Rs"] * 1e6, D7["tau"], color=QM)
ax.axhline(1, color=GREY, ls="--"); ax.axvline(R["C7"]["R_for_1s_m"] * 1e6, color=GREY, ls="--")
ax.set_xlabel("radius (micron), displaced by its diameter"); ax.set_ylabel("Diósi–Penrose settle time τ (s)")
ax.set_title("D: a clock from ħ and G: τ = ħ/E_G", fontweight="bold")
fig.suptitle("A write can balance energy, but only if something pays; GRW's hits have no payer and heat matter slightly",
             fontweight="bold")
fig.tight_layout(); fig.savefig("figures/cw5_write_energy.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- cw6: the lean in hindsight
rr = np.random.default_rng(7); born, abl, avg = [], [], []
for _ in range(300):
    i_ = G_["rand_state"](); A = G_["rand_basis"](); F = G_["rand_basis"]()
    PA = [np.outer(a, a.conj()) for a in A]
    b = np.real(i_.conj() @ PA[0] @ i_); s = 0.0
    for f in F:
        amps = [abs(f.conj() @ P @ i_) ** 2 for P in PA]; pf = sum(amps)
        born.append(b); abl.append(amps[0] / pf); s += amps[0]
    avg.append((b, s))
fig, ax = plt.subplots(figsize=(6.2, 5.0))
ax.scatter(born, abl, s=6, color=GREY, alpha=0.5, label="sorted by the later outcome (ABL)")
ax.scatter([a for a, _ in avg], [c for _, c in avg], s=10, color=LAW, label="averaged over the later outcome")
ax.plot([0, 1], [0, 1], color=OUT, lw=1)
ax.set_xlabel("Born odds of the middle write"); ax.set_ylabel("odds of the middle write")
ax.legend(fontsize=8, loc="upper left")
ax.set_title("The future leans only in hindsight (C8)", fontweight="bold")
fig.tight_layout(); fig.savefig("figures/cw6_hindsight.png", dpi=130); plt.close(fig)
print("figures written")
