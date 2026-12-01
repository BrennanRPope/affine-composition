# Pictures for 4.4.28.1: the gravity clock, the helix's second axis, and the tight coil. Reruns checks.py (~6 s).
import math, runpy, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
G_ = runpy.run_path("checks.py"); R = G_["R"]
LAW, OUT, QM, PAY, GREY = "#2471a3", "#c0392b", "#7d3c98", "#1e8449", "#7f8c8d"

# ---------------------------------------------------------------- cc1: the tight coil (Cornu spiral)
yy, S_of = G_["yy"], G_["S_of"]; dy = yy[1] - yy[0]
fig, axs = plt.subplots(2, 3, figsize=(13, 7.4), gridspec_kw={"height_ratios": [1.3, 1]})
for i, (hb, col) in enumerate(zip([0.1, 0.02, 0.004], [GREY, QM, LAW])):
    ax = axs[0, i]
    w = np.exp(1j * S_of(yy) / hb) * np.exp(-((yy - 0.5) / 2.0) ** 8)
    cs = np.cumsum(w) * dy / math.sqrt(hb)
    near = np.abs(yy - 0.5) < 2 * math.sqrt(hb / 2)
    ax.plot(cs.real, cs.imag, color=col, lw=0.8)
    ax.plot(cs.real[near], cs.imag[near], color=OUT, lw=2.4)
    ax.annotate("", xy=(cs.real[-1], cs.imag[-1]), xytext=(cs.real[0], cs.imag[0]),
                arrowprops=dict(arrowstyle="->", color="k", lw=1.5))
    ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(f"ħ = {hb:g}: adding the arrows route by route")
    ax = axs[1, i]
    sel = np.abs(yy - 0.5) < 1.2
    ax.plot(yy[sel], np.cos(S_of(yy[sel]) / hb), color=col, lw=0.6)
    ax.axvspan(0.5 - 2 * math.sqrt(hb / 2), 0.5 + 2 * math.sqrt(hb / 2), color=OUT, alpha=0.15)
    ax.set_xlabel("middle point of the route"); ax.set_yticks([-1, 0, 1])
    ax.set_title("the coil from the side: " + ("loose" if hb > 0.05 else "tighter" if hb > 0.01 else "tightest"), fontsize=9)
axs[1, 0].set_ylabel("arrow's real part")
fig.text(0.01, 0.005, "Top: each tiny step is one route's arrow e^{iS/ħ} (the action's helix read mod 2π); red = routes near least action, "
         "black = the total (rescaled by √ħ, so the shape stays the same).\nBottom: the band that adds up (red) narrows like √ħ.",
         fontsize=9)
fig.suptitle("Your tight coil: arrows from fast-changing routes wind round and cancel; the routes near least action line up and carry the sum",
             fontweight="bold", fontsize=11)
fig.tight_layout(rect=(0, 0.05, 1, 1)); fig.savefig("figures/cc1_tight_coil.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- cc2: the pull = sine of the phase gap
fig, axs = plt.subplots(1, 2, figsize=(12, 4.2))
D, W = 1.3, 0.9
ts = np.linspace(0, 6, 601)
Hm = np.array([[D / 2, W / 2], [W / 2, -D / 2]], complex); ev, V = np.linalg.eigh(Hm)
psi0 = np.array([math.cos(0.4), math.sin(0.4) * np.exp(0.7j)])
ps = np.array([(V * np.exp(-1j * ev * t)) @ (V.conj().T @ psi0) for t in ts])
P0 = np.abs(ps[:, 0]) ** 2
pred = W * np.abs(ps[:, 0]) * np.abs(ps[:, 1]) * np.sin(np.angle(ps[:, 1]) - np.angle(ps[:, 0]))
axs[0].plot(ts, np.gradient(P0, ts), color=LAW, lw=3, alpha=0.5, label="how fast the odds of reading 0 change")
axs[0].plot(ts, pred, "--", color=OUT, label="second axis × |a||b| × sin(phase gap)")
axs[0].axhline(0, color=GREY, lw=0.6)
axs[0].set_xlabel("time"); axs[0].legend(fontsize=8, loc="lower left")
axs[0].set_title("between two readings: the second axis pulls, the phase gap steers")
jj = np.arange(G_["L"]); pm0, pm1 = G_["ev_r"](0.0), G_["ev_r"](10.0)
axs[1].fill_between(jj, np.abs(pm0) ** 2, color=GREY, alpha=0.4, label="odds at t = 0")
axs[1].fill_between(jj, np.abs(pm1) ** 2, color=LAW, alpha=0.4, label="odds at t = 10")
ax2 = axs[1].twinx(); ax2.plot(jj, np.angle(pm1), color=QM, lw=0.6); ax2.set_ylabel("phase at t = 10", color=QM)
ax2.spines["top"].set_visible(False)
axs[1].set_xlim(30, 140); axs[1].set_xlabel("place"); axs[1].legend(fontsize=8, loc="upper right")
axs[1].set_title("between places: same formula, the odds ride the winding")
fig.suptitle("The pull of probability has one formula: flow = (link) × |a| × |b| × sin(phase gap)", fontweight="bold")
fig.tight_layout(); fig.savefig("figures/cc2_pull_formula.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- cc3: helix closes vs helix tightens
fig = plt.figure(figsize=(12, 4.4))
ax = fig.add_subplot(1, 2, 1, projection="3d")
ts_, xh, yh, zh = G_["run_helix"](12.0, 0.5, T=5.0)
ax.plot(xh, yh, ts_, color=LAW, lw=1)
ax.set_xlabel("cross term (re)"); ax.set_ylabel("cross term (im)"); ax.set_zlabel("time")
ax.set_title("Diósi–Penrose: the circle closes at E_G/ħ;\nthe winding rate and the odds don't matter", fontsize=10)
ax = fig.add_subplot(1, 2, 2)
r8 = R["D8"]
labels = ["Diósi–Penrose\n(any T, any g)", "time dilation\n300 K", "time dilation\n1 K", "time dilation\n300 K, g/1000"]
vals = [r8["tau_dp"], r8["tau_pikovski_300K"], r8["tau_pikovski_1K"], r8["tau_pikovski_lowg"]]
ax.bar(labels, vals, color=[OUT, PAY, PAY, PAY], alpha=0.7); ax.set_yscale("log")
ax.set_ylabel("seconds to settle")
ax.set_title("0.5 μm silica sphere split by its diameter:\ntwo different kinds of settling", fontsize=10)
for i, v in enumerate(vals): ax.text(i, v * 1.4, f"{v:.2g} s", ha="center", fontsize=9)
fig.tight_layout(); fig.savefig("figures/cc3_helix_settling.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- cc4: where must the mass sit? cell vs the bound
hbar, Gn, m_n, lP = G_["hbar"], G_["G"], G_["m_n"], G_["lP"]
R0 = np.logspace(-36, -6, 200)
heat = hbar * Gn * m_n / (4 * math.sqrt(math.pi) * R0 ** 3)
fig, ax = plt.subplots(figsize=(9, 4.4))
ax.loglog(R0, heat, color=LAW)
ax.axvspan(1e-36, 0.54e-10, color=OUT, alpha=0.08)
ax.axvline(0.54e-10, color=OUT, ls="--"); ax.text(0.7e-10, 1e10, "Gran Sasso bound\n(Donadi et al. 2021)", color=OUT, fontsize=9)
for x_, t_ in [(lP, "one Planck cell"), (1.2e-15, "a nucleus")]:
    ax.plot(x_, hbar * Gn * m_n / (4 * math.sqrt(math.pi) * x_ ** 3), "o", color=QM)
    ax.text(x_ * 3, hbar * Gn * m_n / (4 * math.sqrt(math.pi) * x_ ** 3), t_, color=QM, fontsize=9)
ax.text(1e-33, 1e-30, "ruled out: matter would glow", color=OUT, fontsize=9)
ax.set_xlabel("how widely each nucleon's mass is smeared, R0 (m)"); ax.set_ylabel("heating per nucleon (W)")
ax.set_title("Penrose's clock fits the log's cell exactly, but the mass can't sit on one cell: it needs ~3×10²⁴ cells", fontsize=10)
fig.tight_layout(); fig.savefig("figures/cc4_cell_vs_bound.png", dpi=130); plt.close(fig)
print("figures written")
