"""4.4.29.25 figure: the price of the cell budget. Reads pictures.npz and results.json from checks.py."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
P = np.load("pictures.npz"); R = json.load(open("results.json"))
fig, ax = plt.subplots(2, 3, figsize=(17, 10.5))
fig.suptitle("Root Composition 4.4.29.25: the price of the cell budget (the field as a market, the cells as players)",
             fontsize=14, weight="bold")

# 1. the supply budget's price is the clock offset
a = ax[0, 0]; lam = P["T1_lam_slice"]; n = lam.shape[0]
im = a.imshow(np.log10(lam + 1e-6), cmap="magma", origin="lower")
a.set_title("1. Price of one more unit of supply, cell by cell\n(log scale): it is each cell's clock offset", fontsize=10)
a.set_xticks([]); a.set_yticks([]); plt.colorbar(im, ax=a, fraction=0.046, label="log10 price")
ins = a.inset_axes([0.58, 0.58, 0.4, 0.38]); prof = P["T1_prof"]; rr = np.arange(len(prof))
ins.plot(rr[1:], prof[1:], "o", ms=3, color="orange", label="price")
ins.plot(rr[1:], 1/(4*np.pi*rr[1:]), "w--", lw=1, label="Newton 1/4πr")
ins.set_facecolor("#222"); ins.tick_params(colors="w", labelsize=6); ins.legend(fontsize=6, labelcolor="w", facecolor="#222")
ins.set_xlabel("r", color="w", fontsize=6)

# 2. price of energy = clock rate, measured
a = ax[0, 1]
e = np.array(R["T1"]["energy_price"])
a.plot(e[:, 1], e[:, 0], "o", ms=9, color="tab:blue", label="lattice: price of one more unit of energy")
lo, hi = e.min() - 3e-4, 1 + 1e-4; a.plot([lo, hi], [lo, hi], "k--", lw=1, label="price = clock rate 1 + Φ")
a.set_xlabel("clock rate at that cell"); a.set_ylabel("price, in units of energy far away")
a.set_title("2. The price of energy at a cell is its clock rate\n(gravitational redshift, measured)", fontsize=10)
a.legend(fontsize=8, loc="upper left")
txt = ("Measured, same thing:\n"
       "Pound–Rebka tower 22.5 m: 1 + 2.46×10⁻¹⁵\n   (Pound–Snider 1965: 0.999 ± 0.008 of it)\n"
       f"GPS orbit: clocks fast {R['T1']['gps_us_per_day']:.1f} μs/day\n"
       "Gravity Probe A 1976: to 1 part in 10⁴")
a.text(0.98, 0.04, txt, transform=a.transAxes, ha="right", va="bottom", fontsize=8,
       bbox=dict(boxstyle="round", fc="#eef6ff", ec="tab:blue"))

# 3. the frame budget's price
a = ax[0, 2]; push = P["T2_push"]; m = push.shape[0]
a.imshow(push, cmap="Greens", origin="lower", vmin=-0.05, vmax=0.35)
a.set_title("3. Frame budget (rate × length = 1): price is zero in empty space,\n= the push on the rulers where something pushes",
            fontsize=10)
a.plot([m//2], [m//2], "k*", ms=12); a.text(m//2 + 0.7, m//2 - 1.6, "mass: price 0", fontsize=8)
ys, xs = np.nonzero(push > 0.01); a.text(xs.max() + 0.7, ys.mean(), "push 0.3\nprice 0.3", fontsize=8, va="center", color="darkgreen")
a.set_xticks([]); a.set_yticks([])
ins = a.inset_axes([0.08, 0.08, 0.42, 0.3]); r = P["T2b_r"]
ins.plot(r, P["T2b_budget"], color="purple", label="rate×length")
ins.plot(r, P["T2b_price"]/P["T2b_price"].max(), color="darkgreen", ls="--", label="price ρ+p (scaled)")
ins.axvline(r[-1], color="k", lw=0.6); ins.set_xlim(0, r[-1]*1.25); ins.plot([r[-1], r[-1]*1.25], [1, 1], color="purple")
ins.plot([r[-1], r[-1]*1.25], [0, 0], color="darkgreen", ls="--")
ins.set_title("dense star: the budget leaks at ρ + p = Ts + μn", fontsize=7)
ins.tick_params(labelsize=6); ins.legend(fontsize=6, loc="center right")

# 4. local prices of heat, neighbours only
a = ax[1, 0]; N = P["T3_N"]; x = np.arange(len(N))
a.plot(x, P["T3_E0"], color="0.7", lw=1, label="start (random)")
a.plot(x, P["T3_Ea"], color="tab:red", label="rule 'same local temperature'")
a.plot(x, P["T3_Eb"], color="tab:green", lw=2, label="rule 'same temperature × clock rate'")
a.plot(x, P["T3_Eb"]*N, color="tab:green", ls=":", label="temperature × clock rate (one price)")
a.set_xlabel("cell (top of the well → bottom)"); a.set_ylabel("local temperature")
a.set_title("4. Local prices, neighbours only (your hunch): prices differ by place,\nand agree only once read on the far clock (Tolman)",
            fontsize=10)
a.legend(fontsize=7, loc="upper left")
a.text(0.98, 0.04, f"entropy: same local T {R['T3']['S_naive']:.3f}\nTolman {R['T3']['S_tolman']:.3f} = the most possible\n"
       f"same-local-T trades that lowered entropy: {R['T3']['entropy_drops_naive']}", transform=a.transAxes,
       ha="right", va="bottom", fontsize=7.5, bbox=dict(boxstyle="round", fc="white", ec="0.6"))

# 5. news travels: the light cone of a price
a = ax[1, 1]; st = P["T4_steady"]; c = st.shape[0]//2
for t, col in ((10, "tab:blue"), (30, "tab:orange"), (80, "tab:green"), (240, "tab:red")):
    a.semilogy(np.arange(c+1), np.maximum(P[f"T4_avg_{t}"][c, c:], 1e-12), color=col, label=f"averaging only, t = {t}")
    if t <= 60: a.axvline(t, color=col, lw=0.6, ls=":")
w = P["T4_wave_120"][c, c:]; a.semilogy(np.arange(c+1), np.maximum(w, 1e-12), "k-", lw=2, label="with momentum (wave), t = 60")
a.semilogy(np.arange(c+1), st[c, c:], "k--", lw=1, label="settled (Newton)")
a.set_ylim(1e-6, 1); a.set_xlabel("distance from the new supply (cells)"); a.set_ylabel("price change")
a.set_title("5. News of a price travels one cell per tick: nothing beyond the front moves\n(dotted lines); behind it, prices settle to 1/r",
            fontsize=10)
a.legend(fontsize=7, loc="lower left")

# 6. what can't settle (loops) and game theory
a = ax[1, 2]
res = P["T5_resid"]; im = a.imshow(res, cmap="Blues", origin="lower")
a.set_title("6. Left after all local trading: the turn held round one loop\n(mispricing around it, a whirl); and the field as a game", fontsize=10)
a.set_xticks([]); a.set_yticks([])
ins = a.inset_axes([0.6, 0.6, 0.38, 0.36]); gp = P["T6_gap"]
ins.plot(gp[:, 0], gp[:, 1], "o-", color="tab:red")
ins.set_xlabel("one-sidedness a", fontsize=6); ins.set_ylabel("Nash vs field", fontsize=6)
ins.set_title("game: Nash = field at a = 0", fontsize=6.5); ins.tick_params(labelsize=6)
fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig("figures/bp1_budget_price.png", dpi=110)
print("wrote figures/bp1_budget_price.png")
