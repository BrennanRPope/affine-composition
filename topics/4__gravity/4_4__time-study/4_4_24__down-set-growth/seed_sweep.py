"""The heavy sweep behind Step 7 (about 30 s; the quick checks are in checks_seed.py).

1. Seed as a number: the law writer x <- a o_k x mod 2^w, for state sizes w = 8 .. 64, read for 2^14 .. 2^22 bits,
   five seeds each.  Which (w, length) pass the six-test battery?
2. The same writers driving transitive percolation (n = 30, p = 1/4, 300 causal sets): which state sizes can the
   causal-set statistics tell from the reference?
3. Seed as switches: s = 0 .. 6 switches spell a word of law pieces, state starts at 0.  Every configuration is run,
   for two good pieces (mod 2^64, 2^24, 2^16) and for a good piece with a dial-0 piece (the counter x + a).

Writes seed_sweep.json and figures/ps4_how_big_a_seed.png.
"""
import json
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seedlib as S

t0 = time.time()
WS = [8, 10, 12, 14, 16, 18, 20, 22, 24, 28, 32, 48, 64]
LOGN = [14, 16, 18, 20, 22]
SEEDS = [12345, 2718281, 3141592, 1618033, 1414213]

grid = {}
for w in WS:
    for ln in LOGN:
        grid[f"{w},{ln}"] = sum(S.battery_pass(S.law_lcg(w, sd, 1 << ln))[0] for sd in SEEDS) / len(SEEDS)
refpass = {ln: sum(S.battery_pass(S.reference(f"ref{sd}".encode(), 1 << ln))[0] for sd in SEEDS) / len(SEEDS)
           for ln in LOGN}
print(f"grid done {time.time() - t0:.1f} s")

n, SETS = 30, 300
need = n * (n - 1) * SETS
ref = S.grow(S.reference(b"ref", need), n, SETS)
causal = {}
for w in WS:
    causal[w] = [S.ensemble_p(S.grow(S.law_lcg(w, sd, need), n, SETS), ref) for sd in SEEDS[:3]]
causal["square"] = [S.ensemble_p(S.grow(S.law_square(sd, need), n, SETS), ref) for sd in SEEDS[:3]]
causal["reference"] = [S.ensemble_p(S.grow(S.reference(f"r{sd}".encode(), need), n, SETS), ref) for sd in SEEDS[:3]]
print(f"causal done {time.time() - t0:.1f} s")

good = list(S.PIECES)
switches = {}
for label, pieces, w in [("two multiplying pieces, 64-bit state", good, 64),
                         ("two multiplying pieces, 24-bit state", good, 24),
                         ("two multiplying pieces, 16-bit state", good, 16),
                         ("a multiplying piece and a dial-0 counter, 64-bit state", [good[0], (1, S.MMIX_A)], 64)]:
    S.PIECES = pieces
    row = {}
    for s in range(7):
        res = [S.battery_pass(S.law_switches(s, c, 1 << 20, w=w))[0] for c in range(1 << s)]
        row[s] = [sum(res), len(res)]
    switches[label] = row
S.PIECES = good
print(f"switches done {time.time() - t0:.1f} s")

out = {"battery_pass_fraction": grid, "reference_pass_fraction": refpass,
       "causal_set_p": {str(k): v for k, v in causal.items()}, "switches_pass": switches,
       "settings": {"seeds": SEEDS, "n": n, "sets": SETS, "p": 0.25, "alpha": 1e-3}}
json.dump(out, open("seed_sweep.json", "w"), indent=1)

# ---------- figure ----------
fig, ax = plt.subplots(1, 3, figsize=(16, 5.2), gridspec_kw={"width_ratios": [1.25, 1, 1]})
A = np.array([[grid[f"{w},{ln}"] for ln in LOGN] for w in WS])
im = ax[0].imshow(A, origin="lower", aspect="auto", cmap="RdYlGn", vmin=0, vmax=1)
ax[0].set_xticks(range(len(LOGN)), [f"2^{ln}" for ln in LOGN])
ax[0].set_yticks(range(len(WS)), WS)
ax[0].set_xlabel("bits read from the writer")
ax[0].set_ylabel("seed size w (bits of state)")
ys = [np.interp(ln, WS, range(len(WS))) for ln in LOGN]
ax[0].plot(range(len(LOGN)), ys, "k--", lw=1.5, label="w = log2(bits read): the writer has come round once")
ax[0].legend(loc="upper left", fontsize=8)
ax[0].set_title("A. Seed as a number: share of 5 seeds passing\nall six tests (green = no test tells it from random)")
fig.colorbar(im, ax=ax[0], fraction=0.04)

ws_c = WS
med = [np.median(causal[w]) for w in ws_c]
ax[1].semilogy(range(len(ws_c)), np.maximum(med, 1e-6), "o-", color="tab:blue", label="law writer (median of 3 seeds)")
ax[1].axhline(np.median(causal["reference"]), color="gray", ls=":", label="another reference stream")
ax[1].axhline(np.median(causal["square"]), color="tab:purple", ls="--", label="law squaring, 32-bit seed")
ax[1].axhline(0.01, color="red", lw=1, label="rejection line p = 0.01")
ax[1].set_xticks(range(len(ws_c)), ws_c)
ax[1].set_xlabel("seed size w (bits of state)")
ax[1].set_ylabel("p that its causal sets match the reference")
ax[1].set_ylim(1e-6, 2)
ax[1].set_title("B. Grown causal sets (n = 30, 300 sets):\nonly the 8-bit seed is caught every time")
ax[1].legend(fontsize=8, loc="lower right")

labels = list(switches)
cols = ["tab:green", "tab:olive", "tab:red", "tab:orange"]
for lab, c in zip(labels, cols):
    frac = [switches[lab][s][0] / switches[lab][s][1] for s in range(7)]
    ax[2].plot(range(7), frac, "o-", color=c, label=lab)
ax[2].set_xlabel("number of switches s (2^s configurations, no number seed)")
ax[2].set_ylabel("share of configurations passing all six tests")
ax[2].set_ylim(-0.05, 1.08)
ax[2].set_title("C. Seed as switches: passing depends on the pieces\nand the state, not on how many switches")
ax[2].legend(fontsize=7.5, loc="center right")
fig.tight_layout()
fig.savefig("figures/ps4_how_big_a_seed.png", dpi=120)
print(f"done {time.time() - t0:.1f} s")
