"""Two pictures for 0.4.5.3 from results.json (run checks.py first)."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

d = json.load(open("results.json"))
o = d["onset"]; k = np.array(o["k"])
fig, ax = plt.subplots(figsize=(6.4, 4.4))
for (name, col, p) in (("generic SU(6)", "#2f6fb3", 3), ("SU(5), cubic = 0", "#e07b39", 5), ("SU(7), cubic = quintic = 0", "#2f9e5b", 7)):
    ax.loglog(k, o[name], color=col, lw=2, label=f"{name}: starts like k^{p}")
ax.set_xlabel("dial k"); ax.set_ylabel("how far the lift is off SU(n) (phase of det, radians)")
ax.set_title("The law's miss on SU(n) starts at the first odd Casimir that isn't 0")
ax.legend(frameon=False, fontsize=9); ax.grid(alpha=0.3, which="both")
fig.tight_layout(); fig.savefig("figures/1-onset.png", dpi=130)

fig, ax = plt.subplots(figsize=(6.4, 4.4))
cm = plt.get_cmap("viridis")
for i, row in enumerate(d["nudge"]):
    ax.plot(row["eps"], row["miss"], color=cm(i / 6), lw=2, label=f"SU({row['n']})")
ax.set_xlabel("how far the eigenvalues are pushed off +- pairs")
ax.set_ylabel("miss off SU(n) at k = 0.7 (radians)")
ax.set_title("Zero miss exactly on the +- spectra (so(n), sp(n/2) directions)")
ax.legend(frameon=False, fontsize=9, ncol=2); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("figures/2-symmetric-spectrum.png", dpi=130)
