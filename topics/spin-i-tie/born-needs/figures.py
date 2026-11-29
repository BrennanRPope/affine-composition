# DRAFT figure for round 20 (born-needs). Reads results.json. Run: python3 -I figures.py
import json, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
R = json.load(open("results.json"))
fig, ax = plt.subplots(1, 3, figsize=(16, 5.2), gridspec_kw={"width_ratios": [1.15, 1.15, 0.9]})
qs = [1.0, 1.5, 2.0, 3.0, 4.0]
def line(a, d, lab, c, m, ls="-"):
    a.plot(qs, [max(d[str(q)], 1e-16) for q in qs], ls, color=c, marker=m, label=lab, lw=2, ms=7)
a = ax[0]
line(a, R["N1_diag_axis"], "one axis, phases only", "#2a9d8f", "o")
line(a, R["N2_law_one_flip"], "the law's one complex XOR step", "#e76f51", "s")
line(a, R["N3_tilted_pairs"]["30"], "two axes at 30° (no anticommuting)", "#6a4c93", "^", "--")
line(a, R["N4_real_rotation"], "real turn, no i", "#264653", "D", ":")
a.set_yscale("log"); a.set_ylim(1e-16, 3); a.axvline(2, color="gray", ls=":", lw=1)
a.set_xlabel("power q in odds = |amplitude|^q"); a.set_ylabel("worst drift of total odds")
a.set_title("A. Any turn that mixes the readings picks q = 2", fontsize=11)
a.legend(fontsize=8.5, loc="center right")
b = ax[1]
deg = R["N5_curve_deg"]
for q, c in [("1.0", "#e76f51"), ("3.0", "#6a4c93"), ("4.0", "#264653")]:
    b.plot(deg, R["N5_curve"][q], color=c, lw=2, label=f"q = {float(q):g}")
for z in [0, 90, 180]: b.axvline(z, color="gray", ls=":", lw=1)
b.set_xlabel("turn angle (degrees)"); b.set_ylabel("worst drift of total odds")
b.set_xticks([0, 45, 90, 135, 180])
b.set_title("B. For q ≠ 2 only 'no mix' and 'swap' keep odds", fontsize=11)
b.legend(fontsize=9)
c = ax[2]; c.axis("off"); c.set_title("C. What each piece needs", fontsize=11)
rows = [("", "Born square", "i"), ("one mixing turn", "enough", "not enough"), ("two axes", "not needed", "needed"),
        ("anticommuting sign", "not needed", "needed"), ("a third flip", "not needed", "needed"),
        ("complex numbers", "not needed", "the result")]
for r, (k, u, v) in enumerate(rows):
    y = 0.86 - r*0.13; w = "bold" if r == 0 else "normal"
    c.text(0.0, y, k, fontsize=10, weight=w); c.text(0.52, y, u, fontsize=10, weight=w, color="#e76f51" if r else "k")
    c.text(0.82, y, v, fontsize=10, weight=w, color="#6a4c93" if r else "k")
c.text(0.0, 0.03, "The square is cheaper than i.", fontsize=10, style="italic")
fig.suptitle("DRAFT · Round 20: the Born square needs only one turn that mixes the readings", fontsize=13)
fig.tight_layout(rect=[0, 0, 1, 0.94]); fig.savefig("figures/bn20_needs.png", dpi=130)
