import json, math, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
r = json.load(open("results.json"))
fig, ax = plt.subplots(1, 2, figsize=(14, 5.6))
a = ax[0]
for w in (-2, -1, 1, 2):
    for h, col in ((w, "#3b6ea5"), (-w, "#4a9a5b")):
        a.plot(w, h, "o", ms=14 if abs(w) == 2 else 11, color=col, alpha=.85)
a.plot([-2.5, 2.5], [-2.5, 2.5], color="#3b6ea5", lw=1, ls=":"); a.plot([-2.5, 2.5], [2.5, -2.5], color="#4a9a5b", lw=1, ls=":")
a.plot(0, 0, "s", ms=18, color="#d1813a")
a.annotate("edge labels\nw = 0, h = 0", xy=(0, 0), xytext=(-2.55, 0.35), fontsize=9.5,
           arrowprops=dict(arrowstyle="->", color="#d1813a"))
a.plot([], [], "o", color="#3b6ea5", label="one hand: h = +w"); a.plot([], [], "o", color="#4a9a5b", label="other hand: h = -w")
a.plot([], [], "s", color="#d1813a", label="gauge edge labels (field through the horizon)")
a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), fontsize=9, frameon=False)
a.axhline(0, color="#ccc", lw=.8); a.axvline(0, color="#ccc", lw=.8)
a.set_xlim(-2.7, 2.9); a.set_ylim(-2.8, 2.7); a.set_xlabel("winding w (time helix)"); a.set_ylabel("twist h (about the horizon line)")
a.set_title("(a) Edge pieces sit at the center: they never wind,\nso the 2 winding states per step stay 2 (E1 to E3)", fontsize=11)
b = ax[1]; b.axvspan(2.3, 36.1, color="#cfe0f3", label="LIGO-Virgo range (Laghi 2021)")
o = r["alpha_options"]; marks = [("*", 20, "#4a9a5b"), ("D", 10, "#d1813a"), ("^", 10, "#b54a4a")]
for (k, v), (m, s, c) in zip(o.items(), marks): b.plot([v], [0.5], m, ms=s, color=c, label=f"{k}: {v:.2f}")
b.set_xscale("log"); b.set_xlim(1, 50); b.set_ylim(0, 1); b.set_yticks([]); b.set_xlabel("area step alpha (Planck areas)")
b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), fontsize=9, frameon=False)
b.set_title("(b) But if edge labels count in the entropy,\nthe step grows: 2.77 -> 5.55 for a 2-valued label (E5)", fontsize=11)
fig.suptitle("Do the gauge edge pieces change the count of 2?  Not the winding count; maybe the step   (DRAFT)", fontsize=13, weight="bold")
fig.tight_layout(); fig.savefig("figures/ep1_edge_pieces.png", dpi=130, bbox_inches="tight")
