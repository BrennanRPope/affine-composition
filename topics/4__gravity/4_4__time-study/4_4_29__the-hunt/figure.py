# The clue grid picture for 4.4.29: the 30 best-ranked nouns against the riddle's clues. Rerun after render.py.
import csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
rows = list(csv.DictReader(open("candidates.csv", encoding="utf-8")))
CL = ["c1_coiled", "c2_extra_axis", "c3_pull", "c4_erase_costs", "c5_no_loop", "c6_written_once", "c7_origin_of_gravity",
      "c8_inverse_square", "c9_crowd_gravity", "o1_one_way"]
names = ["coiled or\ntwisted", "extra axis\n(phase)", "pull to the\nlikely path", "erasing it\ncosts energy",
         "doesn't close\ninto a loop", "written once,\ncell by cell", "makes\ngravity", "pull falls\nas 1/r²", "a crowd\nmakes gravity", "one way?\n(open)"]
for r in rows: r["met"] = sum(r[c] in "yg" for c in CL[:9])
rows.sort(key=lambda r: (-int(r["fit"]), -r["met"], r["id"]))
top = rows[:30]
val = {"n": 0, "?": 1, "y": 2, "g": 3}
M = np.array([[val[r[c]] for c in CL] for r in top])
fig, ax = plt.subplots(figsize=(11, 11))
ax.imshow(M, cmap=ListedColormap(["#f2f3f4", "#d6dbdf", "#5dade2", "#1a5276"]), vmin=0, vmax=3, aspect="auto")
ax.set_xticks(range(len(CL))); ax.set_xticklabels(names, fontsize=8)
ax.xaxis.tick_top()
ax.set_yticks(range(len(top)))
ax.set_yticklabels([f"{r['noun']}  [fit {r['fit']}]" + ("  (Brennan)" if r["brought_by"] == "Brennan" else "") for r in top], fontsize=8)
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        ax.text(j, i, {0: "", 1: "?", 2: "✓", 3: "✓+"}[M[i, j]], ha="center", va="center", fontsize=8,
                color="white" if M[i, j] >= 2 else "#555")
ax.axvline(8.5, color="k", lw=0.8)
ax.set_title("The riddle: 30 best-fitting suspects against the clues (dark = fits, ✓+ = could also give GR's corrections)\n"
             "No noun fits every clue: the coil family fits the first three, the horizon family fits the gravity clues",
             fontsize=10, pad=60)
fig.tight_layout(); fig.savefig("figures/ob1_clue_grid.png", dpi=130); plt.close(fig)
print("figure written")
