"""Draws the Lie map from lie_map.tsv. Run: python3 figures.py (matplotlib)."""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Patch

rows = {r["id"]: r for r in csv.DictReader(open("lie_map.tsv", encoding="utf-8"), delimiter="\t")}
COL = {"T": "#2f9e5b", "Tp": "#a9dcb9", "N": "#e07b39", "Np": "#f6c7a2", "B": "#f2df8a", "U": "#ffffff"}
TXT = {"T": "white", "N": "white"}
LAB = {"T": "tied in: a check or Lean proof shows the law there", "Tp": "tied by pattern: a general result covers it, not run at this size",
       "N": "bounded: checked, and the law's construction fails (kept)", "Np": "bounded by pattern: a cited theorem says it fails",
       "B": "brushed: named or computed, no law result", "U": "untouched: nothing in the repo"}


def box(ax, x, y, w, h, rid, label=None, fs=9):
    s = rows[rid]["status"]
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.08", fc=COL[s],
                                ec="#b0302a" if s == "U" else "#555", lw=2.2 if s == "U" else 0.8, ls="--" if s == "U" else "-"))
    ax.text(x + w / 2, y + h / 2, label or rows[rid]["name"], ha="center", va="center", fontsize=fs, color=TXT.get(s, "#222"))


def legend(ax, y):
    ax.legend(handles=[Patch(fc=COL[k], ec="#b0302a" if k == "U" else "#555", ls="--" if k == "U" else "-", label=LAB[k]) for k in COL],
              loc="upper center", bbox_to_anchor=(0.5, y), ncol=2, fontsize=8.5, frameon=False)


# ---- figure 1: the compact simple algebras, by family and rank
fig, ax = plt.subplots(figsize=(12, 6.2))
fam = [("A", "A: su(n+1)\nunitary"), ("B", "B: so(2n+1)\nodd rotations"), ("C", "C: sp(n)\nsymplectic"), ("D", "D: so(2n)\neven rotations")]
for i, (f, name) in enumerate(fam):
    y = 4 - i
    ax.text(-0.15, y + 0.4, name, ha="right", va="center", fontsize=10)
    for n in range(1, 9):
        rid = f"{f}{n}"
        if rid in rows:
            box(ax, n - 0.45, y, 0.9, 0.8, rid)
        else:
            ax.text(n, y + 0.4, "(abelian so(2))", ha="center", va="center", fontsize=7.5, color="#999")
ax.text(-0.15, 0.4, "exceptional", ha="right", va="center", fontsize=10)
for rid, n in [("G2", 2), ("F4", 4), ("E6", 6), ("E7", 7), ("E8", 8)]:
    box(ax, n - 0.45, 0, 0.9, 0.8, rid, fs=11)
for n in range(1, 9):
    ax.text(n, 5.0, f"rank {n}", ha="center", fontsize=9, color="#555")
ax.text(4.5, 5.45, "Where the law has gone among the compact simple Lie algebras", ha="center", fontsize=13, weight="bold")
ax.set_xlim(-1.9, 8.7); ax.set_ylim(-1.6, 5.7); ax.axis("off")
legend(ax, 0.07)
fig.savefig("figures/1-compact-families.png", dpi=150, bbox_inches="tight"); plt.close(fig)

# ---- figure 2: physics' real forms and the inhomogeneous side
fig, ax = plt.subplots(figsize=(13.5, 7.2))
lines = [
    ("kinematical\n(the s dial and\ncurvature)", [("so14", "de Sitter\nso(1,4)"), ("so23", "anti-de Sitter\nso(2,3)"), ("poin", "Poincaré\niso(1,3)"),
                                              ("gal", "Galilei"), ("barg", "Bargmann"), ("nh", "Newton–Hooke"), ("carr", "Carroll")]),
    ("signatures", [("sl2R", "so(2,1)=sl(2,R)"), ("so22", "so(2,2)"), ("so13", "Lorentz\nso(1,3)=sl(2,C)"), ("so15", "so(1,5)\n=sl(2,H)"),
                    ("so19", "so(1,9)\n=sl(2,O)"), ("so24", "conformal\nso(2,4)")]),
    ("matrix and\nsymplectic", [("gln", "gl(n)"), ("un", "u(n)"), ("sp4R", "sp(4,R)"), ("sp2nR", "sp(2n,R)\nn ≥ 3"), ("sl3R", "sl(3,R)"), ("su21", "su(2,1)\nsu(3,1)"),
                                ("slnR", "sl(n,R)\nn ≥ 4"), ("supq", "su(p,q)\np+q ≥ 5")]),
    ("solvable,\nnilpotent,\nEuclidean", [("aff1", "ax+b\naff(1)"), ("an3", "an(3)\nκ-Poincaré"), ("heis", "Heisenberg"), ("iso2", "iso(2)"),
                                         ("iso3", "iso(3)"), ("kac", "Kac–Moody\nVirasoro")]),
]
for i, (name, items) in enumerate(lines):
    y = 3 - i
    ax.text(-0.25, y + 0.4, name, ha="right", va="center", fontsize=10)
    for j, (rid, lab) in enumerate(items):
        box(ax, j * 1.45, y, 1.3, 0.8, rid, lab, fs=8.5)
for a, b in [(1, 2), (2, 3)]:   # contractions: (A)dS -> Poincaré -> Galilei
    ax.annotate("", xy=(b * 1.45 - 0.02, 3.4), xytext=(a * 1.45 + 1.32, 3.4), arrowprops=dict(arrowstyle="->", color="#333"))
ax.text(3.0, 4.35, "contraction: curvature → 0, then 1/c² → 0 (the s dial)", ha="center", fontsize=8.5, color="#333")
ax.text(5.2, 4.75, "Physics' real forms and the non-semisimple side", ha="center", fontsize=13, weight="bold")
ax.set_xlim(-2.0, 11.7); ax.set_ylim(-1.9, 5.0); ax.axis("off")
legend(ax, 0.09)
fig.savefig("figures/2-physics-forms.png", dpi=150, bbox_inches="tight"); plt.close(fig)
print("wrote 2 figures")
