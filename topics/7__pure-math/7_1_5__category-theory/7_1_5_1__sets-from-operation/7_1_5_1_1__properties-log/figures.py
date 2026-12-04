"""Pictures for page 7.1.5.1.1, properties first and Russell's paradox in the log.

Run: python3 figures.py   (writes figures/pl1_log.png)
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ORANGE, BLUE, GREEN, RED, PALE = "#e08a2c", "#3b78c2", "#3a9a4f", "#c23b3b", "#eeeeee"


def cell(ax, x, y, c, txt=None, ec="white"):
    ax.add_patch(Rectangle((x, y), 1, 1, fc=c, ec=ec, lw=1.5))
    if txt:
        ax.text(x + .5, y + .5, txt, ha="center", va="center", fontsize=8)


def main():
    fig, axs = plt.subplots(1, 3, figsize=(14, 5.2))
    n = 6
    # some properties: entry j's test on earlier entries (made up, any tests work)
    tests = {1: set(), 2: {0}, 3: {0, 1}, 4: {1, 2}, 5: set(range(5))}  # 5 = Russell
    # 1. the log: membership only below the diagonal
    ax = axs[0]
    for j in range(n):
        for i in range(n):
            y = n - 1 - j
            if i < j:
                cell(ax, i, y, GREEN if i in tests.get(j, set()) else PALE)
            elif i == j:
                cell(ax, i, y, "white", "×", ec="#999999")
            else:
                cell(ax, i, y, "white", ec="#dddddd")
        ax.text(-0.3, n - 1 - j + .5, f"entry {j}" + (" (Russell)" if j == 5 else ""),
                ha="right", va="center", fontsize=8)
    for i in range(n):
        ax.text(i + .5, n + .2, str(i), ha="center", fontsize=8)
    ax.text(n / 2, -0.4, "a property may only test entries already written\n"
            "(green = member). Nothing on or above the diagonal:\n"
            "no entry contains itself. Russell's entry, 'not a\n"
            "member of itself', simply collects everything before it",
            ha="center", va="top", fontsize=8.5)
    ax.set_title("1. The append-only log", fontsize=10)
    ax.set_xlim(-2.6, n + .3); ax.set_ylim(-2.8, n + .8)

    # 2. naive: tests may look anywhere; the diagonal flips
    ax = axs[1]
    m = 5
    import random
    random.seed(3)
    grid = [[random.random() < .45 for _ in range(m)] for _ in range(m)]
    for j in range(m):
        for i in range(m):
            y = m - j
            cell(ax, i, y, GREEN if grid[j][i] else PALE,
                 "" if i != j else ("yes" if grid[j][i] else "no"))
    for i in range(m):
        flip = not grid[i][i]
        cell(ax, i, 0, GREEN if flip else PALE, "yes" if flip else "no", ec=RED)
    ax.add_patch(Rectangle((0, 0), m, 1, fill=False, ec=RED, lw=2))
    ax.text(-0.3, .5, "Russell's row", ha="right", va="center", fontsize=8, color=RED)
    ax.text(m / 2, -0.4, "if tests may look at every entry, Russell's row must\n"
            "flip the diagonal, so it differs from every row,\n"
            "its own included: it cannot be an entry (Cantor's\n"
            "diagonal). The log's rule removes the diagonal",
            ha="center", va="top", fontsize=8.5)
    ax.set_title("2. Without the rule: the paradox", fontsize=10)
    ax.set_xlim(-2.6, m + .3); ax.set_ylim(-2.8, m + 1.8)

    # 3. relational division
    ax = axs[2]
    A, B = ["a", "b", "c"], ["x", "y"]
    for r, a in enumerate(A):
        for c, b in enumerate(B):
            cell(ax, c, 3 - r, ORANGE, f"({a},{b})")
    ax.text(1, 4.3, "A × B", ha="center", fontsize=9)
    ax.annotate("", xy=(3.4, 2.5), xytext=(2.3, 2.5),
                arrowprops=dict(arrowstyle="->", lw=1.5))
    ax.text(2.85, 2.8, "÷ B", ha="center", fontsize=9)
    for r, a in enumerate(A):
        cell(ax, 3.6, 3 - r, BLUE, a)
    ax.text(4.1, 4.3, "A", ha="center", fontsize=9)
    ax.text(2.4, 0.6, "Codd's division keeps the a that pair with every b\n"
            "in B: dividing a product by a nonempty factor gives\n"
            "the other factor back, one row per shared property.\n"
            "with pointed sets, sizes give the operation's undo",
            ha="center", va="top", fontsize=8.5)
    ax.set_title("3. Division by a shared property", fontsize=10)
    ax.set_xlim(-0.5, 5.2); ax.set_ylim(-1.6, 4.8)
    for ax in axs:
        ax.set_aspect("equal"); ax.axis("off")
    fig.tight_layout()
    fig.savefig("figures/pl1_log.png", dpi=130)
    print("wrote figures/pl1_log.png")


if __name__ == "__main__":
    main()
