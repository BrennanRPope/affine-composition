"""3.3.3.3 figures: reads results.json and curves.npz written by checks.py. Run checks.py first."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
res = json.load(open(os.path.join(here, "results.json")))
cv = np.load(os.path.join(here, "curves.npz"))
fig, ax = plt.subplots(2, 2, figsize=(12.5, 9.5))

# 1. Size of the joint of two 2 x 2 cells under each rule
a = ax[0, 0]
dims = cv["t1_dims"]
labels = ["side by side\n(drop R2)", "order matters\n(drop R3): g on f's copy", "order matters (drop R3):\n16, but not a product",
          "all four demands\n(the product)"]
vals = [2 * 4, 4, 16, 16]
cols = ["#d9822b", "#a33", "#a33", "#2a7a3b"]
b = a.bar(range(4), vals, color=cols)
b[2].set_hatch("//"); b[2].set_edgecolor("white")
for i, v in enumerate(vals): a.text(i, v + 0.3, str(v), ha="center", fontsize=11)
a.set_xticks(range(4)); a.set_xticklabels(labels, fontsize=8.5)
a.set_ylabel("size of the joint (real dimension)")
a.set_title("1. Two 2 x 2 cells: only the four demands fix the joint's size\n"
            f"(drop R3: {np.sum(dims == 4)} of {len(dims)} random placements gave 4, the rest 16, and products\n"
            "stop multiplying like a product)", fontsize=10)
a.set_ylim(0, 19)

# 2. Double centraliser: placed anywhere, the other cell's room and the whole joint
a = ax[0, 1]
rows = res["T3_rows"]
seen = {}
for (n, m, c, full, centre) in rows:
    seen.setdefault((n * m) ** 2, []).append(f"{n} and {m}")
for x_, labs in seen.items():
    a.annotate(", ".join(labs), (x_, x_), textcoords="offset points", xytext=(6, -12), fontsize=8)
for (n, m, c, full, centre) in rows:
    a.scatter((n * m) ** 2, full, s=90, color="#2a7a3b", zorder=3)
    a.scatter(m * m, c, s=60, marker="s", color="#3b6ea5", zorder=3)
mx = 90
a.plot([0, mx], [0, mx], color="grey", lw=1, ls="--")
a.scatter([], [], s=90, color="#2a7a3b", label="joint spanned by f(A) x room   vs   n^2 m^2")
a.scatter([], [], s=60, marker="s", color="#3b6ea5", label="room left for the other cell   vs   m^2")
a.set_xlabel("what the tensor product predicts"); a.set_ylabel("measured (random placements)")
a.legend(fontsize=8.5, loc="upper left")
a.set_title("2. Put one matrix cell inside a joint any way at all: the room left\n"
            "for the other is exactly an m x m cell, and the two fill the joint as A (x) B", fontsize=10)

# 3. Complex cells split
a = ax[1, 0]
dimCC, centreCC, dimQQ, dimhalf = cv["t5"]
a.barh([2], [dimQQ], color="#999", height=0.55)
a.barh([1], [dimhalf], color="#2a7a3b", height=0.55)
a.barh([1], [dimQQ - dimhalf], left=[dimhalf], color="#d9822b", height=0.55)
a.text(dimQQ / 2, 2, f"real product of two qubit cells: {dimQQ}", ha="center", va="center", color="white", fontsize=10)
a.text(dimhalf / 2, 1, "iA = iB: M4(C), quantum\nmechanics' two-qubit product", ha="center", va="center", color="white", fontsize=9)
a.text(dimhalf + (dimQQ - dimhalf) / 2, 1, "iA = -iB: the\nconjugate pairing", ha="center", va="center", color="white", fontsize=9)
a.barh([0], [dimCC], color="#999", height=0.55)
a.text(dimCC + 1, 0, f"two complex numbers: size {dimCC}, centre {centreCC},\nsplits as (1 - iA iB)/2 + (1 + iA iB)/2",
       va="center", fontsize=9)
a.set_yticks([0, 1, 2]); a.set_yticklabels(["C (x) C", "its two halves", "M2(C) (x) M2(C)"], fontsize=9)
a.set_xlim(0, dimQQ + 2); a.set_xlabel("real dimension")
a.set_title("3. Complex cells are the one case with a choice: the real product splits in two.\n"
            "Sync of the quarter turn (C82) picks the green half", fontsize=10)

# 4. Joining vs entangling
a = ax[1, 1]
t = cv["t6_t"]; th = cv["t6_thread"]
a.plot(t, np.cos(t), color="#3b6ea5", lw=1.5, label="weight on joined slope 1 (x) 1   (cos t)")
a.plot(t, np.sin(t), color="#7a4ea5", lw=1.5, label="weight on joined slope Z (x) Z   (sin t)")
a.plot(t, th, color="#2a7a3b", lw=3, label="thread left on |++>   (= |sin 2t|)")
a.set_xticks([0, np.pi / 8, np.pi / 4, 3 * np.pi / 8, np.pi / 2]); a.set_xticklabels(["0", "pi/8", "pi/4", "3pi/8", "pi/2"])
a.set_xlabel("t in the turn  cos t (1 x 1) - i sin t (Z x Z)")
a.set_ylim(-0.02, 1.08); a.legend(fontsize=8.5, loc="lower center")
a.set_title("4. A single joined slope never ties a thread (0.4.4, T4). A sum of two does,\n"
            "and only while both weights are nonzero: the lift joins, the sum entangles", fontsize=10)

fig.suptitle("3.3.3.3  Is the product (axiom 7) forced by the operation?", fontsize=13)
fig.tight_layout(rect=[0, 0, 1, 0.97])
os.makedirs(os.path.join(here, "figures"), exist_ok=True)
fig.savefig(os.path.join(here, "figures", "pf1_product_forced.png"), dpi=110)
print("wrote figures/pf1_product_forced.png")

# ---------------------------------------------------------------------------------------------------------------
# Round 2: deriving the two readings
fig2, bx = plt.subplots(1, 2, figsize=(12.5, 4.8))
a = bx[0]
sp = cv["t8_span"]; room = cv["t8_room"]
names = ["clock alone\n(phases)", "rulers alone\n(SU(2) turns)", "clock and rulers\n(the frame)"]
x = np.arange(3)
a.bar(x - 0.2, sp, width=0.4, color=["#999", "#999", "#2a7a3b"], label="share of A's values the re-zeros reach (of 8)")
a2 = a.twinx()
a2.bar(x + 0.2, room[:3], width=0.4, color=["#e8c7a0", "#e8c7a0", "#9fcca9"], edgecolor="#555",
       label="room left for B (real dimension)")
a2.axhline(room[3], color="#2a7a3b", ls="--", lw=1)
a2.text(-0.45, room[3] + 3, f"room that commutes with all of A: {int(room[3])}", fontsize=8, ha="left", color="#2a7a3b")
for i in range(3):
    a.text(i - 0.2, sp[i] + 0.15, str(int(sp[i])), ha="center", fontsize=10)
    a2.text(i + 0.2, room[i] + 2, str(int(room[i])), ha="center", fontsize=10)
a.set_xticks(x); a.set_xticklabels(names, fontsize=9); a.set_ylim(0, 10); a2.set_ylim(0, 150)
a.set_ylabel("re-zeros' reach in A (solid bars)"); a2.set_ylabel("room left for B (pale bars)")
a.set_title("5. No order between cells, from local frames: B can't see A's re-zeros.\n"
            "Only the whole frame (clock and rulers) reaches every value of A, so only\n"
            "then is B's room exactly what commutes with A", fontsize=10)

a = bx[1]
d = cv["t9_dials"]
floor = 1e-16
a.semilogy(d, np.maximum(cv["t9_emb"], floor), "o-", color="#2a7a3b", lw=2.5, label="the product's placement a -> a (x) 1")
a.semilogy(d, np.maximum(cv["t9_det"], floor), "s--", color="#a33", label="det map, set for dial 0.7")
a.semilogy(d, np.maximum(cv["t9_keep"], floor), "^:", color="#d9822b", label="a -> diag(a, det part): keeps every value")
a.axvline(0.7, color="grey", lw=0.8)
a.set_xlabel("dial k"); a.set_ylabel("how badly the map carries the operation on dial k")
a.legend(fontsize=8.5, loc="center left")
a.set_title("6. Linearity is the same as not depending on the dial: the maps that\n"
            "carry the operation but don't add each work on one dial only", fontsize=10)
fig2.suptitle("3.3.3.3, round 2: where the two readings come from", fontsize=12)
fig2.tight_layout(rect=[0, 0, 1, 0.94])
fig2.savefig(os.path.join(here, "figures", "pf2_readings.png"), dpi=110)
print("wrote figures/pf2_readings.png")
