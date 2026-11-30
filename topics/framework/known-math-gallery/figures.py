# Pictures for the known-math gallery. Writes figures/*.png. Run: python3 figures.py
import math, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

BLUE, ORANGE, GREY, RED = "#2b6cb0", "#dd6b20", "#888888", "#c53030"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
circ = lambda a, b, k: a + b + k*a*b

# ---- Figure 1: Doppler and redshift stacking
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
x = np.linspace(0, 6, 1200)
for i, (s, lab, col) in enumerate([(1.0, "sent", GREY), (1.5, "after the galaxy's motion: ×1.5  (z₁ = 0.5)", BLUE),
                                   (1.8, "after the expansion too: ×1.5 × 1.2 = ×1.8  (z = 0.8)", ORANGE)]):
    ax[0].plot(x, 2.6*(2-i) + 0.9*np.sin(2*np.pi*x/s), color=col, lw=2)
    ax[0].text(0, 2.6*(2-i) + 1.15, lab, color=col, fontsize=9)
ax[0].set_yticks([]); ax[0].set_xlabel("distance along the light ray")
ax[0].set_title("Two stretches multiply: z = 0.5 ∘₁ 0.2 = 0.5 + 0.2 + 0.5·0.2 = 0.8\n(plain adding would say 0.7)", fontsize=10)
ax[0].spines["left"].set_visible(False)
z1 = np.linspace(-1.5, 2, 50)
for z2, col in [(-0.5, GREY), (0, "#555"), (0.2, BLUE), (1.0, ORANGE), (2.0, RED)]:
    ax[1].plot(z1, circ(z1, z2, 1), color=col, lw=1.8, label=f"then a second shift z₂ = {z2:g}")
ax[1].plot([-1], [-1], "ko", ms=8); ax[1].annotate("the wall −1/k = −1:\nevery line passes here", (-1, -1), (-0.2, -2.6),
                                                   arrowprops=dict(arrowstyle="->"), fontsize=9)
ax[1].set_xlabel("first shift z₁"); ax[1].set_ylabel("total shift z₁ ∘₁ z₂"); ax[1].set_ylim(-3.5, 6)
ax[1].axhline(0, color="#ddd", lw=0.8); ax[1].axvline(0, color="#ddd", lw=0.8)
ax[1].legend(fontsize=8, frameon=False, loc="upper left")
ax[1].set_title("Every stacking line meets at −1. Read in frequency,\n−1 is zero frequency: light from a horizon stays there", fontsize=10)
fig.suptitle("Fits as is, 1: Doppler and redshift shifts stack by the law at k = 1 (known physics)", fontweight="bold")
fig.tight_layout(); fig.savefig("figures/fig1-doppler-stacking.png", dpi=130); plt.close(fig)

# ---- Figure 2: the other fits
fig, ax = plt.subplots(1, 3, figsize=(13, 4.2))
a = ax[0]
a.bar([0, 1], [10, 20], color=GREY); a.bar([2.4], [30], color=GREY, alpha=0.5); a.bar([3.4], [30], color=BLUE); a.bar([3.4], [2], bottom=30, color=ORANGE)
a.set_xticks([0, 1, 2.4, 3.4]); a.set_xticklabels(["+10%", "+20%", "plain sum", "the law"])
a.text(3.4, 33, "+32%\n(the 2% is\nk·ab = 0.1·0.2)", ha="center", fontsize=8.5, color=ORANGE)
a.set_ylim(0, 44); a.set_ylabel("growth, %"); a.set_title("2. Compound growth, k = 1\nwall: −100%, nothing comes back", fontsize=10)
a = ax[1]; p, q = 1/6, 1/6
a.add_patch(Rectangle((0, 0), 1, 1, fc="#f2f2f2", ec="k"))
a.add_patch(Rectangle((0, 0), p, 1, fc=BLUE, alpha=0.6)); a.add_patch(Rectangle((0, 0), 1, q, fc=BLUE, alpha=0.6))
a.add_patch(Rectangle((0, 0), p, q, fc=ORANGE))
a.text(p/2, 0.6, "first die\nshows 6", ha="center", fontsize=8.5, rotation=90)
a.text(0.6, q/2, "second die shows 6", ha="center", va="center", fontsize=8.5)
a.text(0.58, 0.6, "1/6 + 1/6 − 1/36\n= 11/36\n(the corner, orange,\nwas counted twice)", ha="center", fontsize=9)
a.set_xlim(-0.02, 1.02); a.set_ylim(-0.02, 1.02); a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([])
a.set_title("3. At least one of two chances, k = −1\nwall: 1, a sure thing absorbs", fontsize=10)
a = ax[2]
pA, pB = np.array([1/2, 1/3, 1/6]), np.array([1/4, 3/4])
qs = np.linspace(0.3, 3, 120)
T = lambda ps, q: (1 - np.sum(ps**q))/(q - 1) if abs(q-1) > 1e-9 else -np.sum(ps*np.log(ps))
SA = np.array([T(pA, q) for q in qs]); SB = np.array([T(pB, q) for q in qs])
SAB = np.array([T(np.outer(pA, pB).ravel(), q) for q in qs])
a.plot(qs, SAB, color=BLUE, lw=3, label="entropy of both systems together")
a.plot(qs, SA + SB + (1 - qs)*SA*SB, "--", color=ORANGE, lw=2, label="S_A ∘ₖ S_B with k = 1 − q")
a.plot(qs, SA + SB, ":", color=GREY, lw=2, label="plain sum (right only at q = 1, Shannon)")
a.set_xlabel("Tsallis index q"); a.set_ylabel("entropy"); a.legend(fontsize=8, frameon=False)
a.set_title("4. Tsallis entropy of independent systems\nk = 1 − q (Tsallis 1988)", fontsize=10)
fig.suptitle("Fits as is: real inputs, the law at its k, the textbook answer", fontweight="bold")
fig.tight_layout(); fig.savefig("figures/fig2-other-fits.png", dpi=130); plt.close(fig)

# ---- Figure 3: the misses
fig, ax = plt.subplots(2, 2, figsize=(11.5, 8.4))
a = ax[0, 0]; u = np.linspace(0, 0.99, 200)
a.plot(u, 2*u, ":", color=GREY, lw=2, label="plain sum u + u (passes light speed)")
a.plot(u, u + u - 0.8*u*u, "--", color=ORANGE, lw=2, label="one k on raw speeds (k = −0.8 fits ½c ⊕ ½c, drifts elsewhere)")
a.plot(u, 2*u/(1 + u*u), color=BLUE, lw=3, label="relativity: (u + u)/(1 + u²)")
a.axhline(1, color=RED, lw=0.8); a.text(0.02, 1.03, "light speed", color=RED, fontsize=8.5)
a.set_xlabel("speed u (units of c), added to itself"); a.set_ylabel("combined speed"); a.set_ylim(0, 1.5)
a.legend(fontsize=8, frameon=False, loc="lower right")
a.set_title("5. Velocity addition: misses on raw speeds; fits after\nd = (1+u)/(1−u) − 1, or with the repo's second dial", fontsize=10)
a = ax[0, 1]
for xx, f in [(0, 10), (5, 20), (10, 25)]:
    a.add_patch(Rectangle((xx-0.3, -2), 0.6, 4, fc=BLUE, alpha=0.5)); a.text(xx, 2.3, f"f = {f} cm", ha="center", fontsize=8.5)
a.annotate("", (5, -2.6), (0, -2.6), arrowprops=dict(arrowstyle="<->")); a.text(2.5, -3.2, "g", ha="center")
a.annotate("", (10, -2.6), (5, -2.6), arrowprops=dict(arrowstyle="<->")); a.text(7.5, -3.2, "g", ha="center")
a.annotate("", (10, -4.0), (0, -4.0), arrowprops=dict(arrowstyle="<->", color=ORANGE)); a.text(5, -4.6, "lens 1 to lens 3: 2g, but one k only knows g", ha="center", color=ORANGE, fontsize=9)
a.text(5, 3.6, "two lenses: P₁ ∘₋g P₂ exactly (Gullstrand).  Three: off by g·P₁P₃", ha="center", fontsize=9)
a.set_xlim(-2, 12); a.set_ylim(-5.2, 4.4); a.axis("off")
a.set_title("6. Lenses: k is the gap. Fits for two, misses at three;\nrepair: weight each pair by its own distance", fontsize=10)
a = ax[1, 0]
def rot(axis, ang):
    c, s = math.cos(ang), math.sin(ang); x, y, z = axis
    return np.array([[c+x*x*(1-c), x*y*(1-c)-z*s, x*z*(1-c)+y*s], [y*x*(1-c)+z*s, c+y*y*(1-c), y*z*(1-c)-x*s], [z*x*(1-c)-y*s, z*y*(1-c)+x*s, c+z*z*(1-c)]])
Rx, Ry = rot((1, 0, 0), math.pi/2), rot((0, 1, 0), math.pi/2)
F = np.array([[0, 0, 0], [0, 1, 0], [0, 1, 0], [0.6, 1, 0], [0, 0.5, 0], [0.4, 0.5, 0]]).T  # an "F"
proj = lambda P: (P[0] + 0.55*P[2], P[1] + 0.35*P[2])      # oblique view so depth shows
for i, (M, lab, col, off) in enumerate([(np.eye(3), "start", GREY, 0), (Ry @ Rx, "turn about x, then y", BLUE, 2.4), (Rx @ Ry, "turn about y, then x", ORANGE, 4.8)]):
    for ax_end in ([0.8, 0, 0], [0, 0.8, 0], [0, 0, 0.8]):
        e = proj(np.array(ax_end, float)); a.plot([off, off + e[0]], [0, e[1]], color="#ddd", lw=1)
    P = M @ F; X2, Y2 = proj(P)
    for j in (0, 2, 4): a.plot(X2[j:j+2] + off, Y2[j:j+2], color=col, lw=3)
    a.text(off + 0.3, -1.5, lab, ha="center", color=col, fontsize=8.5)
a.set_aspect("equal"); a.axis("off"); a.set_xlim(-1.2, 6.2); a.set_ylim(-1.8, 1.5)
a.set_title("7. Turns in 3D: order matters, but numbers under the law commute.\nRepair: the same law on quaternions (drawn in 3D)", fontsize=10)
a = ax[1, 1]; a.axis("off")
a.text(0.5, 0.92, "8. Averaging: the order of pooling changes the answer", ha="center", fontsize=10, fontweight="bold")
a.text(0.22, 0.7, "average(2, 4) = 3\nthen with 9:  6", ha="center", fontsize=11, color=BLUE)
a.text(0.78, 0.7, "average(4, 9) = 6.5\nthen with 2:  4.25", ha="center", fontsize=11, color=ORANGE)
a.text(0.5, 0.42, "true mean of 2, 4, 9:  5", ha="center", fontsize=12)
a.text(0.5, 0.18, "the law is always associative, so it can't be averaging.\nRepair: carry a count beside the total, (total, count),\nadd those plainly (k = 0), divide at the end: 15/3 = 5 in any order",
       ha="center", fontsize=9.5, color="#333")
fig.suptitle("Doesn't fit as is: each miss and the repair that makes it fit", fontweight="bold")
fig.tight_layout(); fig.savefig("figures/fig3-misses.png", dpi=130); plt.close(fig)
print("wrote 3 figures")
