"""DRAFT drawing: the time helix as the law's own chain (Nov 28, 2026).
Each dot is the previous dot composed with one fixed step a by the law  x o a = x + a + k*x*a.  At k = i the dots stay exactly
1/|k| from -1/k, so carried along in time they wind round the straight line through -1/k: that line is the helix's axis.
The script asserts both facts before drawing."""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt

law = lambda x, a, k: x + a + k*x*a
steps_per_turn, turns = 24, 3
phi = 2*np.pi/steps_per_turn                       # phase per step, E*dt/hbar

def chain(theta, n):
    k = np.exp(1j*theta)
    a = (np.exp(-k*phi) - 1)/k                     # one step: lift 1 + k a = exp(-k E dt / hbar)
    xs = [0j]
    for _ in range(n): xs.append(law(xs[-1], a, k))
    return k, a, np.array(xs)

k, a, A = chain(np.pi/2, steps_per_turn*turns)
ctr = -1/k
dist = np.abs(A - ctr)
assert np.allclose(dist, 1/abs(k), atol=1e-12)                       # every dot is 1/|k| from -1/k
assert np.allclose(1 + k*A, np.exp(-k*phi*np.arange(len(A))), atol=1e-12)   # the chain is the one equation
assert abs(A[steps_per_turn]) < 1e-12                                # one full turn returns to the identity 0

fig = plt.figure(figsize=(17, 7.5))
# A: the helix in 3D, axis = -1/k carried along time
ax = fig.add_axes([0.0, 0.02, 0.62, 0.88], projection="3d")
t = np.arange(len(A))/steps_per_turn            # time in units of one turn h/E
ax.plot(A.real, t, A.imag, color="#c2185b", lw=1.4, alpha=0.6)
ax.scatter(A.real, t, A.imag, color="#c2185b", s=14)
ax.plot([ctr.real]*2, [0, turns], [ctr.imag]*2, color="#2e7d32", lw=3, ls="--")
ax.text(ctr.real, turns + 0.25, ctr.imag + 0.25, "axis: the point −1/k,\ncarried along in time", color="#2e7d32", fontsize=11)
# radius at t = 0
ax.plot([ctr.real, A[0].real], [0, 0], [ctr.imag, A[0].imag], color="#ef6c00", lw=2)
ax.text(0.08, -0.1, 0.5, "radius 1/|k|", color="#ef6c00", fontsize=10)
# one law step highlighted
j = 6
ax.plot(A[j:j+2].real, t[j:j+2], A[j:j+2].imag, color="#1565c0", lw=4)
ax.text(A[j].real - 0.9, t[j], A[j].imag + 0.25, "one law step:\nx  →  x ∘ a", color="#1565c0", fontsize=10)
ax.scatter([0], [0], [0], color="k", s=40); ax.text(0.1, 0, -0.25, "start: identity 0", fontsize=9)
ax.scatter([0], [1], [0], color="k", s=40); ax.plot([0, 0], [1, 1], [0, 2.1], color="grey", lw=0.8, ls=":"); ax.text(0.05, 1, 2.2, "back to 0 after one turn = h/E\n(h/mc² for a mass at rest)", fontsize=9)
ax.set_xlabel("Re A", labelpad=4); ax.set_ylabel("time (turns, each h/E)", labelpad=12); ax.set_zlabel("Im A", labelpad=4)
ax.set_xticks([-1, 0, 1]); ax.set_zticks([0, 1, 2]); ax.set_yticks([0, 1, 2, 3])
ax.view_init(elev=18, azim=-62); ax.set_box_aspect((1, 3.0, 1), zoom=1.15)
ax.set_title("A. The time helix: the law's chain at k = i (24 steps per turn, 3 turns)", fontsize=11)
# B: looking down the axis, the chain circles -1/k; and what tilting k does
ax2 = fig.add_axes([0.66, 0.1, 0.32, 0.75])
for th, col, lab in [(np.pi/2, "#c2185b", "θ = 90° (k = i): circles −1/k forever"),
                     (np.pi/3, "#7b1fa2", "θ = 60°: spirals in"),
                     (np.pi/12, "#1565c0", "θ = 15°: falls in (Wick side)")]:
    kk, aa, B = chain(th, steps_per_turn*turns)
    # shift so every chain's -1/k sits at the same place for comparison: plot (B + 1/kk) * kk = lift - ... use lift plane
    L = 1 + kk*B                                  # the lift; -1/k is where L = 0
    ax2.plot(L.real, L.imag, "o-", ms=2.5, lw=1, color=col, label=lab)
ax2.plot(0, 0, "*", ms=16, color="#2e7d32"); ax2.text(0.06, 0.06, "−1/k  (lift 0)", color="#2e7d32", fontsize=10)
ax2.plot(1, 0, "ko"); ax2.text(1.04, 0.05, "identity", fontsize=9)
ax2.set_aspect("equal"); ax2.set_xlim(-1.3, 1.5); ax2.set_ylim(-1.3, 1.3)
ax2.set_xlabel("Re (1 + kA)"); ax2.set_ylabel("Im (1 + kA)")
ax2.legend(fontsize=8, loc="lower left")
ax2.set_title("B. Looking down the axis (lift plane):\nthe same chain for three settings of k", fontsize=11)
fig.suptitle("DRAFT · The time helix as the law's own chain: each dot is the last one ∘ a; at k = i every dot stays 1/|k| from −1/k, "
             "so the chain winds round −1/k", fontsize=11)
fig.savefig("figures/th1_time_helix_chain.png", dpi=130)
print("max |dist - 1/|k|| =", float(np.max(np.abs(dist - 1/abs(k)))), " turns:", turns, " steps:", len(A) - 1)
