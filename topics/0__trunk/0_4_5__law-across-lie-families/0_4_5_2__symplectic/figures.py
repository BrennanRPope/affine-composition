# Figures for 0.4.5.2, the law on the symplectic family. Self-contained (numpy, matplotlib). Run: python3 -I figures.py
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
C = {"ok": "#2a9d8f", "bad": "#e76f51", "u": "#6a4c93", "k": "#264653", "wall": "#d62828", "g": "#8d99ae"}
def cay(A, k): I = np.eye(len(A)); return (I + k * A) @ np.linalg.inv(I - k * A)

# ---- 1: sp(2) = sl(2) as Minkowski 3-space: the cone of shears, the wall hyperboloids --------------
fig = plt.figure(figsize=(15, 5.6))
a = fig.add_subplot(1, 2, 1, projection="3d")
th, r = np.linspace(0, 2 * np.pi, 60), np.linspace(-2.2, 2.2, 30)
T, Rr = np.meshgrid(th, r)
a.plot_surface(Rr * np.cos(T), Rr * np.sin(T), Rr, color=C["g"], alpha=0.25, lw=0)          # cone a²+u²=v²
for kk, col in [(1.0, C["wall"]), (0.6, "#f4a261")]:
    vv = np.linspace(-2.2, 2.2, 30); T2, V = np.meshgrid(th, vv); rad = np.sqrt(1 / kk**2 + V**2)
    a.plot_wireframe(rad * np.cos(T2), rad * np.sin(T2), V, color=col, lw=0.5, alpha=0.6, rstride=3, cstride=4)
a.plot([0, 0], [0, 0], [-2.2, 2.2], color=C["ok"], lw=3)
a.text(0, 0, 2.4, "turns (elliptic)\nno wall", color=C["ok"], fontsize=9, ha="center")
a.text(2.3, 0, 0, "squeezes\n(hyperbolic)", color=C["u"], fontsize=9)
a.set_xlabel("a"); a.set_ylabel("u"); a.set_zlabel("v")
a.set_title("A. The law's home in sp(2): A = [[a, u+v], [u−v, −a]].\nGrey cone = shears (det A = 0); "
            "red k = 1, orange k = 0.6:\nthe wall det(I ± kA) = 0 is the hyperboloid a² + u² − v² = 1/k²", fontsize=10)
b = fig.add_subplot(1, 2, 2)
w = 1.0; kk = np.linspace(0, 4, 400)
b.plot(kk, kk * w, color=C["g"], ls="--", label="k·ω (the exponential's angle)")
b.plot(kk, 2 * np.arctan(kk * w), color=C["ok"], lw=2.5, label="2·arctan(kω): Cayley of a turn")
b.plot(kk, 2 * kk * w, color=C["u"], ls=":", label="2kω: Cayley of a shear is exact (I + 2kA)")
b.axhline(np.pi, color="k", lw=0.6); b.text(3.0, np.pi + 0.1, "half turn, reached only as k → ∞", fontsize=8)
b.set_xlabel("dial k"); b.set_ylabel("how far the slope moves (radians, or shear amount)"); b.set_ylim(0, 6)
b.legend(fontsize=9, loc="upper left"); b.set_title("B. Turns bend (arctan never reaches a half turn),\nshears go straight, squeezes hit the wall at k = 1/λ", fontsize=10)
fig.tight_layout(); fig.savefig("figures/1-sp2-as-minkowski-space.png", dpi=110); plt.close(fig)

# ---- 2: the law as an integrator: Euler, implicit Euler, midpoint (= Cayley) ---------------------
fig, ax = plt.subplots(1, 3, figsize=(15, 5))
A = np.array([[0, 1.], [-1, 0]]); h = 0.3; x0 = np.array([1., 0])
steps = {"explicit Euler = bare lift I + hA": (np.eye(2) + h * A, C["bad"]),
         "implicit Euler = slope of undo(−hA)": (np.linalg.inv(np.eye(2) - h * A), C["u"]),
         "midpoint = Cayley, k = h/2": (cay(A, h / 2), C["ok"])}
for name, (M, col) in steps.items():
    xs = [x0]
    for _ in range(40): xs.append(M @ xs[-1])
    xs = np.array(xs); ax[0].plot(xs[:, 0], xs[:, 1], "o-", ms=3, lw=1, color=col, label=name)
t = np.linspace(0, 2 * np.pi, 200); ax[0].plot(np.cos(t), np.sin(t), color="k", lw=0.6)
ax[0].set_aspect("equal"); ax[0].set_xlabel("position q"); ax[0].set_ylabel("momentum p"); ax[0].legend(fontsize=8, loc="lower left")
ax[0].set_title("A. A spring, 40 steps of h = 0.3. The bare lift spirals out,\nits law-undo spirals in, their law-composite stays on the circle", fontsize=10)
n = np.arange(0, 41)
for name, (M, col) in steps.items():
    E = [np.linalg.norm(np.linalg.matrix_power(M, j) @ x0) ** 2 / 2 for j in n]
    ax[1].semilogy(n, E, color=col, lw=2, label=name.split(" =")[0])
ax[1].set_xlabel("step"); ax[1].set_ylabel("energy (start 0.5)"); ax[1].legend(fontsize=9)
ax[1].set_title("B. Energy: ×(1 + h²) per step, ÷(1 + h²) per step, exact.\nThe bare lift's miss k²·det A is the energy leak", fontsize=10)
lam = 1.5; hh = np.linspace(0.01, 3, 600)
d = [np.linalg.det(np.eye(2) - x / 2 * np.array([[0, 1], [lam**2, 0]])) for x in hh]
ax[2].plot(hh, d, color=C["k"], lw=2); ax[2].axhline(0, color="k", lw=0.6)
ax[2].axvline(2 / lam, color=C["wall"], lw=2); ax[2].text(2 / lam + 0.05, 0.6, "wall: h = 2/λ\n(k = h/2 = 1/λ)", color=C["wall"])
ax[2].set_xlabel("step size h"); ax[2].set_ylabel("det(I − (h/2)A)")
ax[2].set_title("C. Balancing a broom (inverted pendulum, λ = 1.5):\nthe midpoint solve breaks exactly at the law's wall", fontsize=10)
fig.tight_layout(); fig.savefig("figures/2-the-law-as-an-integrator.png", dpi=110); plt.close(fig)

# ---- 3: Heisenberg: the law's commutator is k × area; and the s dial from sp(2) to Heisenberg ----
fig, ax = plt.subplots(1, 2, figsize=(14, 5.4))
v, w_ = np.array([1.6, 0.3]), np.array([0.5, 1.2]); k = 0.7
P = np.array([[0, 0], v, v + w_, w_, [0, 0]])
ax[0].fill(P[:, 0], P[:, 1], color=C["ok"], alpha=0.25)
for (p, q, lab) in [((0, 0), v, "v"), (v, v + w_, "w"), (v + w_, w_, "−v"), (w_, (0, 0), "−w")]:
    ax[0].annotate("", q, p, arrowprops=dict(arrowstyle="->", lw=2, color=C["k"]))
    ax[0].text(*(np.add(p, q) / 2 + np.array([0.05, -0.12])), lab, fontsize=11)
area = v[0] * w_[1] - v[1] * w_[0]
ax[0].text(0.55, 0.62, f"area ω(v,w) = {area:.2f}", fontsize=10)
ax[0].text(-0.2, 1.75, f"go round the loop with the law on Heisenberg matrices:\n"
           f"you come back to the same (q, p), shifted up the\ncentral axis by k·ω(v,w) = {k * area:.2f}  (k = 0: no shift)", fontsize=9.5)
ax[0].set_xlim(-0.3, 2.4); ax[0].set_ylim(-0.3, 2.3); ax[0].set_aspect("equal"); ax[0].set_xlabel("q"); ax[0].set_ylabel("p")
ax[0].set_title("A. N = [[0,x,z],[0,0,y],[0,0,0]]: the law N₁ + N₂ + k·N₁N₂ is the Heisenberg group.\n"
                "Its commutator is k times the symplectic area: k plays ℏ, and there is no wall", fontsize=10)
s = np.linspace(-1, 1, 201)
ax[1].plot(s, 2 * s, color=C["u"], lw=2, label="[H, E] = 2s·E  (and [H, F] = −2s·F)")
ax[1].plot(s, np.ones_like(s), color=C["ok"], lw=2, label="[E, F] = H  (stays)")
ax[1].axvline(0, color=C["wall"], lw=2)
ax[1].text(0.03, -1.6, "s = 0: Heisenberg\n(H central, the ℏ direction)", color=C["wall"])
ax[1].text(0.45, 1.3, "s > 0: sp(2)", fontsize=11); ax[1].text(-0.9, 1.3, "s < 0: sp(2) again", fontsize=11)
ax[1].set_xlabel("dial s = ε²  (E, F scaled by ε, H by ε²)"); ax[1].set_ylabel("structure constant"); ax[1].legend(fontsize=9, loc="lower right")
ax[1].set_title("B. The s dial on sp(2): two stops, not three. Both signs give sp(2);\n"
                "only s = 0 is new (the rotation algebra's dial had three)", fontsize=10)
fig.tight_layout(); fig.savefig("figures/3-heisenberg-and-the-s-dial.png", dpi=110); plt.close(fig)

# ---- 4: where the wall sits in sp(4): eigenvalue types ------------------------------------------
fig, ax = plt.subplots(figsize=(7.5, 6.5)); k = 0.7
ax.axhline(0, color="k", lw=0.5); ax.axvline(0, color="k", lw=0.5)
ax.plot([0, 0], [1.2, -1.2], "o", color=C["ok"], ms=11, label="elliptic pair ±iω: a turn, never at the wall")
ax.plot([1.3, -1.3], [0, 0], "s", color=C["u"], ms=11, label="hyperbolic pair ±λ: a squeeze, at the wall when λ = 1/k")
q = np.array([[0.8, 1.1], [0.8, -1.1], [-0.8, 1.1], [-0.8, -1.1]])
ax.plot(q[:, 0], q[:, 1], "D", color="#f4a261", ms=10, label="quartet ±α ± iβ (sp(4) and up): never at the wall")
ax.plot([1 / k, -1 / k], [0, 0], "x", color=C["wall"], ms=16, mew=3, label=f"the wall for k = {k}: eigenvalue ±1/k")
ax.set_xlim(-2.2, 2.2); ax.set_ylim(-1.8, 1.8); ax.set_aspect("equal"); ax.legend(fontsize=8.5, loc="lower left")
ax.set_xlabel("real part"); ax.set_ylabel("imaginary part")
ax.set_title("Eigenvalues of a Hamiltonian matrix come in ± pairs, so the law's wall\n"
             "det(I + kA) = 0 and Cayley's wall det(I − kA) = 0 are one set.\nOnly a real eigenvalue can reach it", fontsize=10)
fig.tight_layout(); fig.savefig("figures/4-where-the-wall-sits-in-sp4.png", dpi=110); plt.close(fig)
print("4 figures written")
