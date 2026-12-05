# Figures for the law on SU(3). Reads results.json from checks.py. Run: python3 -I figures.py
import json, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
R = json.load(open("results.json"))["summary"]
C = {"ok": "#2a9d8f", "bad": "#e76f51", "u": "#6a4c93", "k": "#264653", "wall": "#d62828"}
s3 = np.sqrt(3); names = [f"λ{i}" for i in range(1, 9)]


def eig(a, b):  # H = a λ3 + b λ8 -> eigenvalues
    return a + b / s3, -a + b / s3, -2 * b / s3


# ---- figure 1: the law's product term splits into f and d -------------------------------------------------
fig, ax = plt.subplots(1, 3, figsize=(15, 4.8), gridspec_kw={"width_ratios": [1, 1, 0.55]})
for a, key, title, cm in [(ax[0], "F_pair", "antisymmetric part: f (the commutator, 'cross product')", "Greens"),
                          (ax[1], "D_pair", "symmetric part: d (new in SU(3); SU(2) has none)", "Oranges")]:
    im = a.imshow(np.array(R[key]), cmap=cm, vmin=0, vmax=1.2)
    a.set_xticks(range(8), names); a.set_yticks(range(8), names); a.set_title(title, fontsize=10)
    plt.colorbar(im, ax=a, fraction=0.046)
eps = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float)
ax[2].imshow(np.vstack([eps, np.full((1, 3), np.nan), np.zeros((3, 3))]), cmap="Greens", vmin=0, vmax=1.2)
ax[2].set_xticks(range(3), ["σ1", "σ2", "σ3"]); ax[2].set_yticks([1, 5], ["f = ε\n(cross)", "d = 0"])
ax[2].set_title("SU(2), for comparison", fontsize=10)
fig.suptitle("1. The law's k·ab on two Gell-Mann matrices: λaλb = (2/3)δab·I + (d_abc + i f_abc)λc  (size of each part, per pair)")
fig.tight_layout(); fig.savefig("figures/1-law-product-f-and-d.png", dpi=110); plt.close(fig)

# ---- figure 2: the miss from SU(3) is the cubic Casimir ---------------------------------------------------
k = 0.7
g = np.linspace(-2.2, 2.2, 400); A_, B_ = np.meshgrid(g, g)
t1, t2, t3 = eig(A_, B_)
phase = sum(2 * np.arctan(k * t) for t in (t1, t2, t3))
fig, ax = plt.subplots(1, 2, figsize=(13, 5.6))
im = ax[0].contourf(A_, B_, phase, 41, cmap="RdBu_r", vmin=-1.6, vmax=1.6)
plt.colorbar(im, ax=ax[0], label="phase of det Cayley (radians): how far outside SU(3)")
for ang in (0, 60, 120):  # lines θj = 0 (det H = 0): Cayley lands in SU(3) here
    r = np.linspace(-3, 3, 2); th = np.radians(ang)
    ax[0].plot(r * np.cos(th), r * np.sin(th), color=C["ok"], lw=2.5)
ax[0].plot([], [], color=C["ok"], lw=2.5, label="det H = 0: the law still lands in SU(3)")
ax[0].scatter([1, 0], [0, 1], c=["k", C["u"]], zorder=5); ax[0].annotate("λ3 (works)", (1, 0), (1.1, -0.25))
ax[0].annotate("λ8 hypercharge (misses)", (0, 1), (0.1, 1.1), color=C["u"])
ax[0].set_xlim(-2.2, 2.2); ax[0].set_ylim(-2.2, 2.2); ax[0].set_aspect("equal")
ax[0].set_xlabel("λ3 component"); ax[0].set_ylabel("λ8 component"); ax[0].legend(loc="lower left", fontsize=8)
ax[0].set_title(f"Cartan plane, k = {k}: the miss vanishes on three lines", fontsize=10)
pn, pf = np.array(R["phase_num"]), np.array(R["phase_formula"])
ax[1].plot(pf, pn, "o", ms=4, color=C["u"], alpha=0.7); lim = np.abs(pf).max() * 1.1
ax[1].plot([-lim, lim], [-lim, lim], color=C["k"], lw=1)
ax[1].set_xlabel("−2·atan( k³·det H / (1 + k²·tr H²/2) )   (two Casimirs only)")
ax[1].set_ylabel("phase of det Cayley, computed"); ax[1].set_title("300 random su(3) elements: exact match", fontsize=10)
fig.suptitle("2. Where the law leaves SU(3): the U(1) phase it adds is set by the cubic Casimir det H = (2/3) d_abc x_a x_b x_c")
fig.tight_layout(); fig.savefig("figures/2-miss-is-cubic-casimir.png", dpi=110); plt.close(fig)

# ---- figure 3: the wall in the Cartan plane --------------------------------------------------------------
fig, ax = plt.subplots(figsize=(7, 6.6))
for kap, ls in ((1.0, "-"), (0.5, "--")):
    # corners: two eigenvalues = -1/kap
    cs = np.array([[-1, -1, 2], [-1, 2, -1], [2, -1, -1]]) / kap
    ab = np.array([[(c[0] - c[1]) / 2, s3 * (c[0] + c[1]) / 2] for c in cs])
    loop = np.vstack([ab, ab[:1]])
    ax.plot(loop[:, 0], loop[:, 1], ls, color=C["wall"], lw=2.2, label=f"wall det(I + κH) = 0, κ = {kap}")
    if kap == 1:
        for (x, y), lab in zip(ab, ["diag(−1,−1,2) = −√3·λ8", "diag(−1,2,−1)", "diag(2,−1,−1)"]):
            ax.scatter([x], [y], color=C["u"], zorder=5); ax.annotate(lab, (x, y), (x + 0.1, y + 0.12), color=C["u"])
for ang in (30, 90, 150):  # Weyl mirrors θi = θj
    th = np.radians(ang); ax.plot([-5 * np.cos(th), 5 * np.cos(th)], [-5 * np.sin(th), 5 * np.sin(th)], ":", color="gray")
ax.plot([], [], ":", color="gray", label="Weyl mirrors (two eigenvalues equal)")
ax.scatter([0], [0], color="k"); ax.annotate("H = 0 (the identity map)", (0, 0), (0.1, 0.1))
ax.set_aspect("equal"); ax.set_xlim(-3.3, 3.3); ax.set_ylim(-4.2, 2.6)
ax.set_xlabel("λ3 component"); ax.set_ylabel("λ8 component"); ax.legend(loc="lower right", fontsize=8)
ax.set_title("3. The wall: three lines θj = −1/κ make a triangle;\nits corners point along the three hypercharge axes "
             "(real k on iH: no wall at all)", fontsize=10)
fig.tight_layout(); fig.savefig("figures/3-wall-triangle.png", dpi=110); plt.close(fig)

# ---- figure 4: the s dial on SU(3) (two ways) and on SU(4) -> SU(3) ⋉ C³ ---------------------------------
fig, ax = plt.subplots(1, 2, figsize=(14, 4.6))
for a, (name, d), ends in zip(ax, R["dial"].items(), [("SU(2,1)\ncomplex hyperbolic", "U(2) ⋉ C²", "SU(3)\nCP²"),
                                                       ("SL(3,R)", "SO(3) ⋉ R⁵\n(rotor + quadrupole)", "SU(3)")]):
    s = np.array(d["s"]); sig = np.array(d["sig"])
    a.step(s, sig[:, 0] + 0.1, where="mid", color=C["bad"], lw=2, label="+ (non-compact directions)")
    a.step(s, sig[:, 1] - 0.1, where="mid", color=C["ok"], lw=2, label="− (compact directions)")
    a.step(s, sig[:, 2], where="mid", color="gray", lw=2, label="0 (flattened)")
    for x, lab in zip((-0.75, 0, 0.75), ends):
        a.annotate(lab, (x, 8.3), ha="center", fontsize=9)
    a.axvline(0, color="k", lw=0.8); a.set_ylim(-0.5, 10); a.set_xlabel("s  (the 1→2 dial; s = ε²)")
    a.set_ylabel("Killing form signs (count)"); a.set_title(f"dial along {name}", fontsize=10); a.legend(fontsize=8, loc="center left")
fig.suptitle("4. The s dial on su(3) reaches all three real forms of A2 (su(3), su(2,1), sl(3,R)), through a Galilei-type algebra at s = 0")
fig.tight_layout(); fig.savefig("figures/4-s-dial-real-forms.png", dpi=110); plt.close(fig)
print("figures written")
