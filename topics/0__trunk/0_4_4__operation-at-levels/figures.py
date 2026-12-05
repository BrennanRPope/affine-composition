# Figures for the law at more levels. Reads results.json from checks.py. Run: python3 -I figures.py
import json, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
R = json.load(open("results.json"))["summary"]
C = {"ok": "#2a9d8f", "bad": "#e76f51", "u": "#6a4c93", "k": "#264653", "wall": "#d62828"}
rungs = ["real", "complex", "quaternion", "octonion", "sedenion"]; dims = [1, 2, 4, 8, 16]

# ---- figure 1: the number-system ladder -----------------------------------------------------------
fig = plt.figure(figsize=(16, 5.2)); gs = fig.add_gridspec(1, 4, width_ratios=[2.2, 1, 1, 1])
a = fig.add_subplot(gs[0]); x = np.arange(5); w = 0.27
for i, (key, lab) in enumerate([("associator", "(a∘b)∘c − a∘(b∘c)"), ("alternative", "(a∘a)∘b − a∘(a∘b)"),
                                ("norm_miss", "|lift(a)·lift(b)| − |lift(a)||lift(b)|")]):
    v = np.log10(np.maximum([R[key][r] for r in rungs], 1e-16))
    a.bar(x + (i - 1) * w, v + 16, w, bottom=-16, color=[C["ok"] if t < -8 else C["bad"] for t in v],
          edgecolor="k", lw=0.5, hatch=["", "//", ".."][i], label=lab)
a.axhline(-8, color="gray", ls=":", lw=1); a.text(-0.4, -7.5, "rounding level", fontsize=8, color="gray")
a.set_xticks(x, [f"{r}\n({d} numbers)" for r, d in zip(rungs, dims)]); a.set_ylabel("log₁₀ of the worst miss (200 random tries)")
a.set_ylim(-16, 3); a.legend(fontsize=8.5, loc="upper left", title="green = holds, red = breaks", title_fontsize=8.5)
a.set_title("A. The law up the Cayley–Dickson ladder: grouping breaks at octonions,\n"
            "everything breaks at sedenions (and extra walls appear there)", fontsize=11)
xs = np.linspace(-2.5, 2.5, 400); X, Y = np.meshgrid(xs, xs)
for j, (name, N, note) in enumerate([("complex: i² = −1", X**2 + Y**2, "wall = one point\n(you can go round it)"),
                                     ("split-complex: j² = +1", X**2 - Y**2, "wall = two crossing lines\n(a light cone)"),
                                     ("dual: ε² = 0", X**2, "wall = one line")]):
    b = fig.add_subplot(gs[j + 1])
    b.contourf(X, Y, np.sign(N) * np.abs(N)**0.3, 30, cmap="PuOr", alpha=0.55)
    if j == 0: b.plot(0, 0, "o", color=C["wall"], ms=8)
    if j == 1: b.plot(xs, xs, color=C["wall"], lw=3); b.plot(xs, -xs, color=C["wall"], lw=3)
    if j == 2: b.axvline(0, color=C["wall"], lw=3)
    b.plot(1, 0, "*", color="k", ms=12); b.text(1.1, 0.15, "lift of 0", fontsize=8)
    b.set_aspect("equal"); b.set_xticks([]); b.set_yticks([])
    b.set_xlabel("real part of the lift 1 + k·a"); b.set_title(f"{'BCD'[j]}. {name}\n{note}", fontsize=10)
fig.tight_layout(); fig.savefig("figures/1-number-ladder.png", dpi=110); plt.close(fig)

# ---- figure 2: going round the wall, and the half turn ---------------------------------------------
fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
s = np.linspace(0, 1, 300)
a = ax[0]
a.plot(s, (1 - 2 * s)**2, color=C["bad"], lw=2.5, label="straight path: lift (1 − 2s)·I")
a.plot(s, np.ones_like(s), color=C["ok"], lw=2.5, label="turning path: lift = rotation by π·s")
a.axhline(0, color=C["wall"], lw=2, ls="--"); a.text(0.02, 0.04, "the wall: det(I + kA) = 0", color=C["wall"], fontsize=9)
a.set_xlabel("progress s from value 0 to value −(2/k)·I"); a.set_ylabel("det of the lift I + kA (2×2 real)")
a.set_title("A. Same start and end. A number must cross the wall;\na 2×2 matrix can turn round it", fontsize=11); a.legend(fontsize=9)
t = np.linspace(0, 4 * np.pi, 600)
b = ax[1]
b.plot(t / np.pi, np.cos(t / 2), color=C["u"], lw=2.5, label="the lift: trace/2 of exp(−iθσ_z/2)")
b.plot(t / np.pi, np.cos(t), color=C["k"], lw=1.8, ls="--", label="a direction it turns: cos θ")
for xx, lab in [(0, "value 0"), (2, "value −2/k\n(lift −I)"), (4, "value 0")]:
    b.axvline(xx, color="gray", lw=0.8); b.text(xx + 0.08 if xx < 4 else xx - 0.75, 0.15 if xx == 2 else 0.55, lab, fontsize=9)
b.set_xlabel("turn θ (in units of π)"); b.set_ylabel("trace/2 of the lift, and cos θ"); b.set_xticks([0, 1, 2, 3, 4])
b.set_title("B. 2×2 complex (or quaternion) values: directions come back\nat 2π, the composite needs 4π (the half turn)", fontsize=11)
b.legend(fontsize=8.5, loc="lower right")
c = ax[2]
c.plot(t / np.pi, np.cos(t), color=C["k"], lw=2.5, label="3×3 real lift R(θ) (its cos θ entry): back at I at 2π")
c.plot(t / np.pi, np.cos(t / 2), color=C["u"], lw=1.5, ls=":", label="2×2 lift, for comparison")
c.set_ylabel("trace/2 of the lift"); c.set_xlabel("turn θ (in units of π)"); c.set_xticks([0, 1, 2, 3, 4]); c.legend(fontsize=9, loc="lower left")
c.set_title("C. With 3×3 (vector) values there is no half turn:\nthe law allows both, the size of the values picks", fontsize=11)
fig.tight_layout(); fig.savefig("figures/2-round-the-wall-and-half-turn.png", dpi=110); plt.close(fig)

# ---- figure 3: the matrix dial: only its rank survives ---------------------------------------------
fig, ax = plt.subplots(1, 3, figsize=(15, 4.8))
for j, (Kd, title) in enumerate([((1, 1), "K = I (rank 2): the ordinary law,\ntwo wall lines"),
                                 ((1, 0), "K = diag(1, 0) (rank 1): one direction\ncurved, one flat (plain adding)"),
                                 ((0, 0), "K = 0 (rank 0): plain adding,\nno wall")]):
    a = ax[j]; g = np.linspace(-3, 2, 300); A1, A2 = np.meshgrid(g, g)
    D = (1 + Kd[0] * A1) * (1 + Kd[1] * A2)
    a.contourf(A1, A2, np.sign(D) * np.abs(D)**0.3, 30, cmap="PuOr", alpha=0.5)
    if Kd[0]: a.axvline(-1, color=C["wall"], lw=3)
    if Kd[1]: a.axhline(-1, color=C["wall"], lw=3)
    a.plot(0, 0, "*", color="k", ms=12); a.text(0.1, 0.15, "identity 0", fontsize=8)
    a.set_xlabel("a₁ (first eigenvalue of the value A)"); a.set_ylabel("a₂"); a.set_aspect("equal")
    a.set_title(f"{'ABC'[j]}. {title}", fontsize=10.5)
fig.suptitle("The dial grows into a matrix K (A ∘ B = A + B + AKB), but rescaling leaves only one integer, its rank. "
             "Keep the transpose and it leaves the signature instead (Sylvester).", fontsize=11)
fig.tight_layout(); fig.savefig("figures/3-matrix-dial-rank.png", dpi=110); plt.close(fig)

# ---- figure 4: tensors and Bell ------------------------------------------------------------------
fig, ax = plt.subplots(1, 2, figsize=(15, 4.8), gridspec_kw={"width_ratios": [1.2, 1]})
th = np.linspace(0, np.pi, 300); lam = np.linspace(0, 2 * np.pi, 4000, endpoint=False)
Eloc = [np.mean(np.sign(np.cos(lam)) * -np.sign(np.cos(lam - x))) for x in th]
a = ax[0]
a.plot(np.degrees(th), -np.cos(th), color=C["ok"], lw=2.8, label="same turn on both sides (L⊗L) + linear readout: −cos θ, CHSH 2√2")
a.plot(np.degrees(th), Eloc, color=C["bad"], lw=2.2, ls="--", label="local hidden rotation (uniform angle, ±1): straight line, CHSH 2")
a.set_xlabel("angle θ between the two settings (degrees)"); a.set_ylabel("correlation E"); a.set_xticks([0, 45, 90, 135, 180])
a.legend(fontsize=8.5, loc="upper left"); a.set_title("A. The cosine is forced by invariance under the tensor-lifted turn,\n"
                                                     "not by a hidden weighting", fontsize=11)
b = ax[1]; b.axis("off")
rows = [("From the law", C["ok"], ["(I+kA)⊗(I+kB) = I + k[(A⊗I) ∘ (I⊗B)]: joining two",
                                   "  systems is the law with commuting parts",
                                   "the same turn on both sides leaves one state alone",
                                   "  (the singlet); rotation-invariant E is c·cos θ"]),
        ("Still put in", C["bad"], ["the readout is linear in the value (the Born / trace rule)",
                                    "perfect anticorrelation at θ = 0 (fixes c = −1)"]),
        ("A bound", C["k"], ["joining never entangles (operator Schmidt rank 1);",
                             "entangling needs a joint value such as σ_z⊗σ_z"])]
yy = 0.95
for head, col, lines in rows:
    b.text(0, yy, head, color=col, fontsize=12, weight="bold"); yy -= 0.08
    for ln in lines: b.text(0.02, yy, ln, fontsize=10); yy -= 0.07
    yy -= 0.04
b.set_title("B. Ledger for the tensor level", fontsize=11)
fig.tight_layout(); fig.savefig("figures/4-tensors-and-bell.png", dpi=110); plt.close(fig)
print("4 figures written")

# ---- figure 5 (round 2): the dial as a signature --------------------------------------------------
R2 = json.load(open("results.json"))["round2"]
fig = plt.figure(figsize=(16, 5)); k = 1.0
a = fig.add_subplot(1, 3, 1, projection="3d")
r = np.linspace(0, 1.6, 30); ph = np.linspace(0, 2 * np.pi, 40); Rr, Ph = np.meshgrid(r, ph)
for sgn in (1, -1):
    a.plot_surface(Rr * np.cos(Ph), Rr * np.sin(Ph), -1 / k + sgn * Rr / k, color=C["wall"], alpha=0.35, lw=0)
a.scatter([0], [0], [-1 / k], color="k", s=40); a.text(0.1, 0, -1 / k, "  tip: the old wall −1/k", fontsize=8)
a.scatter([0], [0], [0], color=C["ok"], s=60, marker="*"); a.text(0.1, 0, 0.1, "identity 0", fontsize=8)
a.set_xlabel("x (σ_x part)"); a.set_ylabel("y (σ_y part)"); a.set_zlabel("t (multiple of I)")
a.set_title("A. The law's wall on 2×2 Hermitian values\nis a light cone (z = 0 slice)", fontsize=11)
b = fig.add_subplot(1, 3, 2)
names = ["real", "complex", "quaternion", "octonion"]; space = [v[1] for v in R2["signatures"].values()]
cols = [C["ok"], C["ok"], C["ok"], C["bad"]]
b.bar(names, [1] * 4, color="#888", label="time directions (always 1)")
b.bar(names, space, bottom=1, color=cols, edgecolor="k", lw=0.5, label="space directions (green: law associative)")
for i, sp in enumerate(space): b.text(i, sp + 1.2, f"({1},{sp}): {sp + 1}D", ha="center", fontsize=10)
b.set_ylabel("directions in det's quadratic form"); b.set_ylim(0, 12); b.legend(fontsize=8.5, loc="upper left")
b.set_title("B. 2×2 Hermitian values on each rung: one time,\nand space grows with the rung (3, 4, 6, 10D)", fontsize=11)
c = fig.add_subplot(1, 3, 3)
c.semilogy(R2["frac_t"], np.maximum(R2["frac_assoc"], 1e-16), color=C["u"], lw=2, marker="o", ms=3)
for xx in (-1, 1): c.axvline(xx, color=C["ok"], ls="--", lw=1)
c.text(1.03, 1e-13, "quaternions", fontsize=8, color=C["ok"]); c.text(0.03, 3e-1, "commutative\nbut not a law", fontsize=8)
c.set_xlabel("t: how much of the cross term is kept"); c.set_ylabel("worst associator of the law")
c.set_title("C. A 'fractional rung' between rungs breaks the law:\nassociative only at t = ±1", fontsize=11)
fig.tight_layout(); fig.savefig("figures/5-dial-as-signature.png", dpi=110); plt.close(fig)
print("figure 5 written")

# ---- figure 6 (round 3): the 1 -> 2 step as a dial s ---------------------------------------------
fig, ax = plt.subplots(1, 3, figsize=(16, 5)); k = 1.0
a = ax[0]; y = np.linspace(-2, 2, 50)
a.plot(-1 / k, 0, "o", color=C["u"], ms=9, label="s < 0 (complex): a point")
a.axvline(-1 / k, color=C["k"], lw=2.5, label="s = 0 (dual): a line")
for sd, ls in [(0.25, ":"), (1, "-"), (4, "--")]:
    for sg in (1, -1):
        a.plot((-1 + sg * np.sqrt(sd) * y) / k, y, color=C["wall"], lw=2, ls=ls, label=f"s = {sd} (split): slopes ±1/√s" if sg == 1 else None)
a.plot(0, 0, "*", color="k", ms=13); a.text(0.08, 0.1, "identity 0", fontsize=9)
a.set_xlim(-3, 1); a.set_ylim(-2, 2); a.set_xlabel("x (the real part of a value)"); a.set_ylabel("y (the ε part)")
a.legend(fontsize=8, loc="lower left"); a.set_title("A. The wall as the dial s = ε² turns:\npoint, line, then a light cone that opens up", fontsize=11)
b = ax[1]; n = np.arange(0, 16)
for sd, col, lab in [(0.0, C["k"], "s = 0: Galileo, speeds just add"), (1.0, C["ok"], "s = 1: Einstein, never past 1"),
                     (-1.0, C["u"], "s = −1: a tangent, it wraps round")]:
    v = [0.0]
    for _ in n[1:]: v.append((v[-1] + 0.3) / (1 + sd * v[-1] * 0.3))
    b.plot(n, v, color=col, lw=2.2, marker="o", ms=4, label=lab)
b.axhline(1, color=C["ok"], ls=":", lw=1); b.set_ylim(-3, 5)
b.set_xlabel("number of steps of slope 0.3 composed by the law"); b.set_ylabel("slope of the composite lift")
b.legend(fontsize=8.5, loc="upper left"); b.set_title("B. Slopes compose by (v₁ + v₂)/(1 + s·v₁v₂):\nthe dial s is 1/c²", fontsize=11)
c = ax[2]; tt = np.linspace(-3, 2, 10); ph = np.linspace(-1.6, 1.6, 200)
zz = np.linspace(-2.6, 2.6, 201)
c.plot(zz, -1 / k + np.abs(zz) / k, color=C["wall"], lw=2.5, label="the wall (light cone), tip at −1/k")
c.plot(zz, -1 / k - np.abs(zz) / k, color=C["wall"], lw=2.5)
c.plot(np.sinh(ph) / k, (np.cosh(ph) - 1) / k, color=C["ok"], lw=2.5, label="where boosts carry 0: proper time 1/k from the tip")
for p in (-1.0, 0.6): c.plot(np.sinh(p) / k, (np.cosh(p) - 1) / k, "o", color=C["ok"], ms=7)
c.plot(0, 0, "*", color="k", ms=14); c.text(0.1, -0.25, "identity 0 (a turn leaves it here)", fontsize=8.5)
c.plot(0, -1 / k, "o", color="k"); c.set_xlim(-2.6, 2.6); c.set_ylim(-2.2, 1.8); c.set_aspect("equal")
c.set_xlabel("z (σ_z part of the value)"); c.set_ylabel("t (multiple of I)")
c.legend(fontsize=8, loc="lower center")
c.set_title("C. The boost gap, read again: a boost is A ∘ X ∘ A†.\nIt keeps the cone and slides 0 along a hyperbola", fontsize=11)
fig.tight_layout(); fig.savefig("figures/6-one-to-two-dial.png", dpi=110); plt.close(fig)
print("figure 6 written")

# ---- figure 7 (round 4): what picks one time direction, and three space directions -------------------
fig, ax = plt.subplots(1, 3, figsize=(17, 5.2), gridspec_kw={"width_ratios": [1.5, 1.4, 1]})
a = ax[0]; g = np.linspace(-2.5, 2.5, 300); U, V = np.meshgrid(g, g)
for j, (sd, name) in enumerate([(-1, "s < 0 (complex)"), (0, "s = 0 (dual)"), (1, "s > 0 (split)")]):
    off = j * 5.6
    N = U**2 - sd * V**2
    side = (N > 0) & ((U > 0) if sd >= 0 else True)
    a.contourf(U + off, V, side.astype(float), levels=[0.5, 1.5], colors=[C["ok"]], alpha=0.35)
    a.plot(1 + off, 0, "*", color="k", ms=11)
    if sd < 0:
        tt = np.linspace(0, np.pi, 50); a.plot(np.cos(tt) + off, np.sin(tt), color=C["k"], lw=1.5)
        a.plot([-1 + off], [0], "o", color="k"); a.plot([off], [0], "x", color=C["wall"], ms=10, mew=3)
        a.text(off - 2.5, -3.5, "1 and −1 joined round the wall;\ntheir average 0 is on it: not convex", fontsize=8)
    elif sd == 0:
        a.plot([off, off], [-2.6, 2.45], color=C["wall"], lw=2.5); a.text(off - 2.5, -3.5, "half-plane: convex,\nbut readouts not real (ε² = 0)", fontsize=8)
    else:
        a.plot(g + off, g, color=C["wall"], lw=2.5); a.plot(g + off, -g, color=C["wall"], lw=2.5)
        a.text(off - 2.5, -3.5, "inside the cone: convex,\nand readouts real", fontsize=8)
    a.text(off - 1.2, 2.7, name, fontsize=10, weight="bold")
a.set_xlim(-2.6, 13.8); a.set_ylim(-3.7, 3.1); a.axhline(-2.6, color="k", lw=0.8); a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([])
a.set_title("A. The identity's side of the wall (green) for the three 1 → 2 steps.\nOnly s > 0 passes both tests", fontsize=11)
b = ax[1]; b.axis("off")
cols = ["(4,0)\nquaternion\nnumbers", "(2,2)\nreal 2×2\nmatrices", "(1,2)\nreal\nsymmetric", "(1,3)\ncomplex\nHermitian", "(1,5)\nquaternion\nHermitian"]
rows = [("law groups (associative)", ["✓", "✓", "powers", "powers", "powers"]),
        ("inverse off the wall", ["✓", "✓", "✓", "✓", "✓"]),
        ("half turn (4π)", ["✓", "✓", "✓", "✓", "✓"]),
        ("real readouts / convex side", ["✗", "✗", "✓", "✓", "✓"]),
        ("read two systems from parts", ["–", "–", "✗", "✓", "✗"])]
for i, c_ in enumerate(cols): b.text(0.43 + i * 0.12, 0.93, c_, ha="center", va="top", fontsize=8.5, weight="bold")
for r, (lab, vals) in enumerate(rows):
    yy = 0.66 - r * 0.13; b.text(0.0, yy, lab, fontsize=9.5, va="center")
    for i, v in enumerate(vals):
        col = C["ok"] if v == "✓" else (C["bad"] if v == "✗" else "#777")
        b.text(0.43 + i * 0.12, yy, v, ha="center", va="center", fontsize=12 if len(v) == 1 else 8, color=col, weight="bold")
b.text(0.0, -0.04, "Only the (1,3) column passes the last two rows. Neither row is the law alone:\n"
       "both are rules about readouts (Jordan–von Neumann–Wigner 1934; Hardy 2001).", fontsize=8.5)
b.set_title("B. Which requirement rules out which signature", fontsize=11)
c = ax[2]; R4 = json.load(open("results.json"))["round4"]["local_tomography"]
nm = list(R4); x = np.arange(3)
c.bar(x - 0.18, [R4[n][1] for n in nm], 0.36, color="#999", label="two systems' parts multiplied")
c.bar(x + 0.18, [R4[n][2] for n in nm], 0.36, color=[C["bad"], C["ok"], C["bad"]], label="the joint system")
for i, n in enumerate(nm): c.text(i, max(R4[n][1:]) + 1, f"{R4[n][1]} vs {R4[n][2]}", ha="center", fontsize=9)
c.set_xticks(x, [f"{n}\n(1,{R4[n][0] - 1})" for n in nm]); c.set_ylabel("parameters"); c.legend(fontsize=8.5, loc="upper left")
c.set_ylim(0, 44); c.set_title("C. Reading two systems from their parts\nmatches only for complex entries: n = 3", fontsize=11)
fig.tight_layout(); fig.savefig("figures/7-what-picks-one-time.png", dpi=110); plt.close(fig)
print("figure 7 written")
