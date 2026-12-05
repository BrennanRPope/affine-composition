# Figures for born-from-operation (DRAFT). Reads results.json from checks.py. Run: python3 -I figures.py
import json, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
R = json.load(open("results.json"))
EPS = 0.2
sq = lambda x: np.abs(x)**2
def wiggle(x):
    t = np.abs(x)**2; return t + EPS*(2*t - 1)*4*t*(1 - t)
C = {"sq": "#2a9d8f", "wig": "#e76f51", "u": "#6a4c93", "k": "#264653"}

# ---- figure 1: symmetry alone misses, composition catches it --------------------------------------
fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
th = np.linspace(0, np.pi, 400); deg = np.degrees(th)
a = ax[0]
a.plot(deg, sq(np.cos(th)), color=C["sq"], lw=2.5, label="Born square cos²θ")
a.plot(deg, wiggle(np.cos(th)), color=C["wig"], lw=2.5, ls="--", label="wiggle rule (not a square)")
a.set_xlabel("angle θ of the state from outcome 0 (degrees)"); a.set_ylabel("chance of outcome 0")
a.set_title("A. Two different rules for the chance", fontsize=11); a.legend(fontsize=9); a.set_xticks([0, 45, 90, 135, 180])
b = ax[1]
b.plot(deg, sq(np.cos(th)) + sq(np.sin(th)), color=C["sq"], lw=6, alpha=0.5, label="square")
b.plot(deg, wiggle(np.cos(th)) + wiggle(np.sin(th)), color=C["wig"], lw=2, ls="--", label="wiggle")
b.set_ylim(0.8, 1.2); b.set_xticks([0, 45, 90, 135, 180])
b.set_xlabel("angle θ (any turn by the law at dial i)"); b.set_ylabel("chance of 0 + chance of 1")
b.set_title("B. Try 1 misses: both add to 1 after every turn", fontsize=11); b.legend(fontsize=9)
c = ax[2]
x = np.linspace(0, 1, 300)
c.plot(x, sq(x*x) - sq(x)**2, color=C["sq"], lw=2.5, label="square: 0 everywhere")
c.plot(x, wiggle(x*x) - wiggle(x)**2, color=C["wig"], lw=2.5, ls="--", label="wiggle: fails")
c.axhline(0, color="gray", lw=0.8)
c.set_xlabel("amplitude x of one step"); c.set_ylabel("chance(two steps) − chance(step)²")
c.set_title("C. Try 2 catches it: steps composed by the law\nmust have chances that multiply", fontsize=11)
c.legend(fontsize=9)
fig.suptitle("DRAFT · Born from the law, figure 1: symmetry alone can't force the square; the law's composition can", fontsize=13)
fig.tight_layout(rect=[0, 0, 1, 0.92]); fig.savefig("figures/1-symmetry-misses-composition-catches.png", dpi=120)

# ---- figure 2: powers, one turn, and no-signalling -------------------------------------------------
fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
a = ax[0]; th = np.linspace(0, np.pi/2, 300)
for q, col in [(1, C["wig"]), (1.5, "#f4a261"), (2, C["sq"]), (3, C["u"])]:
    a.plot(np.degrees(th), np.abs(np.cos(th))**q + np.abs(np.sin(th))**q, color=col, lw=2.5 if q == 2 else 1.8,
           label=f"q = {q:g}")
a.set_xticks([0, 30, 45, 60, 90])
a.set_xlabel("how far one turn mixes the two outcomes (degrees)"); a.set_ylabel("total chance with |amplitude|^q")
a.set_title("A. Among powers, one mixing turn keeps total = 1 only at q = 2", fontsize=11); a.legend(fontsize=9)
b = ax[1]
q = np.array(R["T4"]["q"]); s = np.array(R["T4"]["signal"])
b.plot(q, s, "o-", color=C["k"], lw=2)
b.axvline(2, color=C["sq"], ls=":", lw=2)
b.set_xlabel("power q in chance ∝ |amplitude|^q (normalised)"); b.set_ylabel("how much Bob's turn moves Alice's chance")
b.set_title("B. Try 3: drop 'own amplitude only'; no-signalling\nthrough the shared rotation still picks q = 2", fontsize=11)
fig.suptitle("DRAFT · Born from the law, figure 2: which power, and why the contextual escape route closes", fontsize=13)
fig.tight_layout(rect=[0, 0, 1, 0.9]); fig.savefig("figures/2-one-turn-and-no-signalling.png", dpi=120)

# ---- figure 3: deterministic hidden rotation, half turn, and the ledger ---------------------------
fig, ax = plt.subplots(1, 3, figsize=(17, 5.2), gridspec_kw={"width_ratios": [1.1, 0.9, 1.2]})
a = ax[0]; D = np.degrees(R["T5"]["D"])
Df = np.linspace(0, 180, 300)
a.plot(Df, np.cos(np.radians(Df)/2)**2, color=C["sq"], lw=2.5, label="Born with half turn: cos²(D/2)")
a.plot(D, R["T5"]["weighted"], "o", color=C["k"], ms=6, label="hidden angle, weighted by its projection")
a.plot(D, R["T5"]["uniform"], "s--", color=C["u"], ms=5, label="hidden angle, uniform (straight line)")
a.set_xticks([0, 45, 90, 135, 180])
a.set_xlabel("angle D between preparation and setting (degrees)"); a.set_ylabel("chance of the + reading")
a.set_title("A. Try 4: a deterministic hidden rotation", fontsize=11); a.legend(fontsize=8.5)
b = ax[1]; lam = np.linspace(-180, 180, 400)
b.plot(lam, np.full_like(lam, 1/360), color=C["u"], lw=2, ls="--", label="uniform")
w = np.where(np.abs(lam) < 90, np.cos(np.radians(lam))*np.pi/360, 0)
b.plot(lam, w, color=C["k"], lw=2.5, label="projection weight cos λ")
b.set_xticks([-180, -90, 0, 90, 180]); b.set_xlabel("hidden angle λ (degrees)"); b.set_ylabel("density")
b.set_title("B. The weight carries the Born curve,\nand it is put in by hand", fontsize=11); b.legend(fontsize=9)
c = ax[2]; c.axis("off"); c.set_title("C. Where each piece of the full Born rule comes from", fontsize=11)
rows = [("Piece", "Source"),
        ("amplitudes multiply along a path", "the law (lift is a homomorphism)"),
        ("alternatives add (interference)", "the law at k = 0"),
        ("the turn that mixes outcomes", "the law at dial i"),
        ("chance is a power of |amplitude|", "law + product rule (try 2)"),
        ("the power is 2", "law's turn + total stays 1"),
        ("chance sees only its own amplitude", "ASSUMED (or no-signalling, try 3)"),
        ("half turn", "'opposite settings exclude' (spin)"),
        ("hidden weight cos λ (try 4)", "ASSUMED, open")]
for r, (k_, v) in enumerate(rows):
    y = 0.93 - r*0.105; wt = "bold" if r == 0 else "normal"
    col = "#c1121f" if "ASSUMED" in v else ("k" if r == 0 else C["k"])
    c.text(0.0, y, k_, fontsize=9.5, weight=wt); c.text(0.56, y, v, fontsize=9.5, weight=wt, color=col)
fig.suptitle("DRAFT · Born from the law, figure 3: the deterministic route, the half turn, and the ledger", fontsize=13)
fig.tight_layout(rect=[0, 0, 1, 0.92]); fig.savefig("figures/3-deterministic-rotation-and-ledger.png", dpi=120)
print("3 figures written")
