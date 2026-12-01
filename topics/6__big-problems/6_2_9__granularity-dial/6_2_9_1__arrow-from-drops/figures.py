"""Pictures for 6.2.9.1, from runs_results.json."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
R = json.load(open("runs_results.json"))
os.makedirs("figures", exist_ok=True)
C = {"hard": "#2a6fdb", "soft": "#18a058", "cut": "#d08a17", "stam": "#c23b3b"}

fig, ax = plt.subplots(1, 2, figsize=(11, 4.8))
for r in R:
    if "back" not in r or r["name"] == "exact":
        continue
    kind = r["name"].split(":")[0]
    mk = "o" if r["flow"] == "shear" else "s"
    ax[0].loglog(r["D"], r["back"], mk, color=C[kind], ms=7, mfc=C[kind] if r["flow"] == "turb" else "white")
    ax[1].loglog(r["S"], r["back"], mk, color=C[kind], ms=7, mfc=C[kind] if r["flow"] == "turb" else "white")
x = np.logspace(-3, 0.3)
for a, lab in ((ax[0], "quadrature drop  D = √(Σ dₙ²)"), (ax[1], "plain sum of drops  S = Σ dₙ")):
    a.loglog(x, x, "k-", lw=1); a.fill_between(x, x / 2, 2 * x, color="k", alpha=0.06)
    a.set_xlabel(lab); a.set_ylabel("back-to-start error"); a.set_xlim(1e-3, 12); a.set_ylim(1e-3, 2)
ax[0].set_title("Filters land on the line: back ≈ D\n(graphics, red, sits 3-5× above)")
ax[1].set_title("The graphics solver lands on this line: back ≈ S\n(filters sit far below)")
from matplotlib.lines import Line2D
h = [Line2D([], [], color=C[k], marker="o", ls="", label=l) for k, l in
     (("hard", "keep-or-drop (Farge-Schneider)"), ("soft", "smooth shrink"), ("cut", "spectral cut"), ("stam", "graphics (Stam)"))]
h += [Line2D([], [], color="k", marker="o", mfc="white", ls="", label="shear layer"),
      Line2D([], [], color="k", marker="s", ls="", label="turbulence")]
ax[0].legend(handles=h, fontsize=8, loc="upper left")
fig.tight_layout(); fig.savefig("figures/1-back-error-is-the-drop.png", dpi=130); plt.close(fig)

fig, ax = plt.subplots(figsize=(6, 4.5))
lam = [0.25, 0.5, 1, 2, 4]
g = lambda l: next(r for r in R if r["flow"] == "shear" and r["name"] == f"soft:{l}")
ax.loglog(lam, [g(l)["back"] for l in lam], "o-", color=C["soft"], label="back-to-start error")
ax.loglog(lam, [g(l)["D"] for l in lam], "s--", color="gray", label="what it drops, D")
ax.set_xlabel("smooth dial: shrink threshold ÷ self-set threshold"); ax.set_title("One smooth dial, no switches:\nturn it up and both rise together")
ax.legend(); fig.tight_layout(); fig.savefig("figures/2-smooth-dial.png", dpi=130); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
Ts = [2.0, 4.0, 8.0, 16.0]
gr = [next(r for r in R if r["flow"] == "turb" and r["T"] == T and r["name"] == "growth")["all"][-1] for T in Ts]
ex = [next(r for r in R if r["flow"] == "turb" and r["T"] == T and r["name"] == "exact")["back"] for T in Ts]
ax[0].semilogy(Ts, gr, "o-", color="purple", label="how much the flow stretches a small error")
ax[0].semilogy(Ts, np.array(ex) / ex[0], "s-", color="k", label="exact solver's own return error (÷ its T = 2 value)")
ax[0].set_xlabel("time out (and back)"); ax[0].set_title("Turbulence stretches errors more and more"); ax[0].legend(fontsize=8)
for T, mk in ((8.0, "o"), (16.0, "s")):
    G = next(r for r in R if r["flow"] == "turb" and r["T"] == T and r["name"] == "growth")
    sig = np.polyfit(np.r_[0, G["taus"]], np.log(np.r_[1, G["all"]]), 1)[0]
    n = int(round(T / 0.25)); tau = np.r_[np.arange(1, n + 1) * 0.25, T - np.arange(1, n + 1) * 0.25]
    for nm in ("hard:0.5", "cut:32", "cut:40"):
        r = next(q for q in R if q["flow"] == "turb" and q["T"] == T and q["name"] == nm)
        p = np.sqrt(np.sum((np.array(r["drops"]) * np.exp(sig * tau)) ** 2))
        ax[1].plot([0, 1], [r["D"] / r["back"], p / r["back"]], mk + "-", color=C[nm.split(":")[0]], alpha=0.8)
ax[1].axhline(1, color="k", lw=1); ax[1].set_yscale("log"); ax[1].set_xticks([0, 1])
ax[1].set_xticklabels(["drops just add\n(law at k = 0)", "drops stretched by the flow\n(k = (m − 1)/d > 0)"])
ax[1].set_ylabel("prediction ÷ measured"); ax[1].set_title("The stretching is real, but the drops don't ride it")
fig.tight_layout(); fig.savefig("figures/3-stretching-miss.png", dpi=130); plt.close(fig)
print("ok")

fig, ax = plt.subplots(figsize=(6.2, 4.6))
E = [0.125, 0.25, 0.5, 1.0]
for f, mk in (("shear", "o"), ("turb", "s")):
    for nm in ("hard:1", "cut:21"):
        rs = [next(r for r in R if r["flow"] == f and r["T"] == 4.0 and r["name"] == nm and r.get("every", 0.25) == e) for e in E]
        mean = np.array([r["S"] / len(r["drops"]) for r in rs])
        ax.loglog(E, mean / mean[0], mk + "-", color=C[nm.split(":")[0]], mfc="white" if f == "shear" else C[nm.split(":")[0]],
                  label=f"{'coherent split' if nm.startswith('hard') else 'spectral cut'}, {'shear layer' if f == 'shear' else 'turbulence'}")
ax.loglog(E, np.sqrt(np.array(E) / E[0]), "k--", lw=1, label="spread: grows like √interval")
ax.loglog(E, np.array(E) / E[0], "k:", lw=1, label="drift: grows like interval")
ax.set_xlabel("how often the setting acts (interval)"); ax.set_ylabel("one drop ÷ its value at interval 0.125")
ax.set_title("The coherent split loses like a spread;\nthe spectral cut sits between spread and drift"); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/4-spread-or-drift.png", dpi=130); plt.close(fig)
print("ok4")
