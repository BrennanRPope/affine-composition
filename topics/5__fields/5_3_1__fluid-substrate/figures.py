"""Labeled pictures for the fluid-substrate round."""
import numpy as np, json, os, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = os.path.dirname(os.path.abspath(__file__)); F = os.path.join(D, "figures")
plt.rcParams.update({"font.size": 10})

# ---------- Figure 1: what is known vs what is his ----------
fig, ax = plt.subplots(figsize=(14, 6.2)); ax.axis("off")
rows = [
 ("Sound in a moving fluid behaves like light in curved spacetime", "KNOWN", "Unruh 1981; Visser 1998; Barceló–Liberati–Visser 2005"),
 ("Sonic black holes glow (analogue Hawking radiation), seen in the lab", "KNOWN", "Weinfurtner et al. 2011; Steinhauer 2016, 2019"),
 ("The vacuum itself as a superfluid; gravity and particles emerge from it", "KNOWN (speculative)", "Volovik 2003; Berezhiani–Khoury 2015"),
 ("Einstein's equations become Navier–Stokes in certain setups", "KNOWN", "Bhattacharyya et al. 2008; Bredberg et al. 2012"),
 ("Black holes can themselves be turbulent", "KNOWN", "Adams–Chesler–Liu 2014; Yang–Zimmerman–Lehner 2015"),
 ("Gravity as a fluid's equation of state", "KNOWN", "Jacobson 1995; Verlinde 2011"),
 ("Turbulence folded into the background as effective numbers", "KNOWN (eddy viscosity)", "Boussinesq 1877; Reynolds 1895; Kraichnan 1968"),
 ("...but averaging turbulence usually ADDS unknown terms", "KNOWN (closure problem)", "Reynolds 1895; Falkovich et al. 2001"),
 ("Velocity addition is the law; the speed limit sits at −1/k", "IN YOUR REPO", "time-study/tilt (K28, U14)"),
 ("The dial as a field k(x) = −1/(sound speed); horizon where flow hits −1/k", "NEW READING (this round)", "Test 2"),
 ("The law commutes with averaging over a correlated turbulent background", "KNOWN MATH, YOUR LENS", "cumulants, Kubo 1962; Test 3"),
]
col = {"KNOWN": "#d9d9d9", "IN": "#cfe2f3", "NEW": "#b6d7a8"}
for i, (idea, tag, src) in enumerate(rows):
    y = 1 - (i+0.5)/len(rows)
    c = col["NEW"] if tag.startswith(("NEW", "KNOWN MATH")) else (col["IN"] if tag.startswith("IN") else col["KNOWN"])
    ax.add_patch(plt.Rectangle((0, y-0.04), 1, 0.08, color=c, transform=ax.transAxes, zorder=0))
    ax.text(0.01, y, idea, va="center", transform=ax.transAxes)
    ax.text(0.50, y, tag, va="center", weight="bold", transform=ax.transAxes)
    ax.text(0.70, y, src, va="center", fontsize=8, transform=ax.transAxes)
ax.set_title("Figure 1. Spacetime as a fluid: what physics already has (grey), what your repo has (blue), what this round adds (green)")
fig.tight_layout(); fig.savefig(os.path.join(F, "fig1-known-vs-new.png"), dpi=130); plt.close(fig)

# ---------- Figure 2: the sonic horizon from the law ----------
import importlib.util
spec = importlib.util.spec_from_file_location("h", os.path.join(D, "check_horizon.py"))
src = open(os.path.join(D, "check_horizon.py")).read().split("x = np.linspace")[0]
ns = {}; exec(src, ns)
cs, v, k, L = ns["cs"], ns["v"], ns["k"], ns["L"]
hr = json.load(open(os.path.join(D, "horizon_results.json"))); xh = hr["horizon_bisection"]
ray = np.load(os.path.join(D, "horizon_ray.npz"))
x = np.linspace(-5, 5, 2000)
fig, axs = plt.subplots(2, 2, figsize=(11, 8))
a = axs[0, 0]; a.plot(x, v(x), label="flow speed v(x)", lw=2); a.plot(x, cs(x), label="sound speed c(x)", lw=2)
a.axvline(xh, color="k", ls="--"); a.text(xh+0.1, 0.65, "sonic horizon\n(v = c)", fontsize=9)
a.fill_between(x, 0.55, 1.45, where=x > xh, color="k", alpha=0.07); a.text(2.2, 1.38, "sound can't escape upstream", fontsize=8)
a.set_xlabel("position x"); a.set_ylabel("speed"); a.set_title("A. The flow: a river that speeds up past sound"); a.legend(loc="upper left")
a = axs[0, 1]; a.plot(x, L(x), lw=2, color="C2", label="law's lift 1 + k(x)·v(x),  k(x) = −1/c(x)")
gtt = (cs(x)**2 - v(x)**2)/cs(x)**2
a.plot(x, gtt, lw=1.5, ls=":", color="C3", label="acoustic metric −g_tt / c² (Unruh, Visser)")
a.axhline(0, color="gray", lw=0.8); a.axvline(xh, color="k", ls="--")
a.annotate("v reaches −1/k:\nthe law's special point", xy=(xh, 0), xytext=(xh+0.6, 0.25), arrowprops=dict(arrowstyle="->"), fontsize=9)
a.set_xlabel("position x"); a.set_title("B. The horizon is where the flow hits the law's −1/k"); a.legend(fontsize=8, loc="lower left")
a = axs[1, 0]
for x0 in [-4, -2, -1, -0.5, xh-0.15, xh-0.02, xh+0.02, xh+0.15, 0.6, 1.5, 3]:
    X = [x0]; dtt = 0.01
    for _ in range(1500): X.append(X[-1] + dtt*(v(X[-1]) - cs(X[-1])))
    a.plot(X, np.arange(len(X))*dtt, lw=1)
a.axvline(xh, color="k", ls="--"); a.set_xlim(-5, 5); a.set_xlabel("position x"); a.set_ylabel("time t")
a.set_title("C. Upstream sound rays: left of the line they escape,\nright of it they are swept away; near it they hang")
a = axs[1, 1]; t, K = ray["t"], ray["K"]
a.semilogy(t, K, lw=2, label="frequency ratio, composed step by step with the law (k = 1)")
a.semilogy(t, np.exp(hr["kappa_standard"]*t), "k--", lw=1, label=f"e^(κt), κ = |d(v−c)/dx| = {hr['kappa_standard']:.4f}")
a.set_xlabel("time traced back along the ray"); a.set_ylabel("blueshift factor")
a.set_title(f"D. The composition chain grows at rate κ = {hr['growth_rate_from_k1_chain']:.4f}\n→ Hawking temperature T = κ/2π = {hr['hawking_T']:.4f}")
a.legend(fontsize=8)
fig.suptitle("Figure 2. The law on a flowing fluid reproduces a sonic black hole", weight="bold")
fig.tight_layout(); fig.savefig(os.path.join(F, "fig2-sonic-horizon.png"), dpi=130); plt.close(fig)

# ---------- Figure 3: turbulence as the setting ----------
r = json.load(open(os.path.join(D, "turbulence_results.json")))
g = r["gaussian_in_raw_coordinate"]; N = np.array(g["N"])
fig, axs = plt.subplots(2, 2, figsize=(11, 8))
rng = np.random.default_rng(3); dt, tau = 0.01, 0.3; rho = np.exp(-dt/tau)
a = axs[0, 0]
for j in range(4):
    w = [rng.standard_normal()]
    for _ in range(399): w.append(rho*w[-1] + np.sqrt(1-rho**2)*rng.standard_normal())
    a.plot(np.arange(400), w, lw=1)
a.set_xlabel("step along the ray"); a.set_ylabel("velocity gradient (units of σ)")
a.set_title("A. The turbulent setting: four random flows,\ncorrelated over ~30 steps")
a = axs[0, 1]
a.plot(N, g["monte_carlo"], "k", lw=2.5, label="truth (40,000 random flows, composed by the law)")
a.plot(N, g["law_closed_form"], "C2--", lw=2, label="law's own coordinate: one closed formula")
a.plot(N, g["renormalized"], "C0:", lw=2, label="turbulence folded into one element, bare law on top")
a.plot(N, g["naive"], "C3-.", lw=2, label="average first, then compose (misses the 'Reynolds stress')")
a.set_xlabel("number of composed steps N"); a.set_ylabel("average composed value ⟨A⟩")
a.set_title("B. The averages: the law's coordinate gets it right"); a.legend(fontsize=7.5)
a = axs[1, 0]; nn = np.arange(1, 401)
a.semilogy(nn, 2.0**nn - 1, "C3", lw=2, label="raw expansion: 2^N − 1 terms, each a joint moment")
a.semilogy(nn, np.ones_like(nn)*2, "C2", lw=2, label="law's coordinate: 2 numbers (mean and one correlation sum)")
a.set_xlabel("N"); a.set_ylabel("terms to average"); a.set_title("C. How much work the average takes"); a.legend(fontsize=8)
a = axs[1, 1]
labels = ["raw coordinate:\n⟨a∘b⟩ − ā∘b̄", "k · Cov(a, b)", "law's coordinate:\n⟨φ(a∘b)⟩ − φ̄(a) − φ̄(b)"]
a.bar(labels, [g["reynolds_stress_measured"], g["k_times_cov"], 0.0], color=["C3", "C1", "C2"])
a.text(2, 4e-6, "exactly 0", ha="center", color="C2", weight="bold")
a.set_title("D. The law's own 'Reynolds stress' is exactly k·Cov,\nand in the log coordinate it vanishes")
a.set_ylabel("size")
fig.suptitle("Figure 3. Turbulence as the setting: the law's calculations on top stay simple", weight="bold")
fig.tight_layout(); fig.savefig(os.path.join(F, "fig3-turbulent-setting.png"), dpi=130); plt.close(fig)
print("figures written")
