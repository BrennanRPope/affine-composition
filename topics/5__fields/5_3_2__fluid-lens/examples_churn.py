"""Worked example 3: a churning dial. Does it act like one smooth dial at large scales? Light: seconds."""
import numpy as np, json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import fluid_lens as fl
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = os.path.dirname(os.path.abspath(__file__)); out = {}; t0 = time.time()
n, dx = 2**18, 0.1; Ls = np.logspace(0, 3.3, 14)
fit = lambda L, s, lo=10, hi=2000: float(np.polyfit(np.log(L[(L >= lo) & (L <= hi)]), np.log(s[(L >= lo) & (L <= hi)]), 1)[0])

# E1: short-range churn (correlated over 1 length unit), sound speed varies by ~20%
k1 = fl.churn(n, dx, strength=0.2, corr_len=1.0, rng=np.random.default_rng(1))
E1 = {}
for v in (0.0, 0.2, 0.35):
    s = fl.settling(k1, v, dx, Ls); E1[str(v)] = dict(spread=s.tolist(), slope=fit(Ls, s), k_eff=fl.effective_dial(k1, v))
out["E1_short_range"] = dict(lengths=Ls.tolist(), mean_k=float(k1.mean()), runs=E1)

# E2: churn with structure at every scale (power spectrum ~ |q|^-b), flow 0.3
E2 = {}
for b in (0.0, 0.5, 0.8, 1.2):
    kb = fl.churn(n, dx, strength=0.2, corr_len=0.5, slope=b, rng=np.random.default_rng(2))
    s = fl.settling(kb, 0.3, dx, Ls); E2[str(b)] = dict(spread=s.tolist(), slope=fit(Ls, s), predicted=min(0.0, -(1 - b)/2))
out["E2_every_scale"] = E2

# E3: push the flow toward the slowest sound: the law's correction grows, then local walls open
vs = np.linspace(0, 0.6, 61); cmin = float((-1/k1).min())
E3 = dict(v=vs.tolist(), slowest_sound=cmin, k_eff=[], k_mean=float(k1.mean()), time_true=[], time_from_mean_dial=[], wall_share=[])
for v in vs:
    E3["wall_share"].append(fl.local_walls(k1, v)); ke = fl.effective_dial(k1, v); E3["k_eff"].append(ke)
    E3["time_true"].append(float(np.mean(-k1/(1 + k1*v))) if ke is not None else None)
    km = k1.mean(); E3["time_from_mean_dial"].append(float(-km/(1 + km*v)))
out["E3_toward_the_wall"] = E3
first_wall = next((float(v) for v, w in zip(vs, E3["wall_share"]) if w > 0), None)
out["E3_first_wall_at_flow"] = first_wall
i = max(j for j, w in enumerate(E3["wall_share"]) if w == 0)
out["E3_mean_dial_error_just_before_wall"] = float(abs(E3["time_from_mean_dial"][i]/E3["time_true"][i] - 1)); out["E3_flow_there"] = float(vs[i])

# 2D picture: a churning dial field and its patch averages
m = 512; q = np.fft.fftfreq(m)*2*np.pi; QX, QY = np.meshgrid(q, q); rng = np.random.default_rng(5)
g = np.real(np.fft.ifft2(np.sqrt(1/(1 + (np.hypot(QX, QY)*3)**2)**2)*(rng.standard_normal((m, m)) + 1j*rng.standard_normal((m, m)))))
g = (g - g.mean())/g.std(); k2 = -np.exp(0.5*g)
def patches(f, p): return f.reshape(m//p, p, m//p, p).mean(axis=(1, 3))
out["2D_patch_spread"] = {str(p): float(patches(k2, p).std()/abs(k2.mean())) for p in (1, 16, 64)}
out["seconds"] = time.time() - t0
json.dump(out, open(os.path.join(D, "churn_results.json"), "w"), indent=1)

fig = plt.figure(figsize=(13, 9)); gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.05])
for j, p in enumerate((1, 16, 64)):
    a = fig.add_subplot(gs[0, j]); a.imshow(patches(k2, p), cmap="RdBu", vmin=-2.2, vmax=-0.2, interpolation="nearest")
    a.set_xticks([]); a.set_yticks([])
    a.set_title(["(a) churning dial, fine grain (red = slow sound)", "(b) averaged over patches 16 wide", "(c) averaged over patches 64 wide"][j]
                + f"\nspread {out['2D_patch_spread'][str(p)]:.0%} of the mean dial")
a = fig.add_subplot(gs[1, 0])
for v, c in (("0.0", "C0"), ("0.2", "C1"), ("0.35", "C3")):
    a.loglog(Ls, E1[v]["spread"], c + "-o", ms=4, label=f"flow {v} (∝ L^{E1[v]['slope']:.2f})")
a.set_xlabel("patch length L (correlation lengths)"); a.set_ylabel("spread of the patch's effective dial")
a.set_title("(d) Short-range churn settles\nlike 1/√L at every flow"); a.legend(fontsize=8.5); a.grid(alpha=.3, which="both")
a = fig.add_subplot(gs[1, 1])
for b, c in zip(E2, ("C0", "C2", "C1", "C3")):
    a.loglog(Ls, E2[b]["spread"], c + "-o", ms=4, label=f"b = {b}: ∝ L^{E2[b]['slope']:.2f} (expect {E2[b]['predicted']:.2f})")
a.set_xlabel("patch length L"); a.set_title("(e) Churn at every scale (spectrum ∝ q^-b):\nsettles slower, and barely once b ≥ 1")
a.legend(fontsize=8); a.grid(alpha=.3, which="both")
a = fig.add_subplot(gs[1, 2]); tt = np.array([np.nan if t is None else t for t in E3["time_true"]])
a.plot(vs, tt, "k", lw=3, label="true upstream time per length")
a.plot(vs, E3["time_from_mean_dial"], "C3--", lw=2, label="from the plain average dial")
if first_wall: a.axvspan(first_wall, vs[-1], color="0.85", label="local walls open (no smooth space)")
a.set_xlabel("flow speed (sound speed averages 1)"); a.set_ylabel("upstream travel time per length")
a.set_title(f"(f) The plain average drifts ({out['E3_mean_dial_error_just_before_wall']:.0%} off at flow {out['E3_flow_there']:.2f}),\nthen local walls open and no smooth dial exists")
a.legend(fontsize=8); a.grid(alpha=.3)
fig.suptitle("Worked example 3: a churning dial, seen from far away", fontsize=14); fig.tight_layout()
fig.savefig(os.path.join(D, "figures/ex3-churning-dial.png"), dpi=115)
