"""Round 40 (DRAFT): which cutoff, if any, gives a clean area law for Part 32's 2+1 entanglement entropy?
Same ~5000 random points (3 scatterings), patches of proper height 0.25-0.45, seven cutoff rules: keep the
c N^(2/3) strongest modes (c = 0.25, 0.5, 1, 2), keep modes above a fixed fraction of the largest (same scale in
the region and the patch), or cut the region only. Writes horizons_2plus1_cutoffs.json (about 5 minutes, 2.2 GB)."""
import json, os, time, resource
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
from horizons_2plus1 import causal3, in_diamond, tips, sprinkle3
rho = 5000/(np.pi/12); taus = (0.25, 0.3, 0.35, 0.4, 0.45); ctr = np.array([0.5, 0, 0]); t0 = time.time()
def spectrum(p):
    C = causal3(p); n = C @ C; tau = (12*(n + 1)/(np.pi*rho))**(1/3)
    G = np.where(C > 0, C/(2*np.pi*tau), 0.0); del n, tau, C
    lam, V = np.linalg.eigh(1j*(G - G.T)); return lam, V
def entropy(WA, HA, keepA):
    s, U = np.linalg.eigh(HA); idx = keepA(s); U = U[:, idx]; s = s[idx]
    if len(s) == 0: return 0.0
    mu = np.linalg.eigvals((U.conj().T @ WA @ U)/s[:, None]).real
    mu = mu[(np.abs(mu) > 1e-12) & (np.abs(mu - 1) > 1e-12)]
    return float(np.sum(mu*np.log(np.abs(mu))))
def top(s, k):  # k largest positive and k most negative
    k = max(1, min(k, len(s)//2)); o = np.argsort(s); return np.r_[o[::-1][:k], o[:k]]
schemes = {}
for c in (0.25, 0.5, 1.0, 2.0):
    schemes[f"count c={c}"] = ("count", c)
for f in (0.02, 0.05):
    schemes[f"same scale {f}"] = ("abs", f)   # keep |lam| > f*max|lam| in both the region and the patch
schemes["region cut only (c=0.5)"] = ("single", 0.5)
res = {k: [] for k in schemes}
for sd in range(3):
    p = sprinkle3(rho, sd); N = len(p); lam, V = spectrum(p); o = np.argsort(lam)
    masks = [np.where(in_diamond(p, *tips(ctr, t, 0.0)))[0] for t in taus]
    for name, (kind, c) in schemes.items():
        if kind in ("count", "single"):
            k = int(round(c*N**(2/3))); pos = o[::-1][:k]; kt = np.r_[pos, o[:k]]
        else:
            thr = c*np.abs(lam).max(); pos = np.where(lam > thr)[0]; kt = np.where(np.abs(lam) > thr)[0]
        W = (V[:, pos]*lam[pos]) @ V[:, pos].conj().T; Ht = (V[:, kt]*lam[kt]) @ V[:, kt].conj().T
        row = []
        for A in masks:
            HA = Ht[np.ix_(A, A)]; WA = W[np.ix_(A, A)]
            if kind == "count": keepA = lambda s, n=len(A): top(s, int(round(c*n**(2/3))))
            elif kind == "abs": keepA = lambda s, t=thr: np.where(np.abs(s) > t)[0]
            else: keepA = lambda s: np.where(np.abs(s) > 1e-8*np.abs(s).max())[0]
            row.append(entropy(WA, HA, keepA))
        res[name].append(row); del W, Ht
    print("seed", sd, "N", N, [len(m) for m in masks], f"{time.time()-t0:.0f}s", flush=True)
    del lam, V
summ = {}
lt = np.log(taus)
for name, rows in res.items():
    S = np.array(rows).mean(0)
    ok = S > 0
    slope = float(np.polyfit(lt[ok], np.log(S[ok]), 1)[0]) if ok.sum() >= 3 else None
    lin = np.polyfit(taus, S, 1); r_lin = float(np.max(np.abs(np.polyval(lin, taus) - S)))
    summ[name] = {"S": S.tolist(), "growth_exponent": slope, "line_intercept": float(lin[1]), "line_resid": r_lin}
    print(f"{name:26s} S={np.round(S,3)} exponent={slope}")
json.dump({"taus": taus, "rho": rho, "raw": res, "summary": summ, "runtime_s": round(time.time()-t0),
           "peak_MB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024}, open(os.path.join(HERE, "horizons_2plus1_cutoffs.json"), "w"), indent=1)
