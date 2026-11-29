"""Round 39 (DRAFT): moving horizons in 2+1 dimensions, random spacetime points vs a cubic grid.

Same test as Part 31 (round 37-38) one dimension up, where a horizon's edge is a circle with real length.
Field: massless, Sorkin-Johnston vacuum on the points. Retarded Green function approximated by C/(2 pi tau), the
2+1 continuum form theta/(2 pi tau), with each pair's proper time tau read off the number of points between them
(volume pi tau^3/12). Cutoff: keep the c N^(2/3) largest modes (c = 0.5), a rule that counts points only, so it picks no
frame. Patches are causal diamonds of proper height tau = 0.4 inside a unit diamond of about 5000 points.
Known: SJ vacuum and spacetime entanglement entropy (Johnston 2009, Sorkin-Yazdi 2018), causal-set Green functions
from counting (Johnston 2008-10). Ours: this grid-vs-random moving-horizon test.
"""
import json, os, time, resource
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
def causal3(p):
    dt = p[:, None, 0] - p[None, :, 0]
    dr = np.hypot(p[:, None, 1] - p[None, :, 1], p[:, None, 2] - p[None, :, 2])
    return ((dt > 0) & (dt >= dr - 1e-12)).astype(float)
def in_diamond(p, a, b):
    """inside the causal diamond with past tip a and future tip b"""
    d1 = p - a; d2 = b - p
    def fut(d): return (d[:, 0] > 0) & (d[:, 0] >= np.hypot(d[:, 1], d[:, 2]))
    return fut(d1) & fut(d2)
def tips(center, tau, y, phi=0.0):
    e = np.array([np.cosh(y), np.sinh(y)*np.cos(phi), np.sinh(y)*np.sin(phi)])*tau/2
    return center - e, center + e
def sprinkle3(rho, seed, T=1.0, y=0.0, phi=0.0):
    rng = np.random.default_rng(seed); a, b = tips(np.array([T/2, 0, 0]), T, y, phi)
    lo = np.minimum(a, b) - np.array([0, T, T]); hi = np.maximum(a, b) + np.array([0, T, T])
    box = rng.random((rng.poisson(rho*np.prod(hi - lo)), 3))*(hi - lo) + lo
    return box[in_diamond(box, a, b)]
def grid3(rho, T=1.0, y=0.0, phi=0.0):
    s = rho**(-1/3); g = np.arange(-1.5*T, 2.5*T, s)
    P = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3)
    a, b = tips(np.array([T/2, 0, 0]), T, y, phi)
    return P[in_diamond(P, a, b)]
def big(p, rho, c):
    C = causal3(p); n = C @ C; N = len(p)
    tau = (12*(n + 1)/(np.pi*rho))**(1/3)
    G = np.where(C > 0, C/(2*np.pi*tau), 0.0); del n, tau
    lam, V = np.linalg.eigh(1j*(G - G.T)); del G, C
    k = int(round(c*N**(2/3)))
    pos = np.argsort(lam)[::-1][:k]; neg = np.argsort(lam)[:k]
    W = (V[:, pos]*lam[pos]) @ V[:, pos].conj().T
    kt = np.r_[pos, neg]; Ht = (V[:, kt]*lam[kt]) @ V[:, kt].conj().T
    return W, Ht
def sub(W, Ht, inA, c):
    A = np.where(inA)[0]; HA = Ht[np.ix_(A, A)]; WA = W[np.ix_(A, A)]
    s, U = np.linalg.eigh(HA); kA = int(round(c*len(A)**(2/3)))
    keep = np.r_[np.argsort(s)[::-1][:kA], np.argsort(s)[:kA]]; U = U[:, keep]; s = s[keep]
    mu = np.linalg.eigvals((U.conj().T @ WA @ U)/s[:, None]).real
    mu = mu[(np.abs(mu) > 1e-12) & (np.abs(mu - 1) > 1e-12)]
    return float(np.sum(mu*np.log(np.abs(mu)))), int(len(A))

def boost3(p, y, phi=0.0):
    ch, sh = np.cosh(y), np.sinh(y); n = np.array([np.cos(phi), np.sin(phi)])
    t, xn = p[:, 0], p[:, 1:] @ n
    perp = p[:, 1:] - np.outer(xn, n)
    t2, x2 = ch*t + sh*xn, sh*t + ch*xn
    return np.c_[t2, perp + np.outer(x2, n)]


def boost_links_same3(n=1000, y=0.5, phi=0.7, seed=5):
    """Exact symmetry: boosting every point leaves every causal link the same, so random points with the region moving
    along with the horizon give exactly the resting answer."""
    p = sprinkle3(n/(np.pi/12), seed)
    return bool(np.array_equal(causal3(p), causal3(boost3(p, y, phi))))


def area_check(rho, c=0.5, seed=0, taus=(0.3, 0.4, 0.5, 0.6)):
    p = sprinkle3(rho, seed); W, Ht = big(p, rho, c); ctr = np.array([0.5, 0, 0])
    return [sub(W, Ht, in_diamond(p, *tips(ctr, t, 0.0)), c) for t in taus]


def main():
    rho = 5000/(np.pi/12); c = 0.5; tau = 0.4; ys = (0.0, 0.25, 0.5); ctr = np.array([0.5, 0, 0]); t0 = time.time()
    out = {"rho": rho, "c": c, "tau": tau, "ys": ys}
    # random points, region at rest: 8 scatterings, 4 boost directions (isotropy) averaged
    rows = []
    for sd in range(8):
        p = sprinkle3(rho, 10 + sd); W, Ht = big(p, rho, c)
        S = {str(y): [sub(W, Ht, in_diamond(p, *tips(ctr, tau, y, ph)), c)[0] for ph in (0, np.pi/2, np.pi, 1.5*np.pi)] for y in ys}
        rows.append({"seed": 10 + sd, "N": len(p), "S": S}); del W, Ht
        print("random", sd, {k: round(np.mean(v), 3) for k, v in S.items()}, f"{time.time()-t0:.0f}s", flush=True)
    out["random"] = rows
    # grid: 9 placements; region at rest (1 big), and region moving with the horizon (along axis and diagonal)
    s = rho**(-1/3); offs = [np.array([0, dx, dt])*s for dx in (0, .33, .66) for dt in (0, .4, .8)]
    offs = [np.array([o[2], o[1], 0.21*s]) for o in offs]
    g = {"rest": {}, "comoving": {}}
    p = grid3(rho); W, Ht = big(p, rho, c); out["grid_N"] = len(p)
    for y in ys:
        for ph in (0.0, np.pi/4):
            g["rest"][f"{y},{ph:.3f}"] = [sub(W, Ht, in_diamond(p, *tips(ctr + o, tau, y, ph)), c)[0] for o in offs]
    print("grid rest", {k: round(np.mean(v), 3) for k, v in g["rest"].items()}, f"{time.time()-t0:.0f}s", flush=True)
    del W, Ht
    for y in ys[1:]:
        for ph in (0.0, np.pi/4):
            p = grid3(rho, y=y, phi=ph); W, Ht = big(p, rho, c)
            cb = tips(ctr, 1.0, y, ph); cc = (cb[0] + cb[1])/2
            g["comoving"][f"{y},{ph:.3f}"] = [sub(W, Ht, in_diamond(p, *tips(cc + o, tau, y, ph)), c)[0] for o in offs]
            del W, Ht
            print("grid comoving", y, ph, round(np.mean(g["comoving"][f"{y},{ph:.3f}"]), 3), len(p), f"{time.time()-t0:.0f}s", flush=True)
    out["grid"] = g; out["runtime_s"] = round(time.time() - t0)
    out["peak_MB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024
    out["area_check"] = {"taus": [0.3, 0.4, 0.5, 0.6], "S_NA": area_check(rho)}
    out["boost_links_same"] = boost_links_same3()
    json.dump(out, open(os.path.join(HERE, "horizons_2plus1.json"), "w"), indent=1)
    return out


if __name__ == "__main__":
    main()
