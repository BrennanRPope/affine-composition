"""DRAFT. Round 36: does the time study's chain give every small patch of horizon the same entropy per area?

Round 35 found that Jacobson's route (time-study/einstein/) gives Einstein's equations, and with them the consistency
rule and 41/16, if every small patch of horizon holds the same entropy per area eta, wherever it is and whichever way
it faces. The time study's chain gives an area law (its J5) but assumed that sameness. Here it is tested with the same
model as J5 (neighbour-only coupled oscillators, its ground state), in a flat 2D slice (a 2+1 world) to keep it cheap.

Entropy per unit boundary length is measured on strips, which have straight edges and no corners, so nothing but the
edge itself contributes. On an N x N torus, a strip of sites with (p i + q j) mod N < w has two edges, each of length
N sqrt(p^2 + q^2), at angle atan(q/p) to the grid. The mass m is in units of the step size, so m -> 0 is the chain
being refined relative to everything physical.

1. Place (HP1). eta depends on what's around only through m x step: across m = 0.2..0.6 it moves smoothly, by about
   the same slope in every direction. For real particles m x step is ~1e-20, so any two places with the same step size
   get the same eta.
2. Direction on a square grid (HP2). A diagonal edge holds about 11% more entropy per length than an edge along the
   grid at m = 0.2 (13% at 0.45), and the gap shrinks only to about 9% as m -> 0: refining the grid doesn't remove it,
   because eta is set at the step size, which is exactly where the grid lives.
3. Rounder steps (HP3). Adding diagonal neighbours (weights 2/3 along the grid, 1/6 on diagonals, which makes long
   waves travel the same in every direction) shrinks the gap only to about 8%.
4. A grid-free chain (HP4). Points scattered at random (Poisson), each coupled to neighbours within a fixed distance:
   over 60 scatterings, diagonal / straight = 1.017 +/- 0.013, the same in every direction within the noise.

What it means: Jacobson's last step needs eta not to depend on the light direction k; with eta(k) the equation reads
R_ab k^a k^b = (2 pi / eta(k)) T_ab k^a k^b, which isn't a tensor equation, so it isn't Einstein's. A cubic grid has
square or cubic symmetry, which makes every rank-2 law isotropic (Lean: `square_symmetric_form`), so the grid can only
show up at fourth order in direction, which is exactly the kind of eta(k) that breaks that step.

    python3 horizon_patches.py     # writes horizon_patches.json (about 2 minutes, under 1 GB)
"""
import json, os, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def entropy(XA, PA):
    nu = np.sqrt(np.clip(np.linalg.eigvals(XA @ PA).real, 0.25, None))
    nu = nu[nu > 0.5 + 1e-12]
    return float(np.sum((nu + .5)*np.log(nu + .5) - (nu - .5)*np.log(nu - .5)))


def grid_correlators(N, m, diag=0.0):
    """Ground-state X = <phi phi>, P = <pi pi> on an N x N torus; diag = weight on diagonal bonds (0 or 1/6)."""
    k = 2*np.pi*np.fft.fftfreq(N)
    kx, ky = np.meshgrid(k, k, indexing='ij')
    a, b = 1.0 - 2*diag, diag
    w = np.sqrt(m**2 + a*(4 - 2*np.cos(kx) - 2*np.cos(ky)) + b*(4 - 2*np.cos(kx + ky) - 2*np.cos(kx - ky)))
    return np.real(np.fft.ifft2(0.5/w)), np.real(np.fft.ifft2(0.5*w))


def grid_strip_eta(N, m, p, q, w, diag=0.0):
    X, P = grid_correlators(N, m, diag)
    s = np.array([(i, j) for i in range(N) for j in range(N) if (p*i + q*j) % N < w])
    dx = (s[:, None, 0] - s[None, :, 0]) % N
    dy = (s[:, None, 1] - s[None, :, 1]) % N
    return entropy(X[dx, dy], P[dx, dy])/(2*N*np.hypot(p, q))


def direction_table():
    rows = []
    for diag in (0.0, 1/6):
        for m, N in ((0.2, 64), (0.3, 48), (0.45, 48), (0.6, 48)):
            width = 26 if m == 0.2 else 9
            e = {f"{p},{q}": grid_strip_eta(N, m, p, q, int(round(width*np.hypot(p, q))), diag)
                 for (p, q) in ((1, 0), (2, 1), (1, 1))}
            rows.append({"steps": "rounder" if diag else "nearest", "m": m, "eta": e,
                         "diag_over_axis": e["1,1"]/e["1,0"], "tilted_over_axis": e["2,1"]/e["1,0"]})
    return rows


def random_chain(Lb, seed, m=0.45, rc=1.6):
    rng = np.random.default_rng(seed)
    n = rng.poisson(Lb*Lb)
    pts = rng.random((n, 2))*Lb
    d = pts[:, None, :] - pts[None, :, :]
    d -= Lb*np.round(d/Lb)
    r = np.hypot(d[..., 0], d[..., 1])
    W = ((r < rc) & (r > 0)).astype(float)
    K = (np.diag(W.sum(1)) - W)/np.mean(W.sum(1))*4 + m*m*np.eye(n)    # same average stiffness as the grid
    wv, V = np.linalg.eigh(K)
    return pts, 0.5*(V*wv**-0.5) @ V.T, 0.5*(V*wv**0.5) @ V.T


def random_strips(pts, X, P, Lb, width=12.0):
    x, y = pts[:, 0], pts[:, 1]
    out = {}
    for name, u, scale in (("0", x, 1.0), ("90", y, 1.0), ("45", (x + y) % Lb, np.sqrt(2)), ("135", (x - y) % Lb, np.sqrt(2))):
        A = np.where(u < width*scale)[0]
        out[name] = entropy(X[np.ix_(A, A)], P[np.ix_(A, A)])/(2*Lb*scale)
    return out


def random_ratio(n_seeds=60, Lb=40):
    a = []
    for seed in range(n_seeds):
        pts, X, P = random_chain(Lb, seed)
        r = random_strips(pts, X, P, Lb)
        a.append([r["0"], r["90"], r["45"], r["135"]])
    a = np.array(a)
    ax, dg = a[:, :2].mean(1), a[:, 2:].mean(1)
    rng = np.random.default_rng(1)
    bs = [dg[i].mean()/ax[i].mean() for i in (rng.integers(0, len(a), len(a)) for _ in range(2000))]
    return {"ratio": float(dg.mean()/ax.mean()), "err": float(np.std(bs)), "eta_axis": float(ax.mean()),
            "eta_diag": float(dg.mean()), "seeds": n_seeds, "m": 0.45}


def extrapolate(rows, steps):
    r = [x for x in rows if x["steps"] == steps]
    ms = np.array([x["m"] for x in r]); rat = np.array([x["diag_over_axis"] for x in r])
    c = np.polyfit(ms, rat, 1)
    return float(np.polyval(c, 0.0))


def mass_slopes(rows):
    """d eta / d m per direction (nearest steps), from m = 0.3 to 0.6."""
    r = {x["m"]: x["eta"] for x in rows if x["steps"] == "nearest"}
    return {k: (r[0.6][k] - r[0.3][k])/0.3 for k in r[0.3]}


def main():
    t = time.time()
    rows = direction_table()
    rnd = random_ratio()
    sl = mass_slopes(rows)
    out = {"rows": rows, "random_chain": rnd,
           "extrapolated_diag_over_axis": {"nearest": extrapolate(rows, "nearest"), "rounder": extrapolate(rows, "rounder")},
           "mass_slopes": sl, "mass_slope_spread": (max(sl.values()) - min(sl.values()))/abs(np.mean(list(sl.values()))),
           "seconds": round(time.time() - t)}
    json.dump(out, open(os.path.join(HERE, "horizon_patches.json"), "w"), indent=2)
    print(json.dumps({k: v for k, v in out.items() if k != "rows"}, indent=2))
    return out


if __name__ == "__main__":
    main()
