"""Round 37 (DRAFT): does a polar chain, or a chain scattered at random through space AND time, give
every horizon patch the same entropy per area, including horizons that move?

Part A (polar, space only, the round-36 oscillator chain): points on rings (ring spacing 1, round(2 pi k)
points on ring k) and on a sunflower spiral, linked within a distance rc. Entropy per length of a radial
edge (half-disk cut, outer radius 18 vs 26 differenced so the corners cancel) against a ring-tangent edge
(slope of S against 2 pi R for centred disks). The square grid's axis-vs-diagonal gap is the calibration.

Part B (moving horizons, 1+1 spacetime): the Sorkin-Johnston vacuum of a massless field on a causal set
(G_R = C/2, i Delta = (i/2)(C - C^T), W = positive part of i Delta), with the Sorkin-Yazdi 2018 double
truncation at sqrt(N)/(4 pi). Spacetime entanglement entropy S = sum mu ln|mu| from W_A v = mu i Delta_A v.
A sub-diamond of a horizon moving with rapidity y has light-cone sides ell e^y by ell e^-y: same area.
Compared: points sprinkled at random (Poisson) vs a rest-frame square grid of the same density.

Known: SJ vacuum (Johnston 2009, Afshordi-Aslanbeigi-Sorkin 2012), SJ entanglement entropy and the
truncation (Sorkin-Yazdi 2018), Poisson sprinkling is boost invariant in distribution
(Bombelli-Henson-Sorkin 2009). Ours: using it as the test of round 36's 'same eta for every patch'
condition for Jacobson's 1995 derivation, side by side with a grid.
"""
import json, os, time, resource
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


# ------------------------------------------------------------------ Part A: polar chains (space only)
def entropy(XA, PA):
    nu = np.sqrt(np.clip(np.linalg.eigvals(XA @ PA).real, 0.25, None)); nu = nu[nu > 0.5 + 1e-12]
    return float(np.sum((nu + .5)*np.log(nu + .5) - (nu - .5)*np.log(nu - .5)))


def chain(pts, m=0.45, rc=1.6):
    d = pts[:, None, :] - pts[None, :, :]; r = np.hypot(d[..., 0], d[..., 1])
    W = ((r < rc) & (r > 0)).astype(float)
    K = (np.diag(W.sum(1)) - W)/np.median(W.sum(1))*4 + m*m*np.eye(len(pts))
    w, V = np.linalg.eigh(K)
    return 0.5*(V*w**-0.5) @ V.T, 0.5*(V*w**0.5) @ V.T


def polar_rings(Rout):
    pts = [(0.0, 0.0)]
    for k in range(1, int(Rout) + 1):
        n = int(round(2*np.pi*k)); th = 2*np.pi*np.arange(n)/n
        pts += list(zip(k*np.cos(th), k*np.sin(th)))
    return np.array(pts)


def sunflower(Rout):
    n = int(np.pi*Rout**2); i = np.arange(n) + 0.5
    r = np.sqrt(i/np.pi); th = i*np.pi*(3 - np.sqrt(5))
    return np.c_[r*np.cos(th), r*np.sin(th)]


def square(Rout):
    g = np.arange(-int(Rout), int(Rout) + 1); X, Y = np.meshgrid(g, g)
    p = np.c_[X.ravel(), Y.ravel()].astype(float); return p[np.hypot(p[:, 0], p[:, 1]) <= Rout]


def half_S(pts, X, P, phi):
    n = np.array([-np.sin(phi), np.cos(phi)])
    A = np.where(pts @ n > 1e-9)[0]
    return entropy(X[np.ix_(A, A)], P[np.ix_(A, A)])


def eta_line(make, phi, rc, R1=18, R2=26):
    S = []
    for Ro in (R1, R2):
        pts = make(Ro); X, P = chain(pts, rc=rc); S.append(half_S(pts, X, P, phi))
    return (S[1] - S[0])/(2*(R2 - R1))


def eta_circle(make, rc, Ro=26, radii=(6.5, 9.5, 12.5, 15.5, 18.5)):
    pts = make(Ro); X, P = chain(pts, rc=rc); S = []
    for R in radii:
        A = np.where(np.hypot(pts[:, 0], pts[:, 1]) < R)[0]; S.append(entropy(X[np.ix_(A, A)], P[np.ix_(A, A)]))
    x = 2*np.pi*np.array(radii); c = np.polyfit(x, S, 1)
    return float(c[0]), float(np.max(np.abs(np.polyval(c, x) - S)))


# ------------------------------------------------------------------ Part B: moving horizons on a causal set
def causal_lc(pts):
    """C[i, j] = 1 when point j is in the causal past of point i (inside or on the light cone)."""
    dt = pts[:, None, 0] - pts[None, :, 0]; dx = np.abs(pts[:, None, 1] - pts[None, :, 1])
    return ((dt > 0) & (dt >= dx - 1e-12)).astype(float)


def sprinkle(L, rho, seed):
    rng = np.random.default_rng(seed); n = rng.poisson(rho*L*L)
    u, v = rng.random(n)*L, rng.random(n)*L
    return np.c_[(u + v)/np.sqrt(2), (u - v)/np.sqrt(2)], np.c_[u, v]


def grid(L, a):
    g = np.arange(-L, 2*L, a)
    T, X = np.meshgrid(g, g); p = np.c_[T.ravel(), X.ravel()]
    u = (p[:, 0] + p[:, 1])/np.sqrt(2); v = (p[:, 0] - p[:, 1])/np.sqrt(2)
    ok = (u > 0) & (u < L) & (v > 0) & (v < L)
    return p[ok], np.c_[u[ok], v[ok]]


def in_sub(uv, L, ell, y):
    hu = ell*np.exp(y)/2; hv = ell*np.exp(-y)/2
    return (np.abs(uv[:, 0] - L/2) < hu) & (np.abs(uv[:, 1] - L/2) < hv)


def boost(pts, y):
    """Boost (t, x) points by rapidity y."""
    ch, sh = np.cosh(y), np.sinh(y)
    return np.c_[ch*pts[:, 0] + sh*pts[:, 1], sh*pts[:, 0] + ch*pts[:, 1]]


def big(pts):
    C = causal_lc(pts); N = len(pts); H = 0.5j*(C - C.T)
    lam, V = np.linalg.eigh(H); c = np.sqrt(N)/(4*np.pi)
    kp = lam > c; kt = np.abs(lam) > c
    W = (V[:, kp]*lam[kp]) @ V[:, kp].conj().T
    Ht = (V[:, kt]*lam[kt]) @ V[:, kt].conj().T
    return W, Ht


def sub(W, Ht, inA):
    A = np.where(inA)[0]; HA = Ht[np.ix_(A, A)]; WA = W[np.ix_(A, A)]
    s, U = np.linalg.eigh(HA); k = np.abs(s) > np.sqrt(len(A))/(4*np.pi); U = U[:, k]; s = s[k]
    mu = np.linalg.eigvals((U.conj().T @ WA @ U)/s[:, None]).real
    mu = mu[(np.abs(mu) > 1e-12) & (np.abs(mu - 1) > 1e-12)]
    return float(np.sum(mu*np.log(np.abs(mu)))), int(len(A))


def boost_links_same(n=2000, y=0.5, seed=7):
    """Exact symmetry: boosting every point leaves every causal link the same."""
    p, _ = sprinkle(1.0, n, seed)
    return bool(np.array_equal(causal_lc(p), causal_lc(boost(p, y))))


def main(rho=5000, ell=0.2, ys=(0.0, 0.25, 0.5), seeds=8):
    t0 = time.time(); out = {"draft": True}
    # Part A
    ax, dg = eta_line(square, 0.0, 1.1), eta_line(square, np.pi/4, 1.1)
    out["square_calibration"] = {"axis": ax, "diagonal": dg, "diag_over_axis": dg/ax}
    pol = []
    for name, make in (("polar rings", polar_rings), ("sunflower", sunflower)):
        for rc in (1.4, 1.6, 1.8):
            rad = float(np.mean([eta_line(make, phi, rc) for phi in (0.1, 0.9)]))
            tan, res = eta_circle(make, rc)
            pol.append({"chain": name, "rc": rc, "radial_edge": rad, "ring_tangent_edge": tan,
                        "circle_fit_resid": res, "radial_over_tangent": rad/tan})
            print(pol[-1], f"{time.time()-t0:.0f}s", flush=True)
    out["polar"] = pol
    # Part B
    gp, guv = grid(1.0, 1/np.sqrt(rho)); W, Ht = big(gp)
    g = [sub(W, Ht, in_sub(guv, 1.0, ell, y)) for y in ys]
    out["grid"] = {"N": int(len(gp)), "S": [s for s, _ in g], "N_A": [n for _, n in g]}
    print("grid", out["grid"], f"{time.time()-t0:.0f}s", flush=True)
    rs = []
    for sd in range(seeds):
        p, uv = sprinkle(1.0, rho, sd); W, Ht = big(p)
        r = [sub(W, Ht, in_sub(uv, 1.0, ell, y)) for y in ys]
        rs.append({"seed": sd, "N": int(len(p)), "S": [s for s, _ in r], "N_A": [n for _, n in r]})
        print("random", rs[-1], f"{time.time()-t0:.0f}s", flush=True)
    del W, Ht
    S = np.array([r["S"] for r in rs]); d = S - S[:, :1]
    out["random"] = rs
    out["settings"] = {"rho": rho, "ell": ell, "rapidities": list(ys),
                       "speeds_over_c": [float(np.tanh(y)) for y in ys], "seeds": seeds}
    out["grid_change_vs_rest"] = [s/out["grid"]["S"][0] - 1 for s in out["grid"]["S"]]
    out["random_mean_S"] = S.mean(0).tolist()
    out["random_change_vs_rest"] = (d.mean(0)/S[:, 0].mean()).tolist()
    out["random_change_err"] = (d.std(0, ddof=1)/np.sqrt(len(rs))/S[:, 0].mean()).tolist()
    out["boost_links_same"] = boost_links_same()
    out["runtime_s"] = round(time.time() - t0)
    out["peak_MB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024
    json.dump(out, open(os.path.join(HERE, "moving_horizons.json"), "w"), indent=2)
    return out


# ------------------------------------------------------------------ Part C (round 38): is the random points' rise real?
def grid_rect(Lu, Lv, a):
    """Rest-frame square grid of spacing a inside the light-cone rectangle 0 < u < Lu, 0 < v < Lv."""
    R = 2*max(Lu, Lv); g = np.arange(-R, R, a); T, X = np.meshgrid(g, g); p = np.c_[T.ravel(), X.ravel()]
    u = (p[:, 0] + p[:, 1])/np.sqrt(2); v = (p[:, 0] - p[:, 1])/np.sqrt(2)
    ok = (u > 0) & (u < Lu) & (v > 0) & (v < Lv); return p[ok], np.c_[u[ok], v[ok]]


def patch(uv, cu, cv, ell, y):
    return (np.abs(uv[:, 0] - cu) < ell*np.exp(y)/2) & (np.abs(uv[:, 1] - cv) < ell*np.exp(-y)/2)


def main_rise(rho=5000, ells=(0.2, 0.3), ys=(0.0, 0.25, -0.25, 0.5, -0.5), seeds=16):
    """Random points: 16 new scatterings, two patch sizes, horizons moving both ways (region at rest).
    Grid: 9 placements of the patch against the lattice, region at rest vs region moving with the horizon.
    (Random points with the region moving along change by exactly 0: boosting the points maps one case onto the other.)"""
    t0 = time.time(); out = {"draft": True, "rho": rho, "ells": list(ells), "ys": list(ys)}
    rows = []
    for sd in range(seeds):
        p, uv = sprinkle(1.0, rho, 100 + sd); W, Ht = big(p)
        rows.append({"seed": 100 + sd, **{str(e): [sub(W, Ht, in_sub(uv, 1.0, e, y)) for y in ys] for e in ells}})
        del W, Ht; print("seed", sd, f"{time.time()-t0:.0f}s", flush=True)
    out["random_rows"] = rows
    summ = {}
    for e in ells:
        S = np.array([[s for s, _ in r[str(e)]] for r in rows]); base = S[:, 0].mean(); d = {}
        for a in (0.25, 0.5):
            dd = (S[:, ys.index(a)] + S[:, ys.index(-a)])/2 - S[:, 0]
            d[str(a)] = [float(dd.mean()/base), float(dd.std(ddof=1)/np.sqrt(len(rows))/base)]
            for sgn in (a, -a):
                dd1 = S[:, ys.index(sgn)] - S[:, 0]
                d["y=" + str(sgn)] = [float(dd1.mean()/base), float(dd1.std(ddof=1)/np.sqrt(len(rows))/base)]
        summ[str(e)] = d
    out["random_change"] = summ
    a = 1/np.sqrt(rho); ell = 0.2
    offs = [(du, dv) for du in (0, 0.3, 0.6) for dv in (0, 0.45, 0.9)]
    gres = {"rest_region": {}, "comoving_region": {}}
    p, uv = grid_rect(1, 1, a); W, Ht = big(p)
    for y in (0.0, 0.25, 0.5):
        gres["rest_region"][str(y)] = [sub(W, Ht, patch(uv, .5 + du*a, .5 + dv*a, ell, y))[0] for du, dv in offs]
    for y in (0.0, 0.25, 0.5):
        Lu, Lv = np.exp(y), np.exp(-y)
        if y > 0:
            p, uv = grid_rect(Lu, Lv, a); W, Ht = big(p)
        gres["comoving_region"][str(y)] = [sub(W, Ht, patch(uv, Lu/2 + du*a, Lv/2 + dv*a, ell, y))[0] for du, dv in offs]
    del W, Ht
    out["grid_placements"] = gres
    gch = {}
    for k, d in gres.items():
        m = {y: np.mean(v) for y, v in d.items()}; e = {y: np.std(v, ddof=1)/np.sqrt(len(v)) for y, v in d.items()}
        gch[k] = {y: [float(m[y]/m["0.0"] - 1), float(np.hypot(e[y], e["0.0"])/m["0.0"])] for y in ("0.25", "0.5")}
    out["grid_change"] = gch
    out["runtime_s"] = round(time.time() - t0)
    out["peak_MB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024
    json.dump(out, open(os.path.join(HERE, "moving_horizons_rise.json"), "w"), indent=2)
    return out


if __name__ == "__main__":
    import sys
    if "rise" in sys.argv:
        o = main_rise(); print(json.dumps({k: o[k] for k in ("random_change", "grid_change", "runtime_s", "peak_MB")}, indent=1))
        raise SystemExit
    o = main()
    print(json.dumps({k: o[k] for k in ("grid_change_vs_rest", "random_change_vs_rest", "random_change_err",
                                        "boost_links_same", "runtime_s", "peak_MB")}, indent=1))
