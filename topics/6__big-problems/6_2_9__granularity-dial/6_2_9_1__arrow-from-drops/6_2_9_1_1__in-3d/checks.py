"""6.2.9.1.1 checks: does the arrow-from-drops rule of 6.2.9.1 hold in 3D turbulence? Reads runs_results.json
(from runs.py); two small live checks of the 3D tools. Each check well under a second."""
import json, sys, time
import numpy as np

t = time.time()
J = json.load(open("runs_results.json"))
R, INFO = J["cases"], J["info"]
res = []


def check(name, ok, detail=""):
    res.append(bool(ok))
    print(("PASS" if ok else "FAIL"), name, f" [{detail}]" if detail else "")


G = {r["T"]: r for r in R if r["name"] == "growth"}


def stretched(r):
    """Each drop stretched by the flow over the time it still has to run before it is home (interpolating the
    measured growth), added in squares: the error map e -> m e + d at m > 1, the law at k = (m - 1)/d > 0."""
    g, d, e = G[r["T"]], np.array(r["drops"]), r["every"]
    n = len(d) // 2
    left = np.r_[np.arange(1, n + 1) * e, r["T"] - np.arange(1, n + 1) * e]
    gr = np.exp(np.interp(left, np.r_[0, g["taus"]], np.log(np.r_[1, g["all"]])))
    return float(np.sqrt(np.sum((d * gr) ** 2)))


cases = [r for r in R if "back" in r and r["name"] != "exact" and r["every"] == 0.125]
small = [r for r in cases if r["D"] < 0.15]
big = [r for r in cases if r["D"] > 0.3 and r["T"] >= 0.5]
exact = sorted([r for r in R if r["name"] == "exact"], key=lambda r: r["T"])

eb = [r["back"] for r in exact]
check("X1 the exact 3D solver, run out and back with no viscosity, comes home within 2e-3 up to T = 2",
      max(eb) < 2e-3, f"T {', '.join(str(r['T']) for r in exact)}: {', '.join(f'{x:.1e}' for x in eb)}")
g = [G[T]["all"][-1] for T in (0.25, 0.5, 1.0, 2.0)]
check("X2 3D turbulence stretches a small error fast: under 1.5x by T = 0.25, over 100x by T = 2",
      g[0] < 1.5 and g[3] > 100, f"growth {', '.join(f'{x:.1f}' for x in g)}")
check("X3 the dropped part is noise-like here too: about 9% of wavelet triples kept, over 75% of enstrophy",
      0.05 < INFO["kept"] < 0.15 and INFO["enstrophy_kept"] > 0.75,
      f"kept {INFO['kept']:.3f}, enstrophy {INFO['enstrophy_kept']:.2f}, kurtosis of dropped {INFO['kurtosis']:.1f}")
bd = {T: max(r["back"] / r["D"] for r in small if r["T"] == T) for T in (0.25, 0.5, 1.0, 2.0)}
check("R1 bound: the squares rule fails for small drops in 3D, and worse the longer the run: back/D passes 2 by "
      "T = 0.5 and 20 by T = 2", bd[0.5] > 2 and bd[2.0] > 20 and all(np.diff(list(bd.values())) > 0),
      ", ".join(f"T {T}: {v:.1f}" for T, v in bd.items()))
bs = [r["back"] / r["S"] for r in small if r["T"] >= 1]
check("R2 at T = 1 and 2 small drops come back larger than even their plain sum: the flow amplifies them",
      min(bs) > 1.2, f"back/sum {', '.join(f'{x:.1f}' for x in bs)}")
q = [stretched(r) / r["back"] for r in small]
dr = [r["back"] / r["D"] for r in small]
check("R3 drops stretched by the flow before they get home (the law at k > 0) predict the small-drop back error "
      "within a factor of 2.2, across T = 0.25 to 2, where D misses by up to 48x",
      0.45 < min(q) and max(q) < 2.2 and max(dr) > 20,
      f"{len(small)} cases; stretched/back {min(q):.2f} to {max(q):.2f}; back/D {min(dr):.1f} to {max(dr):.1f}")
bb = [r["back"] for r in big]
br = [r["back"] / r["D"] for r in big]
check("R4 big drops lose the field outright: back error saturates at order one (0.5 to 1.05), so back/D stays "
      "0.65 to 1.65 for every setting, the graphics solver included", min(bb) > 0.5 and max(bb) < 1.05
      and 0.65 < min(br) and max(br) < 1.65, f"{len(big)} cases; back {min(bb):.2f} to {max(bb):.2f}; "
      f"back/D {min(br):.2f} to {max(br):.2f}")
st = [r for r in cases if r["name"] == "stam"]
check("S1 the graphics solver in 3D sits on back ≈ D (not on the plain sum as in 2D), inside that saturated band",
      all(0.8 < r["back"] / r["D"] < 1.2 and r["back"] / r["S"] < 0.6 for r in st),
      ", ".join(f"T {r['T']}: back/D {r['back'] / r['D']:.2f}, back/sum {r['back'] / r['S']:.2f}" for r in st))
iv = [r for r in R if r["name"] == "hard:0.5" and r["T"] == 0.5]
Dv = [r["D"] for r in iv]; Sv = [r["S"] for r in iv]
check("I1 as in 2D, D hardly depends on how often the coherent split acts (interval 1/16 to 1/4), while the "
      "plain sum changes 1.6x", max(Dv) / min(Dv) < 1.3 and max(Sv) / min(Sv) > 1.4,
      f"D varies {max(Dv) / min(Dv):.2f}x, sum {max(Sv) / min(Sv):.2f}x")

from arrow3d import Box3, wavedec3, waverec3, rel
box = Box3(16)
rng = np.random.default_rng(3)
uh = box.proj(np.array([box.f(rng.standard_normal((16, 16, 16))) for _ in range(3)])) * box.mask
uh[:, 0, 0, 0] = 0  # no mean flow: vorticity cannot carry it
u = np.array([box.b(x) for x in uh])
uh = np.array([box.f(x) for x in u])
div = np.abs(box.KX * uh[0] + box.KY * uh[1] + box.KZ * uh[2]).max()
check("L1 live: the 3D solver's velocity is divergence-free, and velocity -> vorticity -> velocity comes back",
      div < 1e-9 and rel(box.from_vort(box.vort(u)), u) < 1e-12, f"div {div:.1e}, round trip {rel(box.from_vort(box.vort(u)), u):.1e}")
f = rng.standard_normal((16, 16, 16))
check("L2 live: the 3D wavelet split and rebuild is exact", rel(waverec3(wavedec3(f, 2)), f) < 1e-12)
print(f"{sum(res)} of {len(res)} pass  ({time.time() - t:.2f} s)")
if __name__ == "__main__":
    sys.exit(0 if all(res) else 1)
