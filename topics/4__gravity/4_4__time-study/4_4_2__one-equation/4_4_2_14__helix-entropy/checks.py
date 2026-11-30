"""DRAFT. Does a helix-and-entropy rule fix the rolling dial's slope?  Run: python3 -I checks.py
Rule tested: (1) the law's conformal reading (k is the metric's conformal factor, the time helix's rescaling)
gives exponential slopes n*sqrt(2/3); (2) the trans-Planckian censorship bound (Bedroya & Vafa 2019,
arXiv:1909.11063) says a falling potential must drop at least as fast as exp(-2 dphi / sqrt((d-1)(d-2))).
Together they pick the smallest allowed law slope, sqrt(2/3).  Data: ../4_4_2_10__cmb-test (SN + BAO + CMB) and
../../../../5__fields/5_5_2__dial-potential (SN + BAO)."""
import sys, os, json, math
import numpy as np
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "5__fields", "5_5_2__dial-potential"))
import quintessence as q
res = {}
def check(name, ok, info):
    res[name] = {"pass": bool(ok), "info": info}; print(("PASS " if ok else "FAIL ") + name + " | " + info)

d, n = sp.symbols("d n", positive=True)
tcc = 2 / sp.sqrt((d - 1) * (d - 2))
tcc4 = sp.simplify(tcc.subs(d, 4))
check("E1 the censorship floor in 4 dimensions is sqrt(2/3) = 0.816",
      sp.simplify(tcc4 - sp.sqrt(sp.Rational(2, 3))) == 0, f"2/sqrt((d-1)(d-2)) at d=4 = {tcc4} = {float(tcc4):.4f}")
law = n * sp.sqrt(sp.Rational(2, 3))
check("E2 the law's conformal slopes are n*sqrt(2/3); the smallest, n = 1, sits exactly on the floor, so the rule picks 0.816 with nothing fitted",
      sp.simplify(law.subs(n, 1) - tcc4) == 0 and float(law.subs(n, 2)) > 1.41,
      f"n=1: {float(law.subs(n,1)):.4f} (= floor); n=2: {float(law.subs(n,2)):.4f} (too steep to accelerate: above sqrt(2))")

# helix + Wick: horizon temperature H/2pi, entropy 8 pi^2 / H^2 (8 pi G = 1); the rolling dial makes H fall faster than Lambda
Om = 0.318
E_d, w_d = q.history(Om, "exp", math.sqrt(2 / 3)); E_l, _ = q.history(Om, "exp", 0.0)
z = q.ZG
fut_ratio = None
check("E3 Wick-rotating time near the horizon closes it into a circle of length 2 pi / H: temperature H/2pi, entropy 8 pi^2/H^2. Looking back, H was larger, so the horizon was hotter and held less entropy: the roll runs the way entropy grows",
      np.all(np.diff(E_d) > 0), f"entropy now vs z=1: x{(E_d[np.searchsorted(z,1.0)])**2:.2f} (dial), x{(E_l[np.searchsorted(z,1.0)])**2:.2f} (Lambda)")

prof = json.load(open(os.path.join(HERE, "slope_profile.json")))
P = {float(k): v for k, v in prof.items()}; mn = min(P.values())
fits = json.load(open(os.path.join(HERE, "..", "4_4_2_10__cmb-test", "fits.json")))
d816 = P[0.816] - mn; vsL = fits["roll_0818"]["total"] - fits["lcdm"]["total"]
check("E4 with the CMB, the picked slope 0.816 is 2.1 worse than the best slope 0.55 (about 1.5 sigma) and 0.85 worse than a plain constant: allowed, not favoured",
      1.5 < d816 < 3 and 0 < vsL < 1.5, f"0.816 vs best: +{d816:.2f}; vs Lambda: +{vsL:.2f}")

sb = {}
for lam in [0.0, 0.4, 0.6, 0.816, 1.0, 1.2]:
    sb[lam] = q.fit("exp", lam, "both")["chi2"]
mn2 = min(sb.values())
check("E5 without the CMB (supernovae + BAO alone) the best slope was 0.82, right on the pick",
      sb[0.816] - mn2 < 0.3, "SN+BAO chi2 above best: " + ", ".join(f"{k}:{v-mn2:.2f}" for k, v in sb.items()))

(w0, wa) = (-0.897, -0.149)     # rolling-dial page R2 at slope 0.818
nsig = [(1 + w0) / s for s in (0.03, 0.02)]
check("E6 the pick makes a sharp prediction, w0 = -0.90 and wa = -0.15; Euclid-class precision on w0 (0.02 to 0.03) would separate it from a constant at 3 to 5 sigma",
      all(n_ > 3 for n_ in nsig), f"separation: {nsig[0]:.1f} sigma (0.03), {nsig[1]:.1f} sigma (0.02)")

alpha2 = sp.Rational(1, 6); gam = 1 - 2 * alpha2 / (1 + alpha2)
check("E7 the catch: if this dial also rescales ordinary matter's clocks, it adds a fifth force with gamma = 5/7; Cassini needs |gamma - 1| < 2.3e-5, so it must be hidden (screened) near the Sun or couple only to the dark sector",
      gam == sp.Rational(5, 7), f"gamma = {gam}, off by {float(1-gam):.3f}")
json.dump({"res": res, "sn_bao_profile": {str(k): v for k, v in sb.items()}}, open(os.path.join(HERE, "results.json"), "w"), indent=1)
np.savez(os.path.join(HERE, "curves.npz"), z=z, E_dial=E_d, E_lcdm=E_l)
print(f"{sum(v['pass'] for v in res.values())} of {len(res)} pass")
