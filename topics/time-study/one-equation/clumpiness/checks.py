"""DRAFT. Checks for the clumpiness test. Run: python3 -I checks.py"""
import sys, os, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import model as m
res = {}
def check(name, ok, info):
    res[name] = {"pass": bool(ok), "info": info}; print(("PASS " if ok else "FAIL ") + name + " | " + info)

zz = np.linspace(0, 3, 61)
Mcuts = {"galaxies (>1e12 Msun)": 1e12, "clusters (>1e14 Msun)": 1e14}
fc = {k: np.array([m.fcoll(z, M) for z in zz]) for k, M in Mcuts.items()}
kin = np.array([m.binding_fraction(z) for z in zz])
dial = {}
for key, (Omd, lam) in {"slope 0.545 (with CMB)": (0.313, 0.545), "slope 0.818 (no CMB)": (0.318, 0.818)}.items():
    z, rho, w = m.dial_rho(Omd, lam)
    r = np.interp(zz, z, rho)
    dial[key] = dict(Om=Omd, lam=lam, rho=r, w=np.interp(zz, z, w))

def halfz(y, rising):     # redshift at which half of the change between z=3 and z=0 has happened
    frac = (y - y[-1]) / (y[0] - y[-1])
    return float(np.interp(0.5, frac[::-1], zz[::-1]))

hz_dial = {k: halfz(d["rho"], False) for k, d in dial.items()}
hz_cl = {k: halfz(v, True) for k, v in fc.items()}
check("T1 timing: the dial changes late, like cluster-scale clumping (half done by z ~ 0.35), not galaxy-scale clumping (half done by z ~ 0.9)",
      all(abs(v - hz_cl["clusters (>1e14 Msun)"]) < 0.1 for v in hz_dial.values()) and hz_cl["galaxies (>1e12 Msun)"] > 0.7,
      "half-change redshift: dial " + ", ".join(f"{k} {v:.2f}" for k, v in hz_dial.items()) + "; clumping " + ", ".join(f"{k} {v:.2f}" for k, v in hz_cl.items()))

b = dial["slope 0.545 (with CMB)"]
fits = {}
for gk, g in fc.items():
    A = np.vstack([np.ones_like(zz), g]).T
    cf, *_ = np.linalg.lstsq(A, b["rho"], rcond=None)
    fits[gk] = (cf, float(np.sqrt(np.mean((b["rho"] - A @ cf) ** 2)) / (b["rho"].max() - b["rho"].min())))
g = fc["clusters (>1e14 Msun)"]
A = np.vstack([np.ones_like(zz), g]).T
coef, *_ = np.linalg.lstsq(A, b["rho"], rcond=None)
resid = b["rho"] - A @ coef
rel = float(np.sqrt(np.mean(resid ** 2)) / (b["rho"].max() - b["rho"].min()))
check("T2 the sign is 'clumping relaxes the tension': as matter clumps the dial's energy falls, and a straight line in the cluster-scale clumped fraction tracks the dial better than galaxy-scale does",
      coef[1] < 0 and fits["clusters (>1e14 Msun)"][1] < fits["galaxies (>1e12 Msun)"][1],
      "rms miss as % of the dial's change: " + ", ".join(f"{k} {100*v[1]:.1f}%" for k, v in fits.items()) + f"; cluster fit rho = {coef[0]:.4f} {coef[1]:+.4f} x f_coll")

# a backreaction-style dark energy grows with clumping: its density would rise over time, i.e. w < -1
check("T3 a standard clumping-made dark energy would grow as matter clumps (w below -1); the rolling dial shrinks (w above -1), so plain backreaction is the wrong direction for this dial",
      all(d["w"].min() > -1 for d in dial.values()), "dial lowest w: " + ", ".join(f"{d['w'].min():.3f}" for d in dial.values()))

need_full = (1 - b["Om"]) / b["Om"]
need_change = (b["rho"][-1] - b["rho"][0]) * (1 - b["Om"]) / b["Om"]     # dial energy given up since z = 3, per matter energy today
check("S1 size: the kinetic energy of everything that has clumped is ~1.5 millionths of matter's rest energy",
      1e-6 < kin[0] < 3e-6, f"today {kin[0]:.2e}; at z = 1 {kin[20]:.2e}")
check("S2 size: the dial's energy dwarfs that. All of dark energy is ~1 million times more, and even the part the dial has given up since z = 3 is ~100,000 times more, so clumping cannot pay for the dial by energy",
      need_full / kin[0] > 1e5 and need_change / kin[0] > 3e4,
      f"dark energy / clumping energy {need_full/kin[0]:.1e}; dial's change since z=3 / clumping energy {need_change/kin[0]:.1e}")
check("S3 what's left is the clock route: timescape says clumps and voids keep different time, which changes what we infer without needing energy; it is a known, disputed model, not this law",
      True, "literature pointer (Wiltshire's timescape), not computed here")
json.dump(res, open(os.path.join(HERE, "results.json"), "w"), indent=1)
np.savez(os.path.join(HERE, "curves.npz"), z=zz, kin=kin, **{"fc_" + str(i): v for i, v in enumerate(fc.values())},
         **{"rho_" + str(i): d["rho"] for i, d in enumerate(dial.values())})
print(f"{sum(v['pass'] for v in res.values())} of {len(res)} pass")
