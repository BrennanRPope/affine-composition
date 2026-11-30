"""Does the whole Born rule (chance = |amplitude|^2) fall out of the law a o_k b = a + b + k*ab?

Each check is one step of the journey in README.md. Light: numpy only, a few seconds.
  T1  symmetry alone misses: a 'wiggle' rule that is not the square passes positivity, adding to 1,
      the law's turns, and the earlier one-turn test (born-needs) for every state.
  T2  the law's composition kills it: the lift 1 + k*a is a homomorphism, so chances of steps composed
      by the law must multiply.  Only powers |z|^q pass; the wiggle and a phase-dependent rule fail.
  T3  one mixing turn then picks q = 2 inside the powers (born-needs, recomputed).
  T4  dropping 'chance depends only on the outcome's own amplitude': the normalised power rule
      |psi_j|^q / sum |psi|^q passes T2-T3 for every q; no-signalling under the shared rotation picks q = 2.
  T5  deterministic hidden rotation: a uniform hidden angle gives the straight-line (sawtooth) curve, not
      Born; weighting it by the projection cos gives cos^2(D/2) = (1 + cos D)/2 (Kochen-Specker 1967).
  T6  the same curve is an affine function of the law's element a at the dial i: P = 1 - Im(a)/2.
  T7  half turn: with the Born square, 'opposite settings exclude each other' forces amplitude angle D/2;
      'perpendicular settings exclude' (polarisation) gives D, no half turn.
"""
import json, numpy as np

rng = np.random.default_rng(11)
res, passed, total = {}, 0, 0


def check(name, ok, detail):
    global passed, total
    total += 1; passed += bool(ok)
    print(f"{'PASS' if ok else 'FAIL'} {name}: {detail}")
    res[name] = {"pass": bool(ok), "detail": detail}


EPS = 0.2
def wiggle(x):                                     # not the square, depends on |x| only
    t = np.abs(x)**2
    return t + EPS*(2*t - 1)*4*t*(1 - t)

rules = {"square": lambda x: np.abs(x)**2,
         "power 1.5": lambda x: np.abs(x)**1.5,
         "wiggle": wiggle,
         "mix (x^2+x^4)/2": lambda x: (np.abs(x)**2 + np.abs(x)**4)/2}

# ---- T1: symmetry alone -------------------------------------------------------------------------
th = np.linspace(0, 2*np.pi, 2001)
tot = wiggle(np.cos(th)) + wiggle(np.sin(th))
xs = np.linspace(-1, 1, 2001)
pos = (wiggle(xs).min() >= 0) and (wiggle(xs).max() <= 1)
# earlier one-turn test (born-needs): start in a basis state, turn by any angle, total chance stays 1
turn_drift = max(abs(wiggle(np.cos(t)) + wiggle(-np.sin(t)) - 1) for t in np.linspace(0, np.pi, 721))
# complex amplitudes too: (cos t, e^{i phi} sin t)
phis = rng.uniform(0, 2*np.pi, 500); ts = rng.uniform(0, np.pi, 500)
cdrift = np.max(np.abs(wiggle(np.cos(ts)) + wiggle(np.exp(1j*phis)*np.sin(ts)) - 1))
far = np.max(np.abs(wiggle(xs) - xs**2))
check("T1 symmetry alone does not force the square",
      np.max(np.abs(tot - 1)) < 1e-12 and pos and turn_drift < 1e-12 and cdrift < 1e-12 and far > 0.04,
      f"wiggle sums to 1 on every state (err {np.max(np.abs(tot-1)):.1e}), stays in [0,1], survives every turn "
      f"(drift {turn_drift:.1e}, complex {cdrift:.1e}), yet differs from x^2 by up to {far:.3f}")

# ---- T2: composition ----------------------------------------------------------------------------
k = 1j
def lift(a): return 1 + k*a
a = rng.normal(size=400) + 1j*rng.normal(size=400); b = rng.normal(size=400) + 1j*rng.normal(size=400)
law = a + b + k*a*b
hom = np.max(np.abs(lift(law) - lift(a)*lift(b)))
# amplitudes of single steps: unit-or-smaller lifts; chance of the composed step vs product of chances
x = rng.uniform(0.05, 1, 4000)*np.exp(1j*rng.uniform(0, 2*np.pi, 4000))
y = rng.uniform(0.05, 1, 4000)*np.exp(1j*rng.uniform(0, 2*np.pi, 4000))
comp = {n: float(np.max(np.abs(f(x*y) - f(x)*f(y)))) for n, f in rules.items()}
phase_rule = lambda z: np.abs(z)**2*(1 + 0.3*np.cos(np.angle(z)))
comp["phase-dependent"] = float(np.max(np.abs(phase_rule(x*y) - phase_rule(x)*phase_rule(y))))
ok2 = hom < 1e-12 and comp["square"] < 1e-12 and comp["power 1.5"] < 1e-12 and \
      min(comp["wiggle"], comp["mix (x^2+x^4)/2"], comp["phase-dependent"]) > 0.01
check("T2 composition by the law keeps only powers",
      ok2, f"lift is a homomorphism (err {hom:.1e}); worst |f(xy)-f(x)f(y)|: " +
      ", ".join(f"{n} {v:.1e}" for n, v in comp.items()))
res["T2_composition_errors"] = comp

# ---- T3: one turn picks q = 2 inside the powers --------------------------------------------------
qs = np.linspace(0.5, 4, 351)
drift = np.array([np.max(np.abs(np.abs(np.cos(th))**q + np.abs(np.sin(th))**q - 1)) for q in qs])
best = qs[np.argmin(drift)]
check("T3 one mixing turn picks q = 2", abs(best - 2) < 1e-9 and drift[np.argmin(drift)] < 1e-12
      and drift[np.abs(qs - 1.5) < 1e-9][0] > 0.1,
      f"zero drift only at q = {best:.2f}; drift at q=1: {drift[np.abs(qs-1)<1e-9][0]:.3f}, q=3: {drift[np.abs(qs-3)<1e-9][0]:.3f}")
res["T3"] = {"q": qs[::25].tolist(), "drift": drift[::25].tolist()}

# ---- T4: normalised power rule, no-signalling --------------------------------------------------
def norm_rule(psi, q):
    w = np.abs(psi)**q; return w/w.sum()
def turn(beta):                       # the law at the dial i acting on Bob's pair: a real rotation of (x, y)
    return np.array([[np.cos(beta), -np.sin(beta)], [np.sin(beta), np.cos(beta)]])
psi0 = np.array([[0.8, 0.3], [-0.2, 0.6]]); psi0 /= np.linalg.norm(psi0)   # entangled pair (det != 0), psi[j_alice, k_bob]
def alice_marginal(q, beta):
    psi = psi0 @ turn(beta).T                                        # Bob turns his side only
    return norm_rule(psi.ravel(), q).reshape(2, 2).sum(axis=1)[0]
betas = np.linspace(0, np.pi, 181)
qgrid = np.linspace(0.5, 4, 36)
signal = np.array([max(abs(alice_marginal(q, bb) - alice_marginal(q, 0)) for bb in betas) for q in qgrid])
# the rule's other properties for every q: sums to 1, product states factorise
pa = np.array([0.6, 0.8]); pb = np.array([np.cos(0.4), np.sin(0.4)])
fact = max(np.max(np.abs(norm_rule(np.outer(pa, pb).ravel(), q).reshape(2, 2) -
                         np.outer(norm_rule(pa, q), norm_rule(pb, q)))) for q in qgrid)
i2 = np.argmin(np.abs(qgrid - 2))
check("T4 no-signalling under the shared rotation picks q = 2",
      fact < 1e-12 and signal[i2] < 1e-12 and np.all(signal[np.abs(qgrid - 2) > 0.09] > 1e-3),
      f"normalised rule factorises for every q (err {fact:.1e}); Alice's chance moves with Bob's turn by "
      f"{signal[np.abs(qgrid-1)<1e-9][0]:.3f} at q=1, {signal[i2]:.1e} at q=2, {signal[np.abs(qgrid-3)<1e-9][0]:.3f} at q=3")
res["T4"] = {"q": qgrid.tolist(), "signal": signal.tolist()}

# ---- T5: deterministic hidden rotation ----------------------------------------------------------
n = 400_000
D = np.linspace(0, np.pi, 19)
lam_u = rng.uniform(-np.pi, np.pi, n)                              # uniform hidden angle, prepared at 0
u = rng.uniform(-1, 1, n); lam_w = np.arcsin(u)                    # density cos(lam)/2 on (-pi/2, pi/2)
P_u = np.array([np.mean((np.cos(lam_u - d) > 0) == (np.cos(lam_u) > 0)) for d in D])  # same reading as at 0
P_w = np.array([np.mean(np.cos(lam_w - d) > 0) for d in D])
born = np.cos(D/2)**2
eu, ew = np.max(np.abs(P_u - born)), np.max(np.abs(P_w - born))
check("T5 weighted deterministic rotation gives cos^2(D/2); uniform does not",
      ew < 0.005 and eu > 0.08,
      f"projection-weighted: worst miss {ew:.4f}; uniform (sawtooth 1 - D/pi): worst miss {eu:.3f}")
res["T5"] = {"D": D.tolist(), "uniform": P_u.tolist(), "weighted": P_w.tolist(), "born": born.tolist()}

# ---- T6: affine in the law's element ------------------------------------------------------------
Dd = np.linspace(-np.pi, np.pi, 721)
a_el = (np.exp(1j*Dd) - 1)/1j                                      # law element whose lift at k=i is the turn
P_aff = 1 - a_el.imag/2
check("T6 Born curve is affine in the law's element a", np.max(np.abs(P_aff - np.cos(Dd/2)**2)) < 1e-12,
      f"1 - Im(a)/2 vs cos^2(D/2): err {np.max(np.abs(P_aff - np.cos(Dd/2)**2)):.1e}")

# ---- T7: half turn from what excludes what ------------------------------------------------------
cs = np.linspace(0.05, 2, 3901)
def smallest(excl):          # P = cos^2(c D): 1 at D = 0, 0 at D = excl
    good = cs[np.abs(np.cos(cs*excl)) < 1e-3]; return float(good.min())
c_spin, c_pol = smallest(np.pi), smallest(np.pi/2)
check("T7 half turn = opposite settings exclude", abs(c_spin - 0.5) < 1e-3 and abs(c_pol - 1) < 1e-3,
      f"exclusive at 180 deg gives amplitude angle {c_spin:.3f}*D (spin, half turn); at 90 deg gives {c_pol:.3f}*D (polarisation)")

print(f"{passed} of {total} checks pass")
json.dump(res, open("results.json", "w"), indent=1)
