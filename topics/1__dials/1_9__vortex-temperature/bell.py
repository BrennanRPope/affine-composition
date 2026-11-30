"""Bell at the heart of the hidden-rotation mechanism: the singlet's cosine curve derived from a shared rotation and
the law at the dial i, with 2*sqrt(2) (Tsirelson) as a consequence and the local limit 2 as the contrast.

The steps (assumptions marked):
  1. Shared rotation.  The pair carries one hidden phase lam.  Each side's setting (angle a for Alice, b for Bob)
     gives a lift at the dial i, a pure phase.  [A2, half turn: a spin-1/2 setting turns the state by half its
     angle, so the lifts are exp(i(lam - a)/2) and exp(i(lam - b)/2).  This is SU(2) covering rotations; an input.]
  2. Compose Alice's lift with the law-inverse of Bob's:  exp(i(lam-a)/2) * exp(-i(lam-b)/2) = exp(i(b-a)/2).
     The shared phase cancels.  That is what "shared" buys: only the angle between the settings is left.
  3. [A3, the Born square: chances are squares of the composed lift's two parts.]  P(same) = sin^2((a-b)/2),
     P(different) = cos^2((a-b)/2).  Squaring the lift is composing the relative element with itself (1+ix)^2 = 1+i(x o x).
  4. Correlation E = P(same) - P(different) = -cos(a - b), i.e. minus the real part of the lift of (r o r).
  5. E(a, b) = -u_a . u_b for unit vectors u in the plane, so by Cauchy-Schwarz
     |E(a,b) - E(a,b') + E(a',b) + E(a',b')| <= |u_b - u_b'| + |u_b + u_b'| <= sqrt(2) * sqrt(4) = 2 sqrt(2).
Local contrast: if each side turns its own lift into an outcome before anything is composed (average first, the
law at k = -1 for chances), every outcome table gives at most 2.
"""
import json, itertools, numpy as np

rng = np.random.default_rng(7)
A, A2, B, B2 = 0.0, np.pi/2, np.pi/4, 3*np.pi/4          # the standard CHSH settings


def lift(theta):                       # the law at the dial i: a pure phase
    return np.exp(1j*theta)


def relative_element_lift(a, b, lam):  # steps 1-2: Alice's half-turn lift composed with the inverse of Bob's
    return lift((lam - a)/2)*np.conj(lift((lam - b)/2))


def correlation_from_mechanism(a, b, lam):
    L = relative_element_lift(a, b, lam)
    p_same, p_diff = L.imag**2, L.real**2                  # step 3: the Born square of the two parts
    return p_same - p_diff                                 # step 4


def chsh(E):
    return abs(E(A, B) - E(A, B2) + E(A2, B) + E(A2, B2))


def sample_outcomes(a, b, n, sigma=0.0, local=False):
    """Draw actual +-1 outcomes.  lam: the shared rotation (uniform); mu: a second hidden number in [0, 1).
    Alice reads only her own lift.  Bob's rule (non-local version) reads the pair's relative element, which needs
    Alice's setting: that is the non-local part Bell's theorem demands.  sigma: churn on the shared phase."""
    lam = rng.uniform(0, 2*np.pi, n); mu = rng.random(n)
    Aout = np.sign(np.cos(lam - a))                        # local: from Alice's own lift
    if local:
        Bout = -np.sign(np.cos(lam - b))                   # local: from Bob's own lift only
    else:
        jitter = rng.normal(0, sigma, n)                   # churned shared phase seen by the pair
        L = relative_element_lift(a, b + jitter, lam)
        Bout = np.where(mu < L.imag**2, Aout, -Aout)       # same with chance sin^2, else opposite
    return Aout, Bout


def chsh_sampled(n=400_000, **kw):
    E = lambda a, b: float(np.mean(np.multiply(*sample_outcomes(a, b, n, **kw))))
    return chsh(E)


if __name__ == "__main__":
    res = {}
    d = np.linspace(-np.pi, np.pi, 721); lam = rng.uniform(0, 2*np.pi, d.size)
    Emech = correlation_from_mechanism(0.0, d, lam)
    res["cosine_max_err"] = float(np.max(np.abs(Emech + np.cos(d))))             # steps 1-4: E = -cos(a - b)
    res["lam_independence"] = float(np.ptp([correlation_from_mechanism(0.3, 1.1, l) for l in np.linspace(0, 6.28, 50)]))
    res["chsh_exact"] = float(abs(chsh(lambda a, b: correlation_from_mechanism(a, b, 0.0))))
    # Tsirelson as a consequence: scan many random settings; never above 2 sqrt 2
    s4 = rng.uniform(0, 2*np.pi, (200_000, 4))
    E = lambda a, b: -np.cos(a - b)
    vals = np.abs(E(s4[:, 0], s4[:, 2]) - E(s4[:, 0], s4[:, 3]) + E(s4[:, 1], s4[:, 2]) + E(s4[:, 1], s4[:, 3]))
    res["chsh_scan_max"] = float(vals.max())
    # local: every deterministic outcome table (A, A', B, B' each +-1) gives |CHSH| <= 2, so any mixture does too
    res["local_tables_max"] = max(abs(a*b - a*b2 + a2*b + a2*b2) for a, a2, b, b2 in itertools.product((1, -1), repeat=4))
    # sampled outcomes
    res["chsh_sampled_nonlocal"] = chsh_sampled()
    res["chsh_sampled_local"] = chsh_sampled(local=True)
    # no signalling: Bob's +1 rate does not depend on Alice's setting
    rates = [float(np.mean(sample_outcomes(a, B, 400_000)[1] > 0)) for a in (0.0, 0.7, 1.9, np.pi/2)]
    res["bob_rates_over_alice_settings"] = rates
    # local triangle curve for the picture
    res["local_curve_d"] = d[::12].tolist()
    res["local_curve_E"] = [float(np.mean(np.multiply(*sample_outcomes(0.0, x, 60_000, local=True)))) for x in d[::12]]
    # churning the shared phase (the fluid lens's churning dial): the averaged lift shrinks by exp(-sigma^2/2)
    sig = np.linspace(0, 1.6, 17)
    res["churn_sigma"] = sig.tolist()
    res["churn_chsh_sampled"] = [chsh_sampled(n=200_000, sigma=x) for x in sig]
    res["churn_chsh_predicted"] = (2*np.sqrt(2)*np.exp(-sig**2/2)).tolist()
    res["churn_sigma_where_bell_is_lost"] = float(np.sqrt(np.log(2)))
    json.dump(res, open("bell_results.json", "w"), indent=1)
    for k, v in res.items():
        if not isinstance(v, list) or len(v) <= 4: print(k, v)
