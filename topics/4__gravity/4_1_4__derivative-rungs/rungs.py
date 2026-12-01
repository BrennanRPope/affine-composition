"""Derivative rungs of a 1+1 worldline under a boost, in exact Doppler variables (shared by checks and figures).

c = 1. A body's rapidity is theta(tau); its Doppler factor is D = e^theta, a boost's is B = e^phi.
Proper rungs a1, a2, ... are d theta/d tau, d^2 theta/d tau^2, ... A boost sends D -> B*D and leaves tau
and every proper rung alone. Lab rungs are u_n = d^n x/dt^n, with d/dt = (1/cosh theta) d/dtau and
cosh theta = (D^2 + 1)/(2D).
"""
import sympy as sp

D, B, B1, B2 = sp.symbols('D B B1 B2', positive=True)
NMAX = 5
a = sp.symbols('a1:%d' % (NMAX + 2))           # proper rungs a1..a6


def dtau(e):
    """d/dtau on expressions in D and the proper rungs: dD/dtau = D*a1, da_k/dtau = a_{k+1}."""
    return sp.diff(e, D) * D * a[0] + sum(sp.diff(e, a[k]) * a[k + 1] for k in range(NMAX))


def lab_rungs(nmax=NMAX):
    """[u_1, ..., u_nmax] as rational functions of D and the proper rungs."""
    out = [(D**2 - 1) / (D**2 + 1)]
    for _ in range(1, nmax):
        out.append(sp.cancel(2 * D / (D**2 + 1) * dtau(out[-1])))
    return out


def boost(e, b):
    return sp.cancel(e.subs(D, b * D))


def stretch(d, b):
    """w = dt/dt' = 1/(gamma_v (1 + u v)) for a body at Doppler factor d seen after boost b."""
    return b * (d**2 + 1) / (b**2 * d**2 + 1)
