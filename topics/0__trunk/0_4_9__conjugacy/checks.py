"""Checks for 0.4.9, conjugacy: changing the view so a map becomes the law's.

  V  views by the law itself and by perspective (what a view change keeps)
  S  straightening flows (away from the wall: plain addition)
  K  linearising maps at a fixed point (at the wall: the law's scaling), and where it breaks
  B  Böttcher: at a superattracting point, the law's own squaring
  N  where no smooth view exists (resonance), and the ovals' straightening view (Beltrami)
  G  a graphics-engine bound (blending is not composing)
Each check is small (well under a second). Run through tools/run_checks.py.
"""
import sys, time
import numpy as np
import sympy as sp

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


def law(a, b, k):
    return a + b + k * a * b


t0 = time.time()
rng = np.random.default_rng(49)
x, a, k, t, s, m = sp.symbols("x a k t s m")

# ======================================================================================
# V. Views by the law and by perspective
# ======================================================================================
el = lambda X: (1 + k * a) * X + a
ok = True
for view, inv in [(lambda X: X + t, lambda X: X - t), (lambda X: s * X, lambda X: X / s)]:
    conj = sp.expand(view(el(inv(x))))
    slope = sp.diff(conj, x)
    wall = sp.solve(sp.Eq(conj, x), x)[0]
    ok &= sp.simplify(slope - (1 + k * a)) == 0
    ok &= sp.simplify(wall - view(-1 / k)) == 0
check("V1 a law element seen from a shifted or rescaled view is a law element with the same slope m = 1 + ka; its "
      "wall moves with the view, so the dial k changes and m is what the view keeps", ok)

ok = True
for _ in range(30):
    A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    G = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    inv_ = lambda M: np.trace(M) ** 2 / np.linalg.det(M)
    ok &= abs(inv_(G @ A @ np.linalg.inv(G)) - inv_(A)) < 1e-8
    lam = np.linalg.eigvals(A)
    mult = lam[0] / lam[1]
    ok &= abs(inv_(A) - (mult + 1 / mult + 2)) < 1e-8
check("V2 a perspective map seen from any perspective view keeps tr^2/det = m + 1/m + 2, with m the ratio of its two "
      "fixed-point slopes: the slope m is again the whole invariant", ok)

# ======================================================================================
# S. Straightening flows: away from the wall every flow is plain addition (k = 0)
# ======================================================================================
u_law = sp.log(1 + k * x) / k
check("S1 the law's own flow dx/dt = 1 + kx is straightened to du/dt = 1 by u = log(1 + kx)/k, the law's log",
      sp.simplify(sp.diff(u_law, x) * (1 + k * x)) == 1)
check("S2 the turning flow dx/dt = 1 + x^2 is straightened by u = arctan x", sp.simplify(sp.diff(sp.atan(x), x) *
                                                                                        (1 + x ** 2)) == 1)
check("S3 the straightening view breaks at the wall x = -1/k, where the flow stops (u runs to -infinity)",
      sp.limit(u_law.subs(k, 1), x, -1, "+") == -sp.oo)

# ======================================================================================
# K. Linearising at a fixed point (Koenigs): at the wall the map is the law's scaling
# ======================================================================================
cval = -0.2
pfix = (1 - np.sqrt(1 - 4 * cval)) / 2
lam = 2 * pfix                                  # multiplier at the attracting fixed point


def koenigs(w0, n=60):
    w = complex(w0)
    for j in range(n):
        w = lam * w + w * w                    # z^2 + c written about its fixed point: w -> lam w + w^2
    return w / lam ** n


ws = [0.1, -0.15 + 0.1j, 0.05j, 0.2]
res = max(abs(koenigs(lam * w + w * w) - lam * koenigs(w)) for w in ws)
check("K1 near an attracting fixed point, phi = lim f^n/lambda^n turns z^2 + c into the law's scaling w -> lambda w "
      "about the fixed point: phi(f(z)) = lambda phi(z)", res < 1e-12, f"residual {res:.1e}")

N, r0 = 400, 0.09                       # coefficients of psi(r0 w), to keep them in range
co = np.zeros(N + 1)
co[1] = r0
for j in range(2, N + 1):
    co[j] = sum(co[i] * co[j - i] for i in range(1, j)) / (lam ** j - lam)
rat = r0 * np.abs(co[N - 1] / co[N]) / (1 + 1 / (N - 1)) ** 1.5      # square-root singularity correction
r_crit = abs(koenigs(-lam / 2))                                 # phi at the critical point
check("K2 the inverse view psi = phi^-1 reaches exactly to the critical point: its radius of convergence equals "
      "|phi(critical point)| (the fold of z^2 is where the straight view stops)",
      abs(rat / r_crit - 1) < 0.01, f"radius {rat:.5f}, |phi(crit)| {r_crit:.5f}")

zz = sp.symbols("z")
fpar = zz / (1 + zz)
check("K3 a parabolic fixed point (slope 1) is straightened to plain addition: z/(1 + z) seen through w = 1/z is "
      "w -> w + 1 (here the view is itself a perspective map)", sp.simplify(1 / fpar.subs(zz, 1 / x) - (x + 1)) == 0)

# ======================================================================================
# B. Böttcher: at a superattracting point the map is the law's own squaring
# ======================================================================================
w = sp.symbols("w")
check("B1 exact Böttcher view: z^2 - 2 seen through z = w + 1/w is w -> w^2 (Chebyshev)",
      sp.simplify((w + 1 / w) ** 2 - 2 - (w ** 2 + 1 / w ** 2)) == 0)
th = sp.symbols("theta")
check("B2 the logistic map 4x(1 - x) seen through x = sin^2(theta) is theta -> 2 theta, doubling",
      sp.simplify(4 * sp.sin(th) ** 2 * (1 - sp.sin(th) ** 2) - sp.sin(2 * th) ** 2) == 0)


def bottcher(cv, n=30):
    """Douady-Hubbard Phi_M(c) = phi_c(c) by the product formula (valid for c well outside M)."""
    z = complex(cv)
    out = z
    for j in range(n):
        out *= (1 + cv / z ** 2) ** (1 / 2 ** (j + 1))
        z = z * z + cv
        if abs(z) > 1e100:
            break
    return out


def green(cv, n=30):
    z = complex(cv)
    for j in range(n):
        z = z * z + cv
        if abs(z) > 1e50:
            return np.log(abs(z)) / 2 ** (j + 1)
    return 0.0


ang = np.linspace(0, 2 * np.pi, 400, endpoint=False)
ok = True
for R in (3.0, 5.0):
    vals = np.array([bottcher(R * np.exp(1j * q)) for q in ang])
    wind = np.sum(np.angle(np.roll(vals, -1) / vals)) / (2 * np.pi)
    ok &= abs(wind - 1) < 1e-6
    ok &= max(abs(np.log(abs(vals[i])) - green(R * np.exp(1j * ang[i]))) for i in range(0, 400, 40)) < 1e-6
ok &= abs(bottcher(1e4 + 3e3j) / (1e4 + 3e3j) - 1) < 1e-3
check("B3 Douady-Hubbard: outside the Mandelbrot set Phi(c) = phi_c(c) is a one-to-one view onto the outside of a "
      "disk (winding 1, Phi(c)/c -> 1), with log|Phi| = the escape rate G(c)", ok)

# ======================================================================================
# N. Where no smooth view exists, and the ovals' view
# ======================================================================================
X, Y = sp.symbols("X Y")
cof = sp.symbols("q0:6")


def second_order(l1, l2):
    """y-part x^2 coefficient of h f h^-1 for f = (l1 x, l2 y + x^2), h = id + quadratic Q (to second order)."""
    Q = (cof[0] * X ** 2 + cof[1] * X * Y + cof[2] * Y ** 2, cof[3] * X ** 2 + cof[4] * X * Y + cof[5] * Y ** 2)
    Nn = (0, X ** 2)
    L = lambda u, v: (l1 * u, l2 * v)
    QL = [qq.subs({X: l1 * X, Y: l2 * Y}, simultaneous=True) for qq in Q]
    LQ = L(*Q)
    g2y = sp.expand(Nn[1] + QL[1] - LQ[1])
    return sp.Poly(g2y, X, Y).coeff_monomial(X ** 2)


res_c = second_order(2, 4)
non_c = second_order(2, 3)
check("N1 resonance blocks a smooth view: for (2x, 4y + x^2) (4 = 2^2) no change of view removes the x^2 term, while "
      "for (2x, 3y + x^2) one does (Poincaré-Dulac)", sp.simplify(res_c) == 1 and len(sp.solve(non_c, cof)) > 0)

mu = sp.symbols("mu")
zc, zb = sp.symbols("z zbar")
fo = zc + mu * zb
check("N2 one oval (constant stretch mu = n/conj(m)) is straightened by an affine view: f = z + mu conj(z) has "
      "f_zbar = mu f_z", sp.diff(fo, zb) - mu * sp.diff(fo, zc) == 0)

# a field of ovals that changes ring by ring (round core, oval skirt), solved by the Beurling transform
Ng, Lb = 128, 4.0
g1 = np.linspace(-Lb, Lb, Ng, endpoint=False)
XX, YY = np.meshgrid(g1, g1)
Z = XX + 1j * YY
r = np.abs(Z)
bump = np.clip((r - 0.6) / 0.4, 0, 1) * np.clip((2.2 - r) / 0.6, 0, 1)
mu_f = 0.35 * bump ** 2                                         # skirt stretched along x, core round
kx = 2 * np.pi * np.fft.fftfreq(Ng, d=2 * Lb / Ng)
KX, KY = np.meshgrid(kx, kx)
xi = KX + 1j * KY
xi[0, 0] = 1.0
Smul = np.conj(xi) / xi
Smul[0, 0] = 0.0
hh = np.zeros_like(Z)
for _ in range(60):
    hh = mu_f * (1 + np.fft.ifft2(Smul * np.fft.fft2(hh)))
fz = 1 + np.fft.ifft2(Smul * np.fft.fft2(hh))
fzb = hh
resid = np.max(np.abs(fzb - mu_f * fz))
Jac = np.abs(fz) ** 2 - np.abs(fzb) ** 2
gh = np.fft.fft2(hh) / (1j * xi / 2)
gh[0, 0] = 0
fmap = Z + np.fft.ifft2(gh)
inside = r < 2.6
Am = np.column_stack([np.ones(inside.sum()), Z[inside], np.conj(Z[inside])])
coef, *_ = np.linalg.lstsq(Am, fmap[inside], rcond=None)
aff_err = np.max(np.abs(Am @ coef - fmap[inside]))
check("N3 a field of ovals that changes ring by ring has a straightening view (Ahlfors-Bers), one-to-one, but it is "
      "curved: the best affine view misses it", resid < 1e-10 and Jac.min() > 0 and aff_err > 0.05,
      f"residual {resid:.1e}, min Jacobian {Jac.min():.2f}, affine miss {aff_err:.2f}")
np.savez_compressed("beltrami_view.npz", mu=mu_f, fmap=fmap, g=g1)

# ======================================================================================
# G. A graphics-engine bound: blending is not composing
# ======================================================================================
rot = lambda q: np.array([[np.cos(q), -np.sin(q)], [np.sin(q), np.cos(q)]])
q1, q2 = 0.0, 2.6
lbs = 0.5 * rot(q1) + 0.5 * rot(q2)                  # linear blend skinning
logb = rot(0.5 * q1 + 0.5 * q2)                      # blend the generators (turn angles), as in a vortex merge
check("G1 linear blend skinning of two bone turns is not a turn (it shrinks: the candy-wrapper artefact); blending "
      "the generators is a turn", abs(np.linalg.det(lbs) - np.cos((q2 - q1) / 2) ** 2) < 1e-12
      and np.linalg.det(lbs) < 0.1 and abs(np.linalg.det(logb) - 1) < 1e-12, f"det {np.linalg.det(lbs):.3f}")

print(f"\n{sum(results)} of {len(results)} checks pass  ({time.time() - t0:.1f} s)")
sys.exit(0 if all(results) else 1)
