"""4.4.29.37 checks (about a minute). Prints PASS/FAIL lines; saved as checks_output.txt."""
import numpy as np
from knots import *

ok = []
def check(name, cond, detail=""):
    ok.append(bool(cond)); print(("PASS" if cond else "FAIL"), name, detail)

rng = np.random.default_rng(1)
N, h = 16, 0.25
n = normalize(rng.normal(size=(3, N, N, N)))
# 1-2. the exact gradient matches finite differences, for each cost separately
for k2, k4, nm in [(1, 0, "stretch"), (0, 1, "twist")]:
    G = grad(n, h, k2, k4)
    v = rng.normal(size=n.shape); v -= dot(v, n)*n
    eps = 1e-5
    Ep = sum(energy(normalize(n + eps*v), h, k2, k4)); Em = sum(energy(normalize(n - eps*v), h, k2, k4))
    fdiff = (Ep - Em)/(2*eps); an = (G*v).sum()*h**3
    check(f"{nm} gradient matches finite differences", abs(fdiff - an) < 1e-4*max(1, abs(an)), f"{an:.6f} vs {fdiff:.6f}")
# 3. commuting values: a smooth field that stays on one great circle (a complex phase) has no twist cost
X, Y, Z = grid(N, h)
th = 0.7*np.sin(2*np.pi*X/(N*h)) + 0.5*np.cos(2*np.pi*(Y + Z)/(N*h))
nc = np.stack([np.cos(th), np.sin(th), 0*th])
e2, e4 = energy(nc, h, 1, 1)
check("a complex-phase (commuting) field has zero twist cost", e4 < 1e-20 and e2 > 0, f"E4 = {e4:.1e}, E2 = {e2:.1f}")
# 4. the plaquette solid angle sees a jump to the opposite point (forward-difference cross products do not)
a = np.array([0, 0, 1.0])[:, None]; b = normalize(np.array([1, 0, -1.0])[:, None]); c = normalize(np.array([0, 1, -1.0])[:, None])
O, *_ = solid(a, b, c)
cr = dot(a, cross(b - a, c - a))
check("solid angle of a big triangle is large where the cross-product area is not", abs(O[0]) > 1.5, f"{O[0]:.3f} vs {cr[0]:.3f}")
# 5. the start map carries Hopf charge -1 (orientation of hopf_start)
N2, h2 = 48, 0.15
n0 = hopf_start(N2, h2, 1.6)
Q = hopf_charge(n0, h2)
check("start knot has Hopf charge -1", abs(Q + 1) < 0.05, f"Q = {Q:.3f}")
# 6. Derrick scaling on the grid: stretching the start knot by s scales E2 by s and E4 by 1/s
e2a, e4a = energy(hopf_start(N2, h2, 1.2), h2, 1, 1); e2b, e4b = energy(hopf_start(N2, h2, 1.8), h2, 1, 1)
check("E2 grows with size, E4 shrinks with it (ratio 1.5)", abs(e2b/e2a - 1.5) < 0.1 and abs(e4a/e4b - 1.5) < 0.15,
      f"E2 ratio {e2b/e2a:.3f}, E4 ratio {e4a/e4b:.3f}")
print(f"{sum(ok)} of {len(ok)} pass")
