"""4.4.29.9 Solitons and tangles: are the old solitons the untangled case of the coil tangles?

Checks D1-D5. Run through tools/run_checks.py. Pure numpy, about 6 s.
The rope is the crowd of the law's coils of 4.4.29.4 and 4.4.29.8: psi = width * e^{i theta}, energy
  (1/2)|grad psi|^2 + (mu/4)(|psi|^2 - 1)^2,   mu = lam/2 the stiffness (stretchy = small mu).
Moving, it obeys the Gross-Pitaevskii (defocusing NLS) equation, which we put in by hand:
  i psi_t = -(1/2) psi_xx + mu (|psi|^2 - 1) psi.
mu = 1 is the textbook form; other mu are the same equation rescaled (x -> sqrt(mu) x, t -> mu t).
"""
import json
import numpy as np

results, passed, store = {}, [], {}


def check(name, ok, detail):
    passed.append(bool(ok))
    results[name] = {"pass": bool(ok), **detail}
    print(f"{name}: {'PASS' if ok else 'FAIL'}  {detail}")


def resid(f, x, t, mu=1.0, dx=1e-3, dt=1e-4):
    p = f(x, t)
    pt = (f(x, t + dt) - f(x, t - dt)) / (2 * dt)
    pxx = (f(x + dx, t) - 2 * p + f(x - dx, t)) / dx ** 2
    return float(np.max(abs(1j * pt + 0.5 * pxx - mu * (abs(p) ** 2 - 1) * p)))


def gray(v, mu=1.0):
    """Dark soliton at speed v (sound speed sqrt(mu)); v = 0 is the black one."""
    c = np.sqrt(mu); s = np.sqrt(1 - (v / c) ** 2)
    return lambda x, t: 1j * v / c + s * np.tanh(np.sqrt(mu) * s * (x - v * t))


x = np.linspace(-15, 15, 601)

# D1 The same rope carries dark solitons, and its stretchiness sets their width. A dark soliton is a dip in the width
# that keeps its shape while it moves; its phase jumps by 2 arccos(v/c) across it. Exact for every speed and every
# stiffness (finite-difference residual), and a split-step run keeps a v = 0.6 soliton intact for t = 10.
res = {f"mu={mu},v={v}": resid(gray(v * np.sqrt(mu), mu), x, 0.3, mu) for mu in (0.25, 1.0, 4.0) for v in (0.0, 0.5, 0.9)}
half_width = {mu: float(np.arctanh(np.sqrt(0.5)) / np.sqrt(mu)) for mu in (0.25, 1.0, 4.0)}  # where width^2 = 1/2, v = 0
n, L, dt = 2048, 120.0, 0.005
xs = (np.arange(n) - n / 2) * (L / n); k = 2 * np.pi * np.fft.fftfreq(n, L / n)
v = 0.6; psi = gray(v)(xs, 0.0)
# periodic box: undo the soliton's phase jump smoothly far to the right, so the box's ends match
jump0 = np.angle(psi[-1] / psi[0])
psi = psi * np.exp(-1j * jump0 * 0.5 * (1 + np.tanh((xs - 40) / 4)))
lin = np.exp(-0.5j * k ** 2 * dt)
for _ in range(2000):
    psi = np.fft.ifft(lin * np.fft.fft(psi)); psi *= np.exp(-1j * (abs(psi) ** 2 - 1) * dt)
win = slice(n // 4, n // 2 + n // 8)
centre_end = float(xs[win][np.argmin(abs(psi[win]))])
depth_end = float(min(abs(psi[win]) ** 2))
check("D1 the rope carries dark solitons; stiffness sets their width", max(res.values()) < 1e-4
      and abs(centre_end - v * 10) < 0.1 and abs(depth_end - v ** 2) < 0.01,
      {"max_residual": f"{max(res.values()):.1e}", "black_half_width_by_mu": {str(m): round(w, 3) for m, w in half_width.items()},
       "width_falls_as": "1/sqrt(mu)", "moved_to": round(centre_end, 3), "expected": v * 10, "min_width2_after": round(depth_end, 4),
       "expected_min_width2": v ** 2})
store["half_width"] = half_width

# D2 The deepest dark soliton is a half turn through zero width, and so is every line through a tangle's centre.
# Relax one tangle (vortex) of the same rope; along a line through its core the width falls to 0 and the arrow flips
# by exactly half a turn: the black soliton's profile. The difference is how they heal: the soliton exponentially, the
# tangle only as 1/r^2, because a tangle's turn reaches out forever and the soliton's doesn't.
XI = 3.0; MU = 1 / XI ** 2
m = 101; yy, xx = np.mgrid[0:m, 0:m] - (m - 1) / 2
u = np.exp(1j * np.arctan2(yy, xx)).astype(complex); edge = u.copy()
for _ in range(7000):
    lap = np.zeros_like(u)
    lap[1:-1, 1:-1] = u[2:, 1:-1] + u[:-2, 1:-1] + u[1:-1, 2:] + u[1:-1, :-2] - 4 * u[1:-1, 1:-1]
    u += 0.12 * (lap - MU * (abs(u) ** 2 - 1) * u)
    u[0], u[-1], u[:, 0], u[:, -1] = edge[0], edge[-1], edge[:, 0], edge[:, -1]
row = u[(m - 1) // 2]; r = xx[(m - 1) // 2]
jump = float(abs(np.angle(row[(m - 1) // 2 + 5] / row[(m - 1) // 2 - 5])))
a = np.sqrt(MU / 2)                                         # black soliton tanh(a x) for this stiffness
def deficit_v(R): return float(1 - abs(row[(m - 1) // 2 + R]) ** 2)
def deficit_s(R): return float(1 - np.tanh(a * R) ** 2)
tails = {R: (deficit_v(R), deficit_s(R)) for R in (6, 12, 18, 24)}
check("D2 a line through a tangle is a half turn through zero width, healing as 1/r^2 not exponentially",
      abs(jump - np.pi) < 1e-6 and abs(row[(m - 1) // 2]) < 0.01 and tails[24][0] > 10 * tails[24][1]
      and abs(tails[24][0] * 24 ** 2 / XI ** 2 - 1) < 0.15,
      {"phase_jump_over_pi": round(jump / np.pi, 6), "width_at_core": float(abs(row[(m - 1) // 2])),
       "deficit_tangle_vs_soliton": {str(R): [round(p, 5), f"{q:.1e}"] for R, (p, q) in tails.items()},
       "tangle_deficit_times_r2_over_xi2_at_24": round(tails[24][0] * 24 ** 2 / XI ** 2, 3)})
store["cut"] = {"r": r[(m - 1) // 2:].tolist(), "tangle": abs(row[(m - 1) // 2:]).tolist(),
                "soliton": np.tanh(a * r[(m - 1) // 2:]).tolist()}

# D3 Two dark solitons pass through each other, and their exact formula is the law's cube, as on 5.4.1.
# Hirota: psi = G/F with F = 1 + w1 + w2 + A w1 w2, G = 1 + Z1 w1 + Z2 w2 + A Z1 Z2 w1 w2, w = e^eta,
# eta = 2 sin(phi)(x - cos(phi) t), Z = e^{-2 i phi}, A = sin^2((phi1 - phi2)/2) / sin^2((phi1 + phi2)/2).
# F is 5.4.1's cube 1 + w1 + w2 + A w1 w2. For shallow solitons (phi -> 0) A tends to KdV's ((p1-p2)/(p1+p2))^2.
def two(p1, p2, A, d1=-3.0, d2=3.0):
    def f(x, t):
        w1 = np.exp(2 * np.sin(p1) * (x - np.cos(p1) * t - d1)); w2 = np.exp(2 * np.sin(p2) * (x - np.cos(p2) * t - d2))
        Z1, Z2 = np.exp(-2j * p1), np.exp(-2j * p2)
        return (1 + Z1 * w1 + Z2 * w2 + A * Z1 * Z2 * w1 * w2) / (1 + w1 + w2 + A * w1 * w2)
    return f
def A12(p1, p2): return np.sin((p1 - p2) / 2) ** 2 / np.sin((p1 + p2) / 2) ** 2
pairs = [(1.0, 2.0), (0.4, 1.3), (0.7, 1.5)]
def t_meet(p1, p2, d1=-3.0, d2=3.0): return (d2 - d1) / (np.cos(p1) - np.cos(p2))
r_right = max(resid(two(a1, a2, A12(a1, a2)), x, t) for a1, a2 in pairs for t in (-2.0, t_meet(a1, a2), 12.0))
r_wrong = min(resid(two(a1, a2, 1.0), x, t_meet(a1, a2)) for a1, a2 in pairs)
shallow = {f"{e}": float(A12(e, 2 * e) / ((e - 2 * e) / (e + 2 * e)) ** 2) for e in (0.3, 0.1, 0.01)}
check("D3 two dark solitons are the law's cube; shallow ones carry KdV's pair weight", r_right < 1e-4 and r_wrong > 1e-2
      and abs(shallow["0.01"] - 1) < 1e-3,
      {"max_residual_exact": f"{r_right:.1e}", "residual_with_A_1": round(r_wrong, 3),
       "A_over_KdV_weight_as_depth_shrinks": {k_: round(v_, 6) for k_, v_ in shallow.items()}})

# D4 The shallow end of the family obeys KdV's laws: depth times width^2 is fixed, and the speed falls short of sound
# by half the depth. Read off the exact gray solitons at four depths and two stiffnesses.
law = {}
for mu in (0.25, 1.0):
    c = np.sqrt(mu)
    for depth in (0.2, 0.05, 0.01, 0.002):
        s = np.sqrt(depth); vv = c * np.sqrt(1 - depth); width = 1 / (np.sqrt(mu) * s)
        law[f"mu={mu},depth={depth}"] = {"depth_x_width2_x_mu": round(float(depth * width ** 2 * mu), 9),
                                        "speed_deficit_over_half_depth": round(float((c - vv) / c / (depth / 2)), 5)}
check("D4 shallow dark solitons follow KdV: depth x width^2 fixed, speed deficit = depth / 2",
      all(abs(v_["depth_x_width2_x_mu"] - 1) < 1e-9 for v_ in law.values())
      and abs(law["mu=1.0,depth=0.002"]["speed_deficit_over_half_depth"] - 1) < 1e-3,
      {"by_depth": law})

# D5 In a flat crowd a black soliton doesn't last: a straight black stripe ripples and breaks into tangles, in
# +/- pairs, so the net turn stays zero (snake instability). The untangled soliton decays into tangles.
nn, Lb, dt2 = 128, 48.0, 0.02
dxs = Lb / nn; g = (np.arange(nn) - nn / 2) * dxs; X, Y = np.meshgrid(g, g, indexing="ij")
rng = np.random.default_rng(29_9)
psi2 = (np.tanh(X - Lb / 4 - dxs / 2) * np.tanh(X + Lb / 4 + dxs / 2)).astype(complex)  # zeros between grid points
psi2 *= 1 + 0.02 * (rng.standard_normal((nn, nn)) + 1j * rng.standard_normal((nn, nn)))
kk = 2 * np.pi * np.fft.fftfreq(nn, dxs); KX, KY = np.meshgrid(kk, kk, indexing="ij")
lin2 = np.exp(-0.5j * (KX ** 2 + KY ** 2) * dt2)
def interp(w, fi, fj):
    n = w.shape[0]; i0 = np.floor(fi).astype(int); j0 = np.floor(fj).astype(int); a = fi - i0; b = fj - j0
    g = lambda i, j: w[i % n, j % n]
    return (1-a)*(1-b)*g(i0,j0) + a*(1-b)*g(i0+1,j0) + (1-a)*b*g(i0,j0+1) + a*b*g(i0+1,j0+1)
def tangles(w, thr=0.2, rad=3.0):
    """Find dark spots and read the turn on a small circle round each (sampled finely, bilinear)."""
    m = abs(w); n = w.shape[0]
    loc = (m < thr)
    for di in (-1, 0, 1):
        for dj in (-1, 0, 1):
            if di or dj: loc &= m <= np.roll(np.roll(m, di, 0), dj, 1)
    th = np.linspace(0, 2*np.pi, 97)
    plus = minus = 0; pts = []
    for i, j in zip(*np.nonzero(loc)):
        if any(min(abs(i-a) % n, n-abs(i-a) % n) < 3 and min(abs(j-b) % n, n-abs(j-b) % n) < 3 for a, b in pts): continue
        pts.append((i, j))
        z = interp(w, i + rad*np.cos(th), j + rad*np.sin(th))
        st = np.angle(z[1:]*np.conj(z[:-1]))
        if np.max(abs(st)) > 0.5*np.pi: continue   # a sudden half-turn on the loop is a sign flip across a dark line, not a tangle
        q = int(np.rint(np.sum(st)/(2*np.pi)))
        plus += q > 0; minus += q < 0
    return int(plus), int(minus)


counts, times = [], []
mass0 = float(np.mean(abs(psi2) ** 2))
for step in range(4001):
    if step % 500 == 0:
        counts.append(tangles(psi2)); times.append(round(step * dt2, 1))
    psi2 = np.fft.ifft2(lin2 * np.fft.fft2(psi2)); psi2 *= np.exp(-1j * (abs(psi2) ** 2 - 1) * dt2)
mass1 = float(np.mean(abs(psi2) ** 2))
check("D5 a black stripe in a flat crowd breaks into tangle pairs (net turn 0)", counts[0] == (0, 0)
      and counts[-1][0] == counts[-1][1] >= 4 and abs(mass1 - mass0) < 1e-9,
      {"tangles_plus_minus_over_time": dict(zip(map(str, times), counts)), "density_kept": [round(mass0, 6), round(mass1, 6)]})
store["snake"] = {"times": times, "counts": counts, "final_width": np.abs(psi2[::2, ::2]).round(3).tolist()}

json.dump({"store": store, **results}, open("results.json", "w"), default=str)
print(f"{sum(passed)} of {len(passed)} checks pass")
