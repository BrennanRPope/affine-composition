"""4.4.29.1 The triple helix: three space strands turning together around time.

Checks T1-T8. Run through tools/run_checks.py. Pure numpy, a few seconds.
Equal-mass Jacobi coordinates for three points q1, q2, q3 in the plane (complex numbers):
  xi1 = (q2 - q1)/sqrt2,  xi2 = (2 q3 - q1 - q2)/sqrt6.
Shape-sphere point (Hopf map): w = (|xi1|^2 - |xi2|^2, 2 Re(conj(xi1) xi2), 2 Im(conj(xi1) xi2)) / (|xi1|^2 + |xi2|^2).
"""
import json
import numpy as np

rng = np.random.default_rng(29_1)
results = {}
passed = []
W3 = np.exp(2j * np.pi / 3)          # a third of a turn
S2, S6 = np.sqrt(2), np.sqrt(6)


def check(name, ok, detail):
    passed.append(bool(ok))
    results[name] = {"pass": bool(ok), **detail}
    print(f"{name}: {'PASS' if ok else 'FAIL'}  {detail}")


def jacobi(q):
    q = np.asarray(q, dtype=complex)
    return (q[1] - q[0]) / S2, (2 * q[2] - q[0] - q[1]) / S6


def shape_point(q):
    a, b = jacobi(q)
    n = abs(a) ** 2 + abs(b) ** 2
    z = np.conj(a) * b
    return np.array([abs(a) ** 2 - abs(b) ** 2, 2 * z.real, 2 * z.imag]) / n


def signed_area(q):
    u, v = q[1] - q[0], q[2] - q[0]
    return 0.5 * (np.conj(u) * v).imag


def inertia(q):
    q = np.asarray(q, dtype=complex)
    return float(np.sum(abs(q - q.mean()) ** 2))


def law(a1, a2, k):                    # a o_k b = a + b + k a b
    return a1 + a2 + k * a1 * a2


# T1 The law makes the turn. A turn by angle theta about the axis is y = m x with m = e^{i theta}:
# the law's lift m = 1 + k a on a complex dial with b = 0 about the centre. Two turns compose by the law.
k = 1j
th1, th2 = 0.7, 1.9
a1, a2 = (np.exp(1j * th1) - 1) / k, (np.exp(1j * th2) - 1) / k
m12 = 1 + k * law(a1, a2, k)
ka_third = W3 - 1
check("T1 law makes the turn", abs(m12 - np.exp(1j * (th1 + th2))) < 1e-12 and abs(W3 ** 3 - 1) < 1e-12,
      {"turn_composed_error": float(abs(m12 - np.exp(1j * (th1 + th2)))),
       "k_a_for_third_turn": [round(float(ka_third.real), 6), round(float(ka_third.imag), 6)],
       "note": "the three strands sit a third of a turn apart: m = e^{2 pi i/3}, so k a = e^{2 pi i/3} - 1"})

# T2 The rigid triple helix is the time helix. Strands at 120 deg turning together: the shape point
# stays at a pole and only the overall phase advances, by exactly the turning angle.
ts = np.linspace(0, 4 * np.pi, 400)
r0, om = 1.0, 1.0
pts, phases = [], []
for t in ts:
    q = r0 * np.exp(1j * om * t) * np.array([1, W3, W3 ** 2])
    pts.append(shape_point(q))
    phases.append(np.angle(jacobi(q)[0]))
pts = np.array(pts)
ph = np.unwrap(phases)
drift = float(np.max(np.abs(pts - pts[0])))
phase_gain = float(ph[-1] - ph[0])
check("T2 rigid triple helix = time helix", drift < 1e-12 and abs(pts[0][2]) > 1 - 1e-12 and abs(phase_gain - om * ts[-1]) < 1e-9,
      {"shape_point": pts[0].round(12).tolist(), "shape_drift": drift, "phase_gained": phase_gain,
       "turning_angle": float(om * ts[-1])})

# T3 The shape sphere. Equilateral = poles, flat (collinear) = equator, the three two-strand
# collisions sit on the equator a third of a turn apart; turning, sliding and resizing leave the point fixed.
eq_pos = shape_point([1, W3, W3 ** 2]); eq_neg = shape_point([1, W3 ** 2, W3])
flat = [shape_point([x0, x1, x2]) for x0, x1, x2 in rng.normal(size=(50, 3))]
coll = [shape_point([0, 0, 1]), shape_point([1, 0, 0]), shape_point([0, 1, 0])]
ang = sorted(np.degrees(np.angle(c[0] + 1j * c[1])) % 360 for c in coll)
q = rng.normal(size=3) + 1j * rng.normal(size=3)
moved = 2.7 * np.exp(0.9j) * q + (0.3 - 1.1j)
inv = float(np.max(np.abs(shape_point(q) - shape_point(moved))))
check("T3 shape sphere", abs(eq_pos[2] - 1) < 1e-12 and abs(eq_neg[2] + 1) < 1e-12 and max(abs(f[2]) for f in flat) < 1e-12
      and inv < 1e-12 and np.allclose(np.diff(ang), 120, atol=1e-9),
      {"equilateral": [eq_pos.round(12).tolist(), eq_neg.round(12).tolist()],
       "max_height_of_flat_triangles": float(max(abs(f[2]) for f in flat)),
       "collision_angles_deg": [round(float(x), 6) for x in ang], "invariance_error": inv})

# T4 The pull of probability is the triangle's area. Treat the two Jacobi legs as the two readings'
# amplitudes and mix them (H = (W/2) sigma_x). Then d|a|^2/dt = W |a||b| sin(phase gap) (4.4.28.1 D9)
# = W (2/sqrt3) (signed area)/(moment of inertia): biggest for an equilateral triangle, zero when it goes flat.
W = 0.8
a0 = 0.9 * np.exp(0.2j); b0 = 0.45 * np.exp(1.4j)
nrm = np.sqrt(abs(a0) ** 2 + abs(b0) ** 2); a0, b0 = a0 / nrm, b0 / nrm
dt, steps = 1e-3, 6000
psi = np.array([a0, b0])
Hm = 0.5 * W * np.array([[0, 1], [1, 0]])
ev, U = np.linalg.eigh(Hm)
prop = U @ np.diag(np.exp(-1j * ev * dt)) @ U.conj().T
errs_formula, errs_area, P0, area_series, tri_series = [], [], [], [], []
for s in range(steps):
    a, b = psi
    q1 = 0.0
    q2 = S2 * a
    q3 = (S6 * b + q1 + q2) / 2
    q = np.array([q1, q2, q3]); q = q - q.mean()
    rate_formula = W * abs(a) * abs(b) * np.sin(np.angle(b) - np.angle(a))
    rate_area = W * (2 / np.sqrt(3)) * signed_area(q) / inertia(q)
    psi_next = prop @ psi
    rate_num = (abs(psi_next[0]) ** 2 - abs((prop.conj().T @ psi)[0]) ** 2) / (2 * dt)
    errs_formula.append(abs(rate_num - rate_formula)); errs_area.append(abs(rate_formula - rate_area))
    P0.append(abs(a) ** 2); area_series.append(signed_area(q) / inertia(q))
    if s % 750 == 0:
        tri_series.append(q.tolist())
    psi = psi_next
eq_rate = W * (2 / np.sqrt(3)) * signed_area(np.array([1, W3, W3 ** 2])) / inertia(np.array([1, W3, W3 ** 2]))
check("T4 pull = signed area", max(errs_formula) < 1e-6 and max(errs_area) < 1e-12 and abs(eq_rate - W / 2) < 1e-12,
      {"flow_formula_error": float(max(errs_formula)), "area_formula_error": float(max(errs_area)),
       "equilateral_rate_over_W": float(eq_rate / W), "flat_rate": 0.0})
pull_series = {"P0": [float(x) for x in P0[::20]], "area_over_inertia": [float(x) for x in area_series[::20]], "dt": dt * 20}

# T5 Born = best overlay. For two shapes of n strands (centred, unit size), the leftover misfit after the
# best turn and resize is 1 - |<z,w>|^2: the Born overlap is how well the shapes overlay (Kendall's distance).
worst = 0.0
for n in (3, 4, 6):
    for _ in range(40):
        z = rng.normal(size=n) + 1j * rng.normal(size=n); z -= z.mean(); z /= np.linalg.norm(z)
        w = rng.normal(size=n) + 1j * rng.normal(size=n); w -= w.mean(); w /= np.linalg.norm(w)
        thetas = np.linspace(0, 2 * np.pi, 4001)
        best = np.inf
        for th in thetas:
            c = np.vdot(w * np.exp(1j * th), z).real            # best real scale for this turn
            best = min(best, np.linalg.norm(z - c * np.exp(1j * th) * w) ** 2)
        born = abs(np.vdot(w, z)) ** 2
        worst = max(worst, abs(best - (1 - born)))
dims = {n: 2 * n - 4 for n in range(2, 7)}
check("T5 Born overlap = best overlay", worst < 1e-5,
      {"worst_error": float(worst), "shape_space_real_dim_by_strands": dims,
       "note": "n strands: shapes form CP^(n-2) (Kendall 1984), the pure states of an (n-1)-level system"})

# T6 Does the law ask for a braid? On one dial the law commutes, so two crossings with the same slope are
# the same crossing. Across dials (all maps y = m x + b), the braid rule s1 s2 s1 = s2 s1 s2 with conjugate
# crossings (same m) leaves (m^2 - m + 1)(b1 - b2): a real braid needs m = e^{+-i pi/3}, k a a primitive cube
# root of unity, and then s1 s2 is the triple helix's third of a turn and the full turn is the identity.
def comp(f, g):                       # (f o g)(x) = f(g(x)); maps as (m, b)
    return (f[0] * g[0], f[0] * g[1] + f[1])

worst6 = 0.0
for _ in range(200):
    m = rng.normal() + 1j * rng.normal(); b1 = rng.normal() + 1j * rng.normal(); b2 = rng.normal() + 1j * rng.normal()
    s1, s2 = (m, b1), (m, b2)
    lhs, rhs = comp(s1, comp(s2, s1)), comp(s2, comp(s1, s2))
    worst6 = max(worst6, abs((lhs[1] - rhs[1]) - (m ** 2 - m + 1) * (b1 - b2)))
m6 = np.exp(1j * np.pi / 3)
s1, s2 = (m6, 1.0 + 0j), (m6, 0.3 + 0.8j)
br = comp(s1, comp(s2, s1)), comp(s2, comp(s1, s2))
c12 = comp(s1, s2)
full = comp(c12, comp(c12, c12))
check("T6 the law gives no braid but the helix's turn", worst6 < 1e-12 and abs(br[0][1] - br[1][1]) < 1e-12
      and abs(c12[0] - W3) < 1e-12 and abs(full[0] - 1) < 1e-12 and abs(full[1]) < 1e-12
      and abs((m6 - 1) - W3) < 1e-12,
      {"identity_error": worst6, "s1s2_slope": [round(float(c12[0].real), 9), round(float(c12[0].imag), 9)],
       "full_turn": [round(float(complex(full[0]).real), 12), float(abs(full[1]))],
       "note": "m^2 - m + 1 is the trefoil's Alexander polynomial (B3 is the trefoil's group)"})

# T7 Time is the axis, with the opposite sign. A strand at radius r turning at omega moves at r omega < c.
# With the de Broglie clock omega = m c^2 / hbar, the widest coil is r = hbar/(m c).
hbar, c = 1.054571817e-34, 2.99792458e8
me, mp = 9.1093837015e-31, 1.67262192369e-27
r_e, r_p = hbar / (me * c), hbar / (mp * c)
check("T7 speed limit sets the coil's width", abs(r_e - 3.8616e-13) / 3.8616e-13 < 1e-3 and abs(r_p - 2.1031e-16) / 2.1031e-16 < 1e-3,
      {"electron_max_radius_m": r_e, "proton_max_radius_m": r_p,
       "note": "the reduced Compton wavelength, the radius of Schrodinger's zitterbewegung loop"})

# T8 The crowd's gravity has to live in the size the shape sphere drops. Resize a crowd: every shape
# coordinate stays put, while Newton's potential changes by 1/lambda. A pull that falls as 1/r^2 needs a length.
n = 40
crowd = rng.normal(size=n) + 1j * rng.normal(size=n)
def shape_vec(q):
    z = q - q.mean(); z = z / np.linalg.norm(z)
    return z * np.exp(-1j * np.angle(z[0]))
def newton(q):
    d = np.abs(q[:, None] - q[None, :]); iu = np.triu_indices(len(q), 1)
    return -np.sum(1 / d[iu])
lam = 3.0
shape_change = float(np.max(np.abs(shape_vec(crowd) - shape_vec(lam * crowd))))
ratio = newton(lam * crowd) / newton(crowd)
check("T8 gravity needs the dropped size", shape_change < 1e-12 and abs(ratio - 1 / lam) < 1e-12,
      {"shape_change_on_resize": shape_change, "newton_ratio": float(ratio), "lambda": lam})

json.dump({"triangles_T4": tri_series, "pull_series_T4": pull_series, **results}, open("results.json", "w"), indent=1, default=str)
print(f"{sum(passed)} of {len(passed)} checks pass")
