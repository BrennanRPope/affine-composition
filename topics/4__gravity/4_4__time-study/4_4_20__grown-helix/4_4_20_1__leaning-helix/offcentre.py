"""The off-centre writer and quantum spin, from the built four-part rule (finding 21 of 4.4.20.1).

The built rule (finding 16): psi' = G psi with G = s1 d/dx + s2 d/dy + s3 d/dz + m*mt, where s1, s2, s3 are the
light-speed flips and mt the mass turn, written as 4 x 4 signed swaps on (p.re, p.im, q.re, q.im). An operator A
seen at time t is e^{-Gt} A e^{Gt}. Units: light speed 1, hbar 1, mass m = 1.

1. At rest: the offset R_i = mt s_i / (2m), its size, the spin S_z = mt s1 s2 / 2, and the loop identity
   m (R_1 s_2 - R_2 s_1) = 2 S_z.
2. The averaged writer's offset goes round a circle of radius 1/(2m) at rate 2m, its sense set by the spin.
3. Grainy average at rest: the mass turn acts only at random ticks (rate lam), each tick multiplying by
   (1 + (m/lam) mt). (a) Average the four-part value over tick placements, then read the offset: the circle.
   (b) Read the offset from each placement, then average: a slowly closing spiral. (c) Same ticks, but each tick a
   plain reversal of a light-speed walker (Kac's telegraph walk): it coasts out 1/(2m) and stops.
4. In motion (momentum p along x, G = i p s1 + m mt): the velocity flip s1 splits into a steady part and a turning
   part; their sizes squared are (p/E)^2 and (m/E)^2, adding to 1. The crosswise offset has radius 1/(2E) and turns at
   rate 2E.
numpy only; fixed seed; a few seconds. Writes figures/la21_offcentre.png.
"""
import numpy as np

I = np.eye(4)
def M(f): return np.array([f(e) for e in I]).T
s1 = np.diag([1, -1, 1, -1.])
s2 = M(lambda v: np.array([v[1], v[0], -v[3], -v[2]]))
s3 = M(lambda v: np.array([v[3], v[2], v[1], v[0]]))
mt = M(lambda v: np.array([-v[3], -v[2], v[1], v[0]]))
S = [s1, s2, s3]
m = 1.0
ok = lambda a, b: bool(np.allclose(a, b))

print("1. At rest, from the built rule")
R = [mt @ s / (2 * m) for s in S]
Sz = 0.5 * mt @ s1 @ s2
print("   flips square to 1, mass turn to -1, all anticommute:",
      all(ok(s @ s, I) and ok(s @ mt, -mt @ s) for s in S) and ok(mt @ mt, -I)
      and all(ok(S[i] @ S[j], -S[j] @ S[i]) for i in range(3) for j in range(i)))
print("   offset size: R_i^2 = 1/(4m^2) for each i:", all(ok(r @ r, I / (4 * m * m)) for r in R))
print("   spin: S_z^2 = 1/4, kept at rest (commutes with mt):", ok(Sz @ Sz, I / 4), ok(Sz @ mt, mt @ Sz))
print("   velocity turns into offset at rate 2m: [s1, m mt] = 2m s1 mt, [s1 mt, m mt] = -2m s1:",
      ok(s1 @ (m * mt) - (m * mt) @ s1, 2 * m * s1 @ mt), ok(s1 @ mt @ (m * mt) - (m * mt) @ s1 @ mt, -2 * m * s1))
print("   loop identity m (R_1 s_2 - R_2 s_1) = 2 S_z:", ok(m * (R[0] @ s2 - R[1] @ s1), 2 * Sz))

def turn(t):   # e^{G t} at rest, G = m mt, with mt^2 = -1
    return np.cos(m * t) * I + np.sin(m * t) * mt

print("2. The averaged offset's path, for the two spin states with s1 u = u")
ts = np.linspace(0, np.pi / m, 201)
paths = {}
for sign in [1, -1]:
    A = np.vstack([s1 - I, mt @ s2 - sign * I]); u = np.linalg.svd(A)[2][-1]
    xy = np.array([[u @ turn(-t) @ R[i] @ turn(t) @ u for i in range(2)] for t in ts])
    r = np.hypot(xy[:, 0], xy[:, 1])
    ang = np.unwrap(np.arctan2(xy[:, 1], xy[:, 0]))
    rate = (ang[-1] - ang[0]) / (ts[-1] - ts[0])
    paths[sign] = (u, xy)
    print(f"   spin S_z = {u @ Sz @ u:+.2f}: radius {r.min():.4f} to {r.max():.4f}, turning rate {rate:+.4f}"
          f" (2m = {2 * m:.1f}), offset along the spin {np.max(np.abs([u @ turn(-t) @ R[2] @ turn(t) @ u for t in ts])):.4f}")

print("3. Grainy ticks at rest (spin -1/2 state), 4000 placements")
rng = np.random.default_rng(20)
u, xy = paths[-1]
T = 3 * np.pi / m; tt = np.linspace(0, T, 61)
for lam in [4.0, 16.0, 64.0]:
    a = m / lam; th = np.arctan(a)
    N = rng.poisson(lam * np.diff(np.concatenate([[0], tt]))[None, :], size=(4000, len(tt))).cumsum(1)
    amp_sum = np.zeros((len(tt), 4)); pred = np.zeros((len(tt), 2))
    for k in range(len(tt)):
        W = (1 + a * a) ** (N[:, k] / 2.0)
        ang = th * N[:, k]
        psi = (W * np.cos(ang))[:, None] * u[None, :] + (W * np.sin(ang))[:, None] * (mt @ u)[None, :]
        amp_sum[k] = psi.mean(0)
        nrm = (psi * psi).sum(1)
        pred[k] = [np.mean(np.einsum('si,ij,sj->s', psi, R[i], psi) / nrm) for i in range(2)]
    smooth = np.array([[u @ turn(-t) @ R[i] @ turn(t) @ u for i in range(2)] for t in tt])
    am = amp_sum / np.sqrt((amp_sum ** 2).sum(1))[:, None]
    avg_amp = np.array([[v @ R[i] @ v for i in range(2)] for v in am])
    e_amp = np.max(np.abs(avg_amp - smooth)); r_end = np.hypot(*pred[-1])
    print(f"   grain 1/{lam:.0f}: (a) average the value, then read: off the circle by {e_amp:.3f};"
          f" (b) read each, then average: radius after 3 turns {r_end:.3f} (circle 0.500,"
          f" expected {0.5 * np.exp(-lam * T * (1 - np.cos(2 * th))):.3f})")
    if lam == 16.0: keep = (tt, avg_amp, pred)
# (c) the telegraph walker: same tick rate m, each tick a plain reversal
paths_n, steps = 80000, 600; dt = T / steps
v = np.ones(paths_n); x = np.zeros(paths_n); tele = [0.0]
for _ in range(steps):
    x += v * dt; v = np.where(rng.random(paths_n) < m * dt, -v, v); tele.append(x.mean())
tele = np.array(tele); tgrid = np.linspace(0, T, steps + 1)
print(f"   (c) plain reversals at rate m: mean distance at the end {tele[-1]:.3f}, exact (1 - e^(-2mT))/(2m) = "
      f"{(1 - np.exp(-2 * m * T)) / (2 * m):.3f}; largest gap to exact {np.max(np.abs(tele - (1 - np.exp(-2 * m * tgrid)) / (2 * m))):.3f}")

print("4. In motion: the light-speed budget")
budget = []
for p in [0.0, 0.5, 1.0, 3.0, 10.0]:
    G = 1j * p * s1 + m * mt; E = np.hypot(p, m); Gi = np.linalg.inv(G)
    even = (s1 + G @ s1 @ Gi) / 2; odd = (s1 - G @ s1 @ Gi) / 2
    tr_odd = ok(s2 @ G, -G @ s2)   # the crosswise flip is all turning
    # crosswise offset radius: v_y(t) = s2 e^{2Gt}, so offset = s2 G / (2 E^2), size 1/(2E)
    Ry = s2 @ G / (2 * E * E)
    print(f"   p = {p:4.1f}: steady^2 = (p/E)^2? {ok(even @ even, (p / E) ** 2 * I)}, turning^2 = (m/E)^2? "
          f"{ok(odd @ odd, (m / E) ** 2 * I)}, sum = {(p / E) ** 2 + (m / E) ** 2:.3f}; crosswise all turning {tr_odd},"
          f" radius 1/(2E) = {1 / (2 * E):.3f}? {ok(Ry @ Ry, I / (4 * E * E))}")

import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 3, figsize=(15, 4.8))
a0 = ax[0]
uu, pxy = paths[1]
a0.plot(pxy[:, 0], pxy[:, 1], color="#2a6fdb", lw=2.5)
for k in (20, 70, 120, 170):
    a0.annotate("", xy=pxy[k + 6], xytext=pxy[k], arrowprops=dict(arrowstyle="-|>", color="#2a6fdb", lw=2, mutation_scale=22))
a0.plot([0], [0], "o", ms=13, mfc="white", mec="#d9822b", mew=2); a0.plot([0], [0], "o", ms=4, color="#d9822b")
a0.text(0.06, -0.12, "spin +1/2 (out of the page)", color="#d9822b", fontsize=9)
a0.annotate("radius ħ/2mc", xy=(0.354, 0.354), xytext=(0.45, 0.62), fontsize=9, arrowprops=dict(arrowstyle="-", color="#555"))
a0.text(-0.78, -0.74, "spin −1/2 goes round the other way", fontsize=9, color="#555")
a0.set_aspect("equal"); a0.set_xlim(-0.8, 0.8); a0.set_ylim(-0.8, 0.8)
a0.set_title("A. The writer's offset at rest:\nradius ħ/2mc, at light speed, sense set by the spin")
a0.set_xlabel("x (units of ħ/mc)"); a0.set_ylabel("y")
a1 = ax[1]; tt, avg_amp, pred = keep
a1.plot(tgrid, [u @ turn(-t) @ R[0] @ turn(t) @ u for t in tgrid], color="#2a6fdb", lw=2,
        label="smooth rule")
a1.plot(tt, avg_amp[:, 0], "o", color="#2a6fdb", ms=4, label="grainy ticks: average the value, then read")
a1.plot(tt, pred[:, 0], "-", color="#7a4fb0", lw=1.5, label="grainy ticks: read each, then average")
a1.plot(tgrid, tele, color="#888", lw=2, label="plain reversals (classical walk)")
a1.axhline(0.5, color="#ccc", ls=":", lw=1)
a1.set_title("B. Same grainy ticks, two kinds of turn\n(grain 1/16; offset along x)")
a1.set_xlabel("time (units of ħ/mc²)"); a1.set_ylim(-0.95, 0.6); a1.legend(fontsize=8, loc="lower center", ncol=1)
a2 = ax[2]; ps = np.linspace(0, 6, 200); Es = np.hypot(ps, m)
a2.plot(ps / Es, ps / Es, color="#d9822b", lw=2, label="steady share p/E")
a2.plot(ps / Es, m / Es, color="#2a6fdb", lw=2, label="turning share m/E = 1/γ")
a2.set_xlabel("travel speed p/E (units of c)"); a2.set_ylabel("share of light speed")
a2.set_title("C. In motion: the two shares, squared, add to 1\n(the propeller radius ħ/2E follows the blue curve)")
a2.legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/la21_offcentre.png", dpi=110)
print("wrote figures/la21_offcentre.png")
