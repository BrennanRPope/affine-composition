"""4.4.29.31 Lovelock's assumptions: which ones do the axioms deliver?

The ruler check (4.4.29.30, C80) got Einstein's equation from Lovelock's theorem (1971): in four dimensions, the only
field equation that is (a) built from a metric, (b) local, (c) at most second order in derivatives and (d) divergence-free
(automatically conserved) is Einstein's, plus a cosmological constant. (d) is what fairness to relabelling buys
(Noether 1918, the Bianchi identity). Each one is taken here in turn, against the axioms (docs/AXIOMS.md).
L1  one time direction: compose boosts with the operation (C10's map). Does the composed frame keep -t^2 + x^2, and
    does a Euclidean (all-ruler) composition fail?
L2  locality and second order: frames that sync only with their neighbours give a cost of first differences. On a
    lattice of spacing h, how fast do that cost and its field equation approach the continuum ones, and what weight do
    the higher derivatives carry?
L3  rule-it-out, fairness: is a plain sum of frame disagreements fair (a) to turning each frame on its own and (b) to
    relabelling the points? Against: the sum of loop turns (relative turns around each small loop).
L4  conservation: with a fair cost, is the divergence of Einstein's tensor zero identically (no conservation imposed)?
"""
import json, numpy as np, sympy as sp
out, res = [], {}
def say(s): print(s); out.append(s)
rng = np.random.default_rng(31)

# ---------- L1: one time direction ----------
d = lambda u: 2*u/(1 - u)                          # C10's map: d(u ⊕ v) = d(u) ∘_1 d(v)
dinv = lambda w: w/(2 + w)
op = lambda a, b, k: a + b + k*a*b
us = rng.uniform(-0.95, 0.95, 4000); vs = rng.uniform(-0.95, 0.95, 4000)
comp = dinv(op(d(us), d(vs), 1.0)); rel = (us + vs)/(1 + us*vs)
say(f"L1 composing velocities with the operation on dial 1 through C10's map: max |result - (u+v)/(1+uv)| = {np.max(abs(comp - rel)):.1e}")
w = rng.uniform(-0.95, 0.95, (200, 50)); u = w[:, 0].copy()
for j in range(1, 50): u = dinv(op(d(u), d(w[:, j]), 1.0))
say(f"   50 boosts in a row: every |speed| stays below light's 1 (closest gap to 1: {1 - np.max(abs(u)):.1e})")
def boost(v):
    g = 1/np.sqrt(1 - v*v); return np.array([[g, g*v], [g*v, g]])
eta = np.diag([-1.0, 1.0]); Bt = np.eye(2)
for v in w[0, :50]: Bt = boost(v) @ Bt
say(f"   the composed frame keeps -t^2 + x^2: |B^T eta B - eta| = {np.max(abs(Bt.T @ eta @ Bt - eta)):.1e}")
eu = w[0, :10].copy(); x = 0.0
for v in eu: x = (x + v)/(1 - x*v) if abs(1 - x*v) > 1e-12 else np.inf
say(f"   the all-ruler (Euclidean) rule (u+v)/(1-uv) after 10 steps: {x:.3g}; it has no wall and passes through infinity,")
say("   so the one time direction comes from the operation's dial, not from a choice (C10, proved in Lean).")
res['L1'] = dict(max_err=float(np.max(abs(comp - rel))), eta_err=float(np.max(abs(Bt.T @ eta @ Bt - eta))))

# ---------- L2: locality and second order in the large-scale limit ----------
f = lambda x: np.sin(x) + 0.3*np.cos(3*x); fp = lambda x: np.cos(x) - 0.9*np.sin(3*x); fpp = lambda x: -np.sin(x) - 2.7*np.cos(3*x)
exact = np.pi*(1 + 0.81)                            # ∫_0^{2π} f'^2 dx
hs, cerr, eerr, ratio4 = [], [], [], []
for n in [16, 32, 64, 128, 256, 512]:
    h = 2*np.pi/n; xg = np.arange(n)*h; fg = f(xg)
    cost = np.sum(((np.roll(fg, -1) - fg)/h)**2)*h
    lap = (np.roll(fg, -1) - 2*fg + np.roll(fg, 1))/h**2
    hs.append(h); cerr.append(abs(cost - exact)/exact); eerr.append(np.max(abs(lap - fpp(xg)))/np.max(abs(fpp(xg))))
p_cost = np.polyfit(np.log(hs), np.log(cerr), 1)[0]; p_eq = np.polyfit(np.log(hs), np.log(eerr), 1)[0]
say(f"L2 nearest-neighbour sync on a ring, spacing h: cost error falls as h^{p_cost:.2f}, field-equation error as h^{p_eq:.2f}")
say("   (the neighbour equation is f'' + (h^2/12) f'''' + ...: every derivative past the second carries a factor h^2 or smaller,")
say("   so at scales much larger than a cell the equation is second order; at the cell scale it is not)")
res['L2'] = dict(h=hs, cost_err=cerr, eq_err=eerr, p_cost=float(p_cost), p_eq=float(p_eq))

# ---------- L3: rule-it-out, fairness ----------
# (a) turning each frame on its own. A square lattice of frame angles phi; link turns A_ij (the relative turn that carries
# frame j onto frame i). Plain cost: sum (phi_i - phi_j)^2. Loop cost: sum over plaquettes of (1 - cos(loop turn)).
N = 24
A_x = rng.normal(0, 0.3, (N, N)); A_y = rng.normal(0, 0.3, (N, N)); phi = rng.normal(0, 0.3, (N, N))
def plain(phi): return np.sum((np.roll(phi, -1, 0) - phi)**2) + np.sum((np.roll(phi, -1, 1) - phi)**2)
def loop(Ax, Ay):
    F = Ax + np.roll(Ay, -1, 0) - np.roll(Ax, -1, 1) - Ay
    return np.sum(1 - np.cos(F))
alpha = rng.uniform(-np.pi, np.pi, (N, N))          # turn every frame by its own angle
phi2 = phi + alpha; Ax2 = A_x + alpha - np.roll(alpha, -1, 0); Ay2 = A_y + alpha - np.roll(alpha, -1, 1)
pa, pb, la, lb = plain(phi), plain(phi2), loop(A_x, A_y), loop(Ax2, Ay2)
say(f"L3a turning each frame on its own: plain cost {pa:.1f} -> {pb:.1f}; loop-turn cost {la:.6f} -> {lb:.6f}")
res['L3a'] = dict(plain=[float(pa), float(pb)], loop=[float(la), float(lb)])
# (b) relabelling the points. The unit sphere's tangent frames, on two meshes: a latitude-longitude grid (its own
# east/north frames) and a cube-sphere grid (frames along its own grid lines). Plain cost: sum over grid edges of
# |e_i - e_j|^2 for the frame vectors. Loop cost: total turn around every small loop = sum of angle deficits.
def sph(v): return v/np.linalg.norm(v, axis=-1, keepdims=True)
def plain_cost_grid(P):
    """P: (n, m, 3) points on the sphere, a grid; frames = unit tangents along the grid's own two directions"""
    e1 = sph(np.gradient(P, axis=0)); e2 = sph(np.gradient(P, axis=1))
    c = 0.0
    for e in (e1, e2):
        c += np.sum(np.linalg.norm(e[1:] - e[:-1], axis=-1)**2) + np.sum(np.linalg.norm(e[:, 1:] - e[:, :-1], axis=-1)**2)
    return c
def deficit_total(P):
    """split each grid cell into two triangles; total angle deficit over all interior vertices of a closed mesh =
    sum over triangles of (angle sum - pi) on the sphere's chords; computed as 2*pi*V - sum of angles"""
    tris = []
    n, m, _ = P.shape
    for i in range(n - 1):
        for j in range(m - 1):
            a, b, c_, dd = P[i, j], P[i + 1, j], P[i + 1, j + 1], P[i, j + 1]
            tris += [(a, b, c_), (a, c_, dd)]
    return tris
def lat_long(n):
    th = np.linspace(0.05, np.pi - 0.05, n); ph = np.linspace(0, 2*np.pi, 2*n)
    T, Ph = np.meshgrid(th, ph, indexing='ij')
    return np.stack([np.sin(T)*np.cos(Ph), np.sin(T)*np.sin(Ph), np.cos(T)], -1)
def cube_face(n, R):
    s = np.linspace(-1, 1, n); S, T = np.meshgrid(s, s, indexing='ij')
    return sph(np.stack([np.ones_like(S), S, T], -1) @ R.T)
def flat_triangle_angle_total(points_tris):
    tot = 0.0
    for a, b, c_ in points_tris:
        for p, q, r_ in ((a, b, c_), (b, c_, a), (c_, a, b)):
            u_, v_ = q - p, r_ - p
            tot += np.arccos(np.clip(np.dot(u_, v_)/np.linalg.norm(u_)/np.linalg.norm(v_), -1, 1))
    return tot
def closed_mesh_deficit(V, F):
    ang = np.zeros(len(V))
    for f_ in F:
        for k in range(3):
            p, q, r_ = V[f_[k]], V[f_[(k + 1) % 3]], V[f_[(k + 2) % 3]]
            u_, v_ = q - p, r_ - p
            ang[f_[k]] += np.arccos(np.clip(np.dot(u_, v_)/np.linalg.norm(u_)/np.linalg.norm(v_), -1, 1))
    return float(np.sum(2*np.pi - ang))
def uv_sphere_mesh(n):
    V = [[0, 0, 1]]; F = []
    th = np.linspace(0, np.pi, n + 1)[1:-1]; ph = np.linspace(0, 2*np.pi, 2*n, endpoint=False)
    for t_ in th:
        for p_ in ph: V.append([np.sin(t_)*np.cos(p_), np.sin(t_)*np.sin(p_), np.cos(t_)])
    V.append([0, 0, -1]); m = len(ph); last = len(V) - 1
    idx = lambda i, j: 1 + i*m + (j % m)
    for j in range(m): F.append([0, idx(0, j), idx(0, j + 1)])
    for i in range(len(th) - 1):
        for j in range(m):
            F += [[idx(i, j), idx(i + 1, j), idx(i + 1, j + 1)], [idx(i, j), idx(i + 1, j + 1), idx(i, j + 1)]]
    for j in range(m): F.append([last, idx(len(th) - 1, j + 1), idx(len(th) - 1, j)])
    return np.array(V, float), F
def cube_sphere_mesh(n):
    V, F, key = [], [], {}
    def vid(p):
        k = tuple(np.round(p, 9))
        if k not in key: key[k] = len(V); V.append(p)
        return key[k]
    s = np.linspace(-1, 1, n + 1)
    for ax_ in range(3):
        for sign in (1, -1):
            for i in range(n):
                for j in range(n):
                    def P(a, b):
                        q = np.zeros(3); q[ax_] = sign; q[(ax_ + 1) % 3] = a; q[(ax_ + 2) % 3] = b
                        return q/np.linalg.norm(q)
                    a = vid(P(s[i], s[j])); b = vid(P(s[i + 1], s[j])); c_ = vid(P(s[i + 1], s[j + 1])); dd = vid(P(s[i], s[j + 1]))
                    F += [[a, b, c_], [a, c_, dd]] if sign > 0 else [[a, c_, b], [a, dd, c_]]
    return np.array(V), F
def frame_plain_cost(V, F, frame):
    """plain cost: sum over mesh edges of |e(p) - e(q)|^2 for one tangent frame vector field e"""
    E = set()
    for f_ in F:
        for k in range(3): E.add(tuple(sorted((f_[k], f_[(k + 1) % 3]))))
    e = frame(V)
    return float(sum(np.sum((e[a] - e[b])**2) for a, b in E)), len(E)
def east(V):   # the latitude-longitude labels' own frame: points east (undefined at the poles)
    z = np.array([0, 0, 1.0]); e = np.cross(z, V); nrm = np.linalg.norm(e, axis=1, keepdims=True)
    return np.where(nrm > 1e-9, e/np.maximum(nrm, 1e-12), 0)
def cube_frame(V):  # the cube labels' own frame: the tangent of the first grid direction of the face the point is on
    out_ = np.zeros_like(V)
    for i, p in enumerate(V):
        ax_ = int(np.argmax(abs(p))); t = np.zeros(3); t[(ax_ + 1) % 3] = 1.0
        t = t - np.dot(t, p)*p; out_[i] = t/np.linalg.norm(t)
    return out_
L3b = []
for n in [8, 16, 32]:
    V1, F1 = uv_sphere_mesh(n); V2, F2 = cube_sphere_mesh(n//2)
    d1, d2 = closed_mesh_deficit(V1, F1), closed_mesh_deficit(V2, F2)
    p1, E1 = frame_plain_cost(V1, F1, east); p2, E2 = frame_plain_cost(V2, F2, cube_frame)
    L3b.append(dict(n=n, loop_ll=d1/np.pi, loop_cube=d2/np.pi, plain_ll=p1, plain_cube=p2))
    say(f"L3b sphere, two labellings (n = {n}): loop-turn total = {d1/np.pi:.6f} pi (lat-long), {d2/np.pi:.6f} pi (cube);"
        f" plain frame cost = {p1:.2f} (lat-long), {p2:.2f} (cube)")
say("   the loop-turn total is 4 pi on every mesh and labelling (Descartes, Gauss-Bonnet): fair to relabelling, exactly, in 2D.")
say("   the plain cost depends on the labelling and grows as the mesh refines (any frames on a sphere need defects:")
say("   the hairy-ball theorem), so on the sphere the plain sum is not even finite in the limit.")
res['L3b'] = L3b
# (c) the clean case: flat space, relabelled smoothly, no defects. Points (x, y) -> (x + eps sin y, y + eps sin x) on a
# periodic square; frames = the labels' own grid tangents. Fair cost of flat space should be zero on any labels.
L3c = []
for n in [16, 32, 64, 128]:
    h = 2*np.pi/n; xs_ = np.arange(n)*h; Xg, Yg = np.meshgrid(xs_, xs_, indexing='ij'); eps_ = 0.4
    P = np.stack([Xg + eps_*np.sin(Yg), Yg + eps_*np.sin(Xg)], -1)
    e1 = np.stack([np.ones_like(Xg), eps_*np.cos(Xg)], -1); e1 /= np.linalg.norm(e1, axis=-1, keepdims=True)
    plain_c = (np.sum(np.sum((np.roll(e1, -1, 0) - e1)**2, -1)) + np.sum(np.sum((np.roll(e1, -1, 1) - e1)**2, -1)))
    # loop turns: total turn of a vector carried around each cell of the flat (deformed) mesh = sum of interior-angle
    # deficits; on a flat sheet each vertex's four angles add to 2 pi
    def ang(a, b, c_):
        u_, v_ = b - a, c_ - a; return np.arccos(np.clip(np.sum(u_*v_, -1)/np.linalg.norm(u_, axis=-1)/np.linalg.norm(v_, axis=-1), -1, 1))
    def wrap(D):  # periodic differences on the torus of side 2 pi
        return (D + np.pi) % (2*np.pi) - np.pi
    R0 = P; Rx = np.roll(P, -1, 0); Ry = np.roll(P, -1, 1); Rxm = np.roll(P, 1, 0); Rym = np.roll(P, 1, 1)
    def angle_at(c0, a, b):
        u_, v_ = wrap(a - c0), wrap(b - c0)
        cr = u_[..., 0]*v_[..., 1] - u_[..., 1]*v_[..., 0]; dt = np.sum(u_*v_, -1)
        return np.arctan2(cr, dt) % (2*np.pi)
    tot = angle_at(R0, Rx, Ry) + angle_at(R0, Ry, Rxm) + angle_at(R0, Rxm, Rym) + angle_at(R0, Rym, Rx)
    loop_c = float(np.max(abs(tot - 2*np.pi)))
    L3c.append(dict(n=n, plain=float(plain_c), loop=loop_c))
    say(f"L3c flat sheet, smoothly relabelled (n = {n}): plain frame cost = {plain_c:.4f}; largest loop turn = {loop_c:.1e}")
say("   flat space costs nothing under loop turns on any labels; the plain cost settles to a nonzero value (the labels'")
say("   own bending), so a plain sync sum charges for relabelling: ruled out as the fair cost.")
res['L3c'] = L3c

# ---------- L4: conservation comes free with a fair cost ----------
t, r, th, ph = sp.symbols('t r theta phi', positive=True); X = [t, r, th, ph]
A, B = sp.Function('A')(r), sp.Function('B')(r)
g = sp.diag(-A, B, r**2, r**2*sp.sin(th)**2); gi = g.inv()
Gam = [[[sp.simplify(sum(gi[a, dd]*(sp.diff(g[dd, b], X[cc]) + sp.diff(g[dd, cc], X[b]) - sp.diff(g[b, cc], X[dd])) for dd in range(4))/2)
         for cc in range(4)] for b in range(4)] for a in range(4)]
Ric = sp.zeros(4)
for b in range(4):
    for cc in range(4):
        Ric[b, cc] = sp.simplify(sum(sp.diff(Gam[a][b][cc], X[a]) - sp.diff(Gam[a][b][a], X[cc])
                         + sum(Gam[a][a][dd]*Gam[dd][b][cc] - Gam[a][cc][dd]*Gam[dd][b][a] for dd in range(4)) for a in range(4)))
Rs = sp.simplify(sum(gi[a, b]*Ric[a, b] for a in range(4) for b in range(4)))
Gup = sp.simplify(gi*Ric*gi - gi*Rs/2)
div = [sp.simplify(sum(sp.diff(Gup[m, nn], X[m]) for m in range(4)) + sum(Gam[m][m][l]*Gup[l, nn] for m in range(4) for l in range(4))
                   + sum(Gam[nn][m][l]*Gup[m, l] for m in range(4) for l in range(4))) for nn in range(4)]
say(f"L4 divergence of Einstein's tensor for any static round metric (A(r), B(r) free): {div}")
say("   zero identically: with a fair cost, the source side has to be conserved, nothing added (Bianchi; Noether 1918)")
Lam = sp.symbols('Lambda'); say("   Lovelock also allows + Lambda g (a cosmological constant); it is just as fair and the axioms here do not fix it")
res['L4'] = dict(div=[str(x) for x in div])
json.dump(res, open('results.json', 'w'), indent=1)
open('checks_output.txt', 'w').write('\n'.join(out) + '\n')
