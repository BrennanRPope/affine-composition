"""DRAFT. The mean index of each catalog orbit, in the frame the problem itself gives (Jacobi coordinates, which split off
the centre of mass exactly; turning the frame with the triangle changes nothing, since a rotation of the plane acts on
positions and momenta together with complex determinant 1).

Mean index Delta = lim mu(gamma^m) / m.  It equals the rotation number of the linearised flow acting on Lagrangian planes:
follow one plane (kept as an orthonormal frame, so growth does no harm), and Delta = lim angle(det(X - iY)^2) / (2 pi m)
over m periods (Souriau's map; the mean index as a rotation number: Salamon-Zehnder 1992, Long 2002, ch. 10).
The fractional part of Delta is already known exactly from the monodromy (sum of Krein-normalised theta_j / pi + #IH,
cz.py), so this estimate only has to fix the whole-number part:  G = round(estimate - mean_hat),  Delta = mean_hat + G.
Check built in: the estimate must land within 0.25 of mean_hat + an integer.
Writes meanindex.jsonl as it goes, then meanindex.json."""
import json, os, numpy as np, multiprocessing as mp
import cb3, cz

# Jacobi coordinates for three unit masses: rho1 = r2 - r1, rho2 = r3 - (r1 + r2)/2, R = (r1 + r2 + r3)/3
A3 = np.array([[-1, 1, 0], [-0.5, -0.5, 1], [1 / 3, 1 / 3, 1 / 3]])
A = np.kron(A3, np.eye(2))                                   # acts on (x1, y1, x2, y2, x3, y3)
C = np.block([[A, np.zeros((6, 6))], [np.zeros((6, 6)), np.linalg.inv(A).T]])
Ci = np.linalg.inv(C)
KEEP = [0, 1, 2, 3, 6, 7, 8, 9]                              # rho1, rho2 positions and their momenta
J8 = cz.Jmat(4)

def souriau(Z, n=4):
    """Souriau map of the plane: W = U U^T with U = X - iY (unitary, symmetric, the same for any frame of the plane).
    det W = det(U)^2; sign: a positive-definite H turns it forward."""
    U = Z[:n] - 1j * Z[n:]
    return U @ U.T

def frame8(X):
    """flow f, rotation g and the gradients of H, L at X, in the 8 Jacobi coordinates kept."""
    f = (C @ cb3.field(X))[KEEP]; g = (C @ cb3.rot_gen(X))[KEEP]
    G = (cb3.grad_conserved(X)[4:6] @ Ci)[:, KEEP]
    return f, g, G

def onto_W(V, G):
    """Euclidean projection onto W = {dH = dL = 0}, the tangent of the energy and angular-momentum level."""
    return V - G.T @ np.linalg.solve(G @ G.T, G @ V)

def start_plane(X0, seed=0):
    """two vectors v1, v2 in W with omega(v1, v2) = 0.  With f and g they span a Lagrangian plane, since f and g are
    omega-orthogonal to all of W (omega(v, f) = dH(v), omega(v, g) = dL(v)) and to each other (H is rotation-invariant)."""
    rng = np.random.default_rng(seed); f, g, G = frame8(X0)
    v1, u, r = onto_W(rng.standard_normal((8, 3)), G).T
    om = lambda x, y: x @ J8 @ y
    v2 = r - om(v1, r) / om(v1, u) * u
    return np.column_stack([v1, v2])

def mean_index(X0, T, N, periods=14, cap=0.3, kep=0.05, skip=2, settle=False):
    """mean index = rotation number, / (2 pi), of the linearised flow on one Lagrangian plane, averaged over the
    periods after the first skip.  The plane is span(v1, v2, f, g): f (the flow) and g (the rotation) are pinned to
    their exact values at every point, and v1, v2 are carried by the variational flow and kept on W, with their f and g parts removed (so they
    stand for the reduced 4-dimensional problem).  Pinning matters:
    the two neutral blocks (time-energy, rotation-angular momentum) are Jordan blocks whose round-off splits them into
    spurious rotating pairs, and a plane left free in them wanders.  The turn of a step is the sum of the
    eigen-angles of W(new) W(old)^-1 (W the Souriau map), and a step where any one of them exceeds cap is redone in
    two halves, so the angle is never under-sampled (close encounters also get small steps from the Kepler time)."""
    V = start_plane(X0)
    def plane(X, V):
        f, g, G = frame8(X); Q, _ = np.linalg.qr(np.column_stack([V, f, g])); return Q
    Z = plane(X0, V); ang = 0.0; per = [0.0]; nsteps = 0; jmax = 0.0
    def adv(X, V, Z, dt, depth=0):
        nonlocal ang, nsteps, jmax
        Xn, P = cb3.flow_var(X, dt)
        Vn = (C @ P @ Ci)[np.ix_(KEEP, KEEP)] @ V
        fn, gn, Gn = frame8(Xn); F = np.column_stack([fn, gn])
        Vn = onto_W(Vn, Gn); Vn = Vn - F @ np.linalg.lstsq(F, Vn, rcond=None)[0]   # drop the f, g parts: they don't
        Vn, _ = np.linalg.qr(Vn)                          # change the plane, but would grow and swamp v1, v2
        Zn = plane(Xn, Vn)
        ph = np.angle(np.linalg.eigvals(souriau(Zn) @ souriau(Z).conj().T))   # each eigen-angle of the step
        d = float(ph.sum())                                   # their sum is the turn of det: no 2 pi aliasing
        if np.abs(ph).max() > cap and depth < 40:             # unless one eigen-angle alone passes pi
            Xm, Vm, Zm = adv(X, V, Z, dt / 2, depth + 1); return adv(Xm, Vm, Zm, dt / 2, depth + 1)
        ang += d; nsteps += 1; jmax = max(jmax, float(np.abs(ph).max())); return Xn, Vn, Zn
    h = T / N
    def rmin(X):
        r = X[:6].reshape(3, 2)
        return min(np.linalg.norm(r[i] - r[j]) for i in range(3) for j in range(i + 1, 3))
    for _ in range(periods):
        X = X0.copy(); t = 0.0
        while t < T - 1e-12:
            dt = min(h, kep * rmin(X) ** 1.5, T - t)      # a fixed number of steps per close pass (Kepler time r^1.5)
            X, V, Z = adv(X, V, Z, dt); t += dt
        Z = plane(X0, V)                                  # back at the start point: re-pin f, g there
        per.append(ang)
        inc = np.diff(per) / (2 * np.pi)
        if settle and len(inc) >= 4 and np.ptp(inc[-3:]) < 1e-3:   # no elliptic pair: the plane has settled and every
            return float(inc[-1]), jmax, dict(per=per, nsteps=nsteps, settled=True)   # lap adds the same amount
    per = np.array(per); hh = skip
    return (per[-1] - per[hh]) / (2 * np.pi * (periods - hh)), jmax, dict(per=list(per), nsteps=nsteps, settled=False)

def one(o):
    """one orbit; an integration failure is retried once with a finer step near close passes, then recorded."""
    if not o.get('ok'): return None
    import time
    X0 = cb3.suvakov(o['v1'], o['v2']); L = len(o['word']); t0 = time.time(); err = None
    for kep in (0.05, 0.02):
        try:
            D, jmax, info = mean_index(X0, o['T'], 20 * L, kep=kep, settle=o['klass'] in ('H-H', 'H-IH', 'IH-IH', 'CU')); break
        except RuntimeError as e:
            err = str(e)
    else:
        return dict(cls=o['cls'], failed=err)
    return dict(cls=o['cls'], word=o['word'], T=o['T'], Tstar=o['Tstar'], klass=o['klass'], rel_pal=o['rel_pal'],
                Delta=float(D), jmax=jmax, nsteps=info['nsteps'], per=[float(x) for x in info['per']], kep=kep, settled=info['settled'], secs=time.time() - t0)

if __name__ == '__main__':
    # results are appended one orbit at a time to meanindex.jsonl, so a crash or restart loses nothing
    d = json.load(open(os.path.join(cb3.HERE, 'floquet.json')))
    czd = {r['cls']: r for r in json.load(open(os.path.join(cb3.HERE, 'cz.json')))}
    part = os.path.join(cb3.HERE, 'meanindex.jsonl')
    done = {json.loads(l)['cls'] for l in open(part)} if os.path.exists(part) else set()
    todo = [o for o in d if o.get('ok') and o['cls'] not in done]
    todo.sort(key=lambda o: o['T'])                            # short orbits first
    print('to do', len(todo), 'already done', len(done), flush=True)
    with mp.Pool(4) as p, open(part, 'a') as f:
        for k, r in enumerate(p.imap_unordered(one, todo)):
            if r: f.write(json.dumps(r) + '\n'); f.flush()
            if k % 20 == 0: print(k + 1, 'of', len(todo), r.get('cls') if r else None, flush=True)
    from finalize_mean import finalize
    finalize()                                            # writes meanindex.json and prints the checks
