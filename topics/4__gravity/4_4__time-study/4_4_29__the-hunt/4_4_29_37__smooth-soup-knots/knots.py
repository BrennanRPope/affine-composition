"""4.4.29.37 tools. A knot in a smooth soup: a field n: R^3 -> S^2 on a periodic grid.
The stretch cost (k2) is axiom 3's sync written for a smooth field; the twist cost (k4) is the square of the
operation's order gap (the Skyrme/Faddeev term, known math), which the page reads off the operation.
Energy E = sum h^3 [ (k2/2) sum_i |d_i n|^2 + (k4/2) sum_{i<j} F_ij^2 ],  F_ij = n.(d_i n x d_j n).
k4 is the strength of the order-gap (twist) cost; k4 = 0 is what commuting values give.
Forward differences, Berg-Luscher solid-angle area form, exact projected gradient, arrested-Newton flow."""
import numpy as np

def D(f, i, h):
    return (np.roll(f, -1, axis=i+1) - np.roll(f, 1, axis=i+1)) / (2*h)

def lap(f, h):
    out = -6*f
    for i in range(3):
        out = out + np.roll(f, 1, axis=i+1) + np.roll(f, -1, axis=i+1)
    return out / h**2

def cross(a, b):
    return np.stack([a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]])

def dot(a, b):
    return (a*b).sum(0)

def fd(f, i, h):
    return (np.roll(f, -1, axis=i+1) - f)/h

def solid(a, b, c):
    """Signed solid angle of the spherical triangle (a, b, c) and its gradients (Berg-Luscher)."""
    T = dot(a, cross(b, c))
    Dn = 1 + dot(a, b) + dot(b, c) + dot(c, a)
    W = 2/(T*T + Dn*Dn + 1e-30)
    O = 2*np.arctan2(T, Dn)
    ga = W*(Dn*cross(b, c) - T*(b + c))
    gb = W*(Dn*cross(c, a) - T*(a + c))
    gc = W*(Dn*cross(a, b) - T*(a + b))
    return O, ga, gb, gc

def sh(f, i, s):
    return np.roll(f, s, axis=i+1)

def pieces(n, h, grads=False):
    """Forward differences d_i n and the lattice area form F_ij = (solid angle of the plaquette)/h^2.
    The solid angle sees every way the field can wrap the sphere, even a jump to the opposite point,
    which forward-difference cross products miss."""
    d = [(sh(n, i, -1) - n)/h for i in range(3)]
    F = {}; G = {}
    for i in range(3):
        for j in range(i+1, 3):
            a = n; b = sh(n, i, -1); c = sh(b, j, -1); dd = sh(n, j, -1)
            O1, ga1, gb1, gc1 = solid(a, b, c)
            O2, ga2, gc2, gd2 = solid(a, c, dd)
            F[(i, j)] = (O1 + O2)/h**2
            if grads:
                G[(i, j)] = (ga1 + ga2, gb1, gc1 + gc2, gd2)
    return (d, F, G) if grads else (d, F)

def energy(n, h, k2, k4):
    d, F = pieces(n, h)
    e2 = 0.5*k2*h**3*sum((x**2).sum() for x in d)
    e4 = 0.5*k4*h**3*sum((f**2).sum() for f in F.values())
    return float(e2), float(e4)

def density(n, h, k2, k4):
    d, F = pieces(n, h)
    return 0.5*k2*sum(dot(x, x) for x in d) + 0.5*k4*sum(f**2 for f in F.values())

def fdT(g, i, h):
    """Adjoint of the forward difference."""
    return (np.roll(g, 1, axis=i+1) - g)/h

def grad(n, h, k2, k4):
    """Exact gradient of the discrete energy (per cell volume h^3), projected to the sphere."""
    if k4:
        d, F, Gs = pieces(n, h, grads=True)
    else:
        d, F = pieces(n, h)
    G = k2*sum(fdT(d[i], i, h) for i in range(3))
    if k4:
        for (i, j), Fij in F.items():
            w = k4*Fij/h**2
            ga, gb, gc, gd = Gs[(i, j)]
            G += w*ga
            G += sh(w*gb, i, 1)
            G += sh(sh(w*gc, i, 1), j, 1)
            G += sh(w*gd, j, 1)
    return G - dot(G, n)*n

def normalize(n):
    return n/np.sqrt(dot(n, n))

def grid(N, h):
    x = (np.arange(N) - (N-1)/2)*h
    return np.meshgrid(x, x, x, indexing='ij')

def hopf_start(N, h, a, Q=1):
    """Standard Q=1 Hopf map with size a (Faddeev-Niemi / Battye-Sutcliffe toroidal ansatz)."""
    X, Y, Z = grid(N, h)
    r = np.sqrt(X**2+Y**2+Z**2) + 1e-12
    f = np.pi*np.exp(-(r/a)**2)  # f(0)=pi, falls fast so the box seam is quiet
    s = np.sin(f)/r
    Z1 = (X + 1j*Y)*s
    Z0 = np.cos(f) + 1j*Z*s
    W = Z1**Q / Z0  # Q here only for winding around the ring direction
    w2 = np.abs(W)**2
    n = np.stack([2*W.real, 2*W.imag, 1 - w2])/(1 + w2)
    return normalize(n).astype(np.float32)

def hopf_charge(n, h):
    d, F = pieces(n, h)
    B = np.stack([F[(1, 2)], -F[(0, 2)], F[(0, 1)]])  # B_i = 1/2 eps_ijk F_jk
    N = n.shape[1]
    k = 2*np.pi*np.fft.fftfreq(N, d=h)
    KX, KY, KZ = np.meshgrid(k, k, k, indexing='ij')
    Kv = np.stack([KX, KY, KZ]); K2 = KX**2+KY**2+KZ**2; K2[0, 0, 0] = 1
    Bh = np.fft.fftn(B, axes=(1, 2, 3))
    Ah = 1j*cross(Kv, Bh)/K2
    A = np.real(np.fft.ifftn(Ah, axes=(1, 2, 3)))
    return dot(A, B).sum()*h**3/(16*np.pi**2)

def rms_radius(n, h, k2, k4):
    N = n.shape[1]
    X, Y, Z = grid(N, h)
    e = density(n, h, k2, k4)
    return np.sqrt((e*(X**2+Y**2+Z**2)).sum()/e.sum())

def core_radius(n, h):
    """Radius of the core loop (where n is far from the vacuum e3): n3-weighted ring radius in the plane."""
    N = n.shape[1]
    X, Y, Z = grid(N, h)
    w = np.clip(-n[2], 0, None)**4
    if w.sum() == 0:
        return 0.0
    return (w*np.sqrt(X**2+Y**2)).sum()/w.sum()

def flow(n, h, k2, k4, dt, steps, every=50, log=None, dtmax=None, cap=0.02):
    """Arrested Newton flow, n'' = -grad E, with the velocity zeroed and the step shrunk
    whenever a step would raise the energy (so energy never rises)."""
    dtmax = dtmax or dt
    v = np.zeros_like(n)
    e2, e4 = energy(n, h, k2, k4); E = e2+e4
    hist = []
    for s in range(steps+1):
        if s % every == 0:
            rec = dict(step=s, e2=e2, e4=e4, E=E, rms=rms_radius(n, h, k2, k4),
                       core=core_radius(n, h), nmin=float(n[2].min()), dt=dt)
            hist.append(rec)
            if log: log(rec)
        G = grad(n, h, k2, k4)
        v = v - dt*G
        v = v - dot(v, n)*n
        step = dt*v
        mx = np.sqrt(dot(step, step)).max()
        if mx > cap:  # never move any cell far in one step, so no lattice barrier is jumped
            step *= cap/mx
        nn = normalize(n + step)
        e2n, e4n = energy(nn, h, k2, k4)
        if e2n+e4n > E:
            v[:] = 0
            dt *= 0.7
            continue
        dt = min(dt*1.01, dtmax)
        n, e2, e4, E = nn, e2n, e4n, e2n+e4n
    return n, hist
