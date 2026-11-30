# DRAFT. Miller's Fourier-restricted Euler (arXiv 2307.03434), in our 2π box.
# Part 1: exact shell equations, derived here from the wave set by summing every triad (mpmath, 40 digits).
# Part 2 (grid.py-style run in miller_grid()): the same flow on an N³ pseudo-spectral grid, to check the two agree.
# Usage:  python3 miller.py coeffs NSHELL out.json      (exact shell-equation coefficients, NSHELL shells)
#         python3 miller.py grid N T out.json           (grid run from psi_0 = 1)
import sys, json, itertools, time
import os
import numpy as np
import scipy.fft as sfft
import mpmath as mp
WK = int(os.environ.get('WORKERS', 4))
mp.mp.dps = 40

def shell(n):
    """Miller's shell n (positive half): all coordinate permutations of k^m (n = 2m) or of h^m and j^m (n = 2m+1)."""
    m = n // 2
    if n % 2 == 0: base = [(4**m + 3**m, 4**m, 4**m - 3**m)]
    else: base = [(2*4**m + 3**m, 2*4**m + 3**m, 2*4**m - 2*3**m), (2*4**m + 2*3**m, 2*4**m - 3**m, 2*4**m - 3**m)]
    return sorted({p for b in base for p in itertools.permutations(b)})

def vdir(k, num=mp):
    """Unit vector: (1,1,1) with its part along k removed."""
    k = [num.mpf(c) for c in k] if num is mp else [float(c) for c in k]
    kk = sum(c*c for c in k); ks = sum(k)
    p = [1 - ks*c/kk for c in k]; nrm = num.sqrt(sum(c*c for c in p)) if num is mp else np.sqrt(sum(c*c for c in p))
    return [c/nrm for c in p]

def coeffs(nsh):
    """dpsi_l/dt = sum over triads p + r = q (q any mode of shell l) of s_p s_r psi_n(p) psi_n(r) (v^p.r)(v^r.v^q).
    Returns, for each l, the coefficient of every psi_a psi_b product found, from every q in the shell (they must agree)."""
    modes = {}
    for n in range(nsh):
        for k in shell(n):
            modes[k] = (n, 1); modes[tuple(-c for c in k)] = (n, -1)
    V = {k: vdir(k if s > 0 else tuple(-c for c in k)) for k, (n, s) in modes.items()}
    out = []
    for l in range(nsh):
        per_q = []
        for q in shell(l):
            acc = {}
            for p, (np_, sp) in modes.items():
                r = tuple(a - b for a, b in zip(q, p))
                if r not in modes: continue
                nr, sr = modes[r]
                c = sp*sr*sum(V[p][i]*r[i] for i in range(3))*sum(V[r][i]*V[q][i] for i in range(3))
                key = tuple(sorted((np_, nr)))
                acc[key] = acc.get(key, 0) + c
            per_q.append({f'{a},{b}': float(v) for (a, b), v in acc.items() if abs(v) > mp.mpf(10)**-25})
        out.append(per_q)
    return out

def miller_grid(N, T, psi0=None, every=0.02):
    """Our pseudo-spectral solver restricted to Miller's space: keep only his modes that fit under N/3 (no aliasing),
    and replace the usual projection by the projection onto v^k at each kept mode. RK4."""
    kf = np.fft.fftfreq(N, 1/N).astype(int); KX, KY, KZ = np.meshgrid(kf, kf, kf, indexing='ij')
    lim = N // 3; shells = []
    n = 0
    while all(max(abs(c) for c in k) <= lim for k in shell(n)): shells.append(n); n += 1
    nsh = len(shells)
    Vx, Vy, Vz = (np.zeros((N, N, N)) for _ in range(3)); keep = np.zeros((N, N, N), bool); idx = []
    for n in shells:
        for k in shell(n):
            v = vdir(k, np)
            for s in (1, -1):
                i = tuple(s*c % N for c in k); keep[i] = True; Vx[i], Vy[i], Vz[i] = v
            idx.append((n, tuple(c % N for c in k), v))
    psi = np.zeros(nsh) if psi0 is None else np.array(psi0[:nsh], float)
    if psi0 is None: psi[0] = 1.0
    # u = -2 sum psi_n sum_k v^k sin(k.x)  ->  u_hat(k) = i psi v N³, u_hat(-k) = -i psi v N³
    U = np.zeros((3, N, N, N), complex)
    for n, k, v in idx:
        km = tuple(-c % N for c in k)
        for a in range(3): U[a][k] += 1j*psi[n]*v[a]*N**3; U[a][km] -= 1j*psi[n]*v[a]*N**3
    K = (KX, KY, KZ)
    def rhs(U):
        u = [np.real(sfft.ifftn(U[a], workers=WK)) for a in range(3)]
        out = np.empty_like(U)
        Nl = []
        for a in range(3):
            g = [np.real(sfft.ifftn(1j*K[b]*U[a], workers=WK)) for b in range(3)]
            Nl.append(sfft.fftn(u[0]*g[0] + u[1]*g[1] + u[2]*g[2], workers=WK))
        d = Nl[0]*Vx + Nl[1]*Vy + Nl[2]*Vz
        out[0], out[1], out[2] = -d*Vx*keep, -d*Vy*keep, -d*Vz*keep
        return out
    def read(U):
        ps = np.zeros(nsh); cnt = np.zeros(nsh)
        for n, k, v in idx:
            ps[n] += np.imag(sum(U[a][k]*v[a] for a in range(3)))/N**3; cnt[n] += 1
        return ps/cnt
    def energy(U): return float(0.5*sum(np.sum(np.abs(U[a])**2) for a in range(3))/N**6)
    rows = []; t = 0.0; dt = 0.25*(2*np.pi/N)/max(1e-9, 2*np.abs(psi).sum()*len(shell(1)))
    nxt = 0.0
    while t < T - 1e-12:
        if t >= nxt - 1e-12:
            ps = read(U); rows.append({'t': t, 'psi': ps.tolist(), 'E': energy(U)}); nxt += every
        umax = max(np.abs(np.real(sfft.ifftn(U[a], workers=WK))).max() for a in range(3))
        h = min(0.6*(2*np.pi/N)/max(umax, 1e-9), nxt - t, T - t)
        k1 = rhs(U); k2 = rhs(U + 0.5*h*k1); k3 = rhs(U + 0.5*h*k2); k4 = rhs(U + h*k3)
        U = U + h/6*(k1 + 2*k2 + 2*k3 + k4); t += h
    ps = read(U); rows.append({'t': t, 'psi': ps.tolist(), 'E': energy(U)})
    return {'N': N, 'shells': nsh, 'T': T, 'rows': rows}

if __name__ == '__main__':
    t0 = time.time()
    if sys.argv[1] == 'coeffs':
        nsh = int(sys.argv[2]); c = coeffs(nsh)
        json.dump({'nshell': nsh, 'coeffs': c, 'counts': [len(shell(n)) for n in range(nsh)], 'secs': time.time() - t0}, open(sys.argv[3], 'w'), indent=1)
    else:
        N, T = int(sys.argv[2]), float(sys.argv[3]); r = miller_grid(N, T); r['secs'] = time.time() - t0
        json.dump(r, open(sys.argv[4], 'w'), indent=1)
    print('done', time.time() - t0)
