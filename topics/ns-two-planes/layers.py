"""DRAFT (round 9). Two parallel planes (layers) in the periodic box, talking to each other through the k dial on composition.
Each layer carries the 2D cell flow u2 = (sin x cos y, -cos x sin y, 0), which is steady on its own as a 2D flow, times a
Gaussian in z of width SIG; the layers sit at z = pi -+ GAP/2. SIGN = +1: the same flow in both; SIGN = -1: the mirror-image
(counter-turning) flow, which is the same cells shifted by pi in x.
Composition with the dial (as in section 4, a o_k b = a + b + k ab applied to flows):
    N(u1 + u2) = N(u1) + N(u2) + C,   C = N(u1 + u2) - N(u1) - N(u2)   (the cross term: how the layers talk)
    du1/dt = N(u1) + (k/2) C,   du2/dt = N(u2) + (k/2) C,   N(u) = -P[(u.grad)u] (Euler, nu = 0)
so the total u = u1 + u2 obeys du/dt = N(u1) + N(u2) + k C.  k = 1: exactly Euler for the total (run as one field);
k = 0: each layer evolves as if the other were not there.
Every start is scaled to top speed 1 (NORM=0 turns that off). gap = 0 with sign -1 runs the exact zero-gap limit of mirror planes.
Round 9c: DIM < 3 keeps only part of the out-of-plane modes (a flow between a plane, DIM 2, and a volume, DIM 3).
Round 9b: every row also records the twist (largest turning rate of the spin direction where spin is at least half its peak:
between neighbouring horizontal planes, twist_z, and in all directions, twist); SNAPS=t1,t2,... saves frames to SNAPDIR.
usage: [WORKERS=4] [DIAG=0.05] python3 layers.py N gap sign k T out.json  (gap < 0: one layer only)"""
import sys, os, json, time, numpy as np, scipy.fft as sf
W = int(os.environ.get('WORKERS', 4)); DIAG = float(os.environ.get('DIAG', 0.05)); SIG = float(os.environ.get('SIG', 0.3))
SNAPS = sorted(float(x) for x in os.environ['SNAPS'].split(',')) if os.environ.get('SNAPS') else []; SNAPDIR = os.environ.get('SNAPDIR', '.')
N, gap, sgn, kd, T, out = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
f4, c8 = np.float32, np.complex64; Nh = N//2 + 1
k1 = np.fft.fftfreq(N, 1/N).astype(f4); kzv = np.fft.rfftfreq(N, 1/N).astype(f4)
kx, ky, kz = k1[:, None, None], k1[None, :, None], kzv[None, None, :]
K2 = kx**2 + ky**2 + kz**2; iK2 = np.where(K2 == 0, 0, 1/np.where(K2 == 0, 1, K2)).astype(f4)
dea = ((np.abs(kx) < N/3) & (np.abs(ky) < N/3) & (np.abs(kz) < N/3)).astype(f4)
wz = np.where(kzv == 0, 1.0, 2.0).astype(f4); wz[-1] = 1.0
DIM, K0 = float(os.environ.get('DIM', 3)), float(os.environ.get('K0', 4))     # round 9c: plane -> volume dial (Fourier decimation, Frisch et al. 2012)
if DIM < 3:   # keep every in-plane mode (kz = 0) and every mode with |k| <= K0; keep any other mode with chance (|k|/K0)^(DIM-3), fixed for all time,
    kk3 = np.sqrt(K2.astype(np.float64)); hsh = np.sin(kx*12.9898 + ky*78.233 + kz*37.719)*43758.5453; hsh = hsh - np.floor(hsh)   # same draw for each k on every grid
    keep = (kz == 0) | (kk3 <= K0) | (hsh < (np.maximum(kk3, K0)/K0)**(DIM - 3)); dea = (dea*keep).astype(f4)   # shell counts grow like k^(DIM-1)
fwd = lambda a: sf.rfftn(a, axes=(-3, -2, -1), workers=W).astype(c8)
inv = lambda a: sf.irfftn(a, s=(N, N, N), axes=(-3, -2, -1), workers=W).astype(f4)
def proj(a): d = (kx*a[0] + ky*a[1] + kz*a[2])*iK2; return np.stack([a[0] - kx*d, a[1] - ky*d, a[2] - kz*d])
def curl(a): return np.stack([1j*(ky*a[2] - kz*a[1]), 1j*(kz*a[0] - kx*a[2]), 1j*(kx*a[1] - ky*a[0])]).astype(c8)
def Nl(ah):                                                    # -P[(u.grad)u] = P[u x w], dealiased
    u, w = inv(ah), inv(curl(ah))
    c = np.stack([u[1]*w[2] - u[2]*w[1], u[2]*w[0] - u[0]*w[2], u[0]*w[1] - u[1]*w[0]])
    return (proj(fwd(c))*dea).astype(c8), float(np.abs(u).max())
def ms(ah): return float((wz*np.abs(ah)**2).sum(dtype=np.float64)/N**6)

x = (np.arange(N)*2*np.pi/N).astype(f4); X, Y, Z = x[:, None, None], x[None, :, None], x[None, None, :]
def layer(c, s, deriv=False):
    zc = np.angle(np.exp(1j*(Z - c))); f = s*np.exp(-zc**2/SIG**2).astype(f4)
    if deriv: f = (2*zc/SIG**2*f).astype(f4)                     # gap -> 0 limit of mirror planes: d/dz of one layer, up to sign (a sign flip is a shift by pi in x)
    a = np.sin(X)*np.cos(Y)*f; b = -np.cos(X)*np.sin(Y)*f
    return (proj(fwd(np.stack([a, b, np.zeros_like(a)])))*dea).astype(c8)
if gap == 0 and sgn < 0: U = [layer(np.pi, 1.0, deriv=True)]     # the limit itself (one field; only k = 1 makes sense)
else: U = [layer(np.pi - gap/2, 1.0)] + ([layer(np.pi + gap/2, sgn)] if gap >= 0 else [])
if os.environ.get('NORM', '1') == '1':                              # same top speed (1, that of one layer) for every start, so gaps compare fairly
    sc = 1/float(np.abs(inv(sum(U))).max()); U = [(a*sc).astype(c8) for a in U]
one = ((kd == 1.0 and not os.environ.get('TWO')) or len(U) == 1)          # TWO=1: keep two fields at k = 1 (a check)
if one: U = [sum(U)]

kk = np.arange(1, N//2); shell = np.rint(np.sqrt(K2)).astype(np.int32).ravel()
def diag(t):
    uh = sum(U); wv = inv(curl(uh)); u = inv(uh)
    wmag = np.sqrt((wv.astype(np.float64)**2).sum(0)); wmax = float(wmag.max())
    wzmax = float(np.abs(wv[2]).max()); whmax = float(np.sqrt(wv[0].astype(np.float64)**2 + wv[1]**2).max()); uzmax = float(np.abs(u[2]).max())
    E = np.bincount(shell, weights=(0.5*wz*(np.abs(uh)**2).sum(0)).ravel().astype(np.float64), minlength=N)[:N//2]/N**6
    km = int(N/3) - 1; sel = (kk >= 3) & (kk <= km) & (E[kk] > 1e-10*E.max()); kf, Ef = kk[sel], E[kk][sel]
    if len(kf) > 4:
        cf = np.linalg.lstsq(np.vstack([np.ones_like(kf, float), -np.log(kf), -2*kf]).T, np.log(Ef), rcond=None)[0]; delta, n = float(cf[2]), float(cf[1])
    else: delta, n = float('nan'), float('nan')
    am = wmag >= 0.5*wmax; xi = wv/np.maximum(wmag, 1e-30); hz = 2*np.pi/N    # twist: how fast the spin direction turns, where spin is strong
    dxi = [(np.roll(xi, -1, axis=a) - np.roll(xi, 1, axis=a))/(2*hz) for a in (1, 2, 3)]
    twz = float(np.sqrt((dxi[2]**2).sum(0))[am].max()); tw = float(np.sqrt(sum((d**2).sum(0) for d in dxi))[am].max()); del dxi, xi
    if SNAPS and t >= SNAPS[0] - 1e-9:                                   # frames for the plane-by-plane video
        np.savez_compressed(os.path.join(SNAPDIR, f'snap_n{N}_g{gap:g}_s{sgn:g}_t{SNAPS.pop(0):g}.npz'), w=wmag.astype(np.float16), wz=wv[2].astype(np.float16), uz=u[2].astype(np.float16), t=t)
    return dict(t=t, twist_z=twz, twist=tw, E=0.5*ms(uh), Ei=[0.5*ms(a) for a in U], Z=sum(ms((1j*q)*uh) for q in (kx, ky, kz)), wmax=wmax, wzmax=wzmax, whmax=whmax,
                uzmax=uzmax, delta=delta, n=n, nfit=int(len(kf)))

def rhs(V):
    if len(V) == 1: n0, um = Nl(V[0]); return [n0], um
    n1, _ = Nl(V[0]); n2, _ = Nl(V[1])
    if kd == 0: nt, um = None, float(np.abs(inv(V[0] + V[1])).max())
    else: nt, um = Nl(V[0] + V[1])
    if nt is None: return [n1, n2], um
    C = nt - n1 - n2; return [n1 + 0.5*kd*C, n2 + 0.5*kd*C], um

rows = [diag(0.0)]; t = 0.0; t0 = time.time(); nxt = DIAG; stop = ''; kmax = N/3
while t < T - 1e-12:
    a1, um = rhs(U); dt = min(0.5*(2*np.pi/N)/max(um, 1e-9), 0.25/max(rows[-1]['wmax'], 1e-9), T - t)
    a2, _ = rhs([u + (dt/2)*a for u, a in zip(U, a1)]); a3, _ = rhs([u + (dt/2)*a for u, a in zip(U, a2)]); a4, _ = rhs([u + dt*a for u, a in zip(U, a3)])
    U = [u + (dt/6)*(p + 2*q + 2*r + s) for u, p, q, r, s in zip(U, a1, a2, a3, a4)]; t += dt
    if t >= nxt - 1e-9:
        rows.append(diag(t)); nxt = t + DIAG; r = rows[-1]
        if len(rows) % 10 == 0: print(f"t={t:.2f} E={r['E']:.5f} wmax={r['wmax']:.2f} uz={r['uzmax']:.3f} delta*kmax={r['delta']*kmax:.2f} {time.time()-t0:.0f}s", flush=True)
        if not np.isfinite(r['E']) or r['E'] > 10*rows[0]['E']: stop = 'diverged'; break
        if r['nfit'] >= 0.5*(kmax - 3) and r['delta']*kmax < 1: stop = 'unresolved (delta*kmax < 1)'; break
json.dump(dict(dim=DIM, k0=K0, kept=float(dea.sum()/((np.abs(kx) < N/3) & (np.abs(ky) < N/3) & (np.abs(kz) < N/3)).sum()), scale=sc if os.environ.get('NORM', '1') == '1' else 1.0, N=N, gap=gap, sign=sgn, k=kd, sig=SIG, T=T, stop=stop, t_end=t, rows=rows, secs=time.time() - t0), open(out, 'w'))
print('done', N, gap, sgn, kd, 't_end', round(t, 3), stop, f'{time.time()-t0:.0f}s')
