"""DRAFT. Round 7: axisymmetric Navier-Stokes in the Luo-Hou cylinder, with viscosity and a wall whose stickiness is a setting.

Same Hou-Li variables as wall.py (u1 = u_theta/r, w1 = omega_theta/r, psi1 = psi_theta/r), now with viscosity nu:
    u1_t + ur u1_r + uz u1_z = 2 u1 psi1_z + nu (d_rr + (3/r) d_r + d_zz) u1
    w1_t + ur w1_r + uz w1_z = (u1^2)_z  + nu (d_rr + (3/r) d_r + d_zz) w1
    -(d_rr + (3/r) d_r + d_zz) psi1 = w1
(the viscous term for u_theta = r u1 is nu (Laplacian - 1/r^2) u_theta = r nu (d_rr + (3/r) d_r + d_zz) u1, and the same for omega_theta).

The wall r = 1. No flow through it: psi1 = 0. Stickiness: the Navier slip condition, tangential velocity = slip length x wall shear,
with slip length ell (a setting, not a dial). ell = 0 is a sticky (no-slip) wall, ell = inf a perfectly slippery one.
    swirl:  u_theta = -ell r d_r(u_theta / r)          ->  u1 + ell u1_r = 0
    axial:  u_z     = -ell d_r u_z                      ->  psi1_r = ell w1   (using w1 = -psi1_rr - 3 psi1_r at the wall)
So ell = 0 gives u1 = 0 and psi1_r = 0 (Hou's no-slip conditions); ell = inf gives u1_r = 0 and w1 = 0.

Start: the Luo-Hou swirl, brought to the wall condition inside a thin layer of width eps so the start obeys it:
    u1 = 100 exp(-30 (1 - r^2)^4) sin(2 pi z / L) * (1 - a exp(-(1 - r^2) / (2 eps))),  a = eps / (eps + ell)
(a = 1 for the sticky wall, a = 0 for the slippery wall, which is exactly the Luo-Hou start).

Numerics: as wall.py (even Chebyshev in r, Fourier in z, Hou-Li filter in z only), with the viscous terms implicit:
the ARS(2,2,2) IMEX Runge-Kutta scheme (Ascher, Ruuth and Spiteri 1997), second order, both implicit stages with the
same matrix (I - gamma dt nu A_k) per Fourier mode. The wall vorticity is found by an influence-matrix step
(the classic Kleiser-Schumann method): solve with wall vorticity 0 and with wall vorticity 1, then mix them so that
psi1_r = ell w1 holds exactly. The time step only takes values dt0 / 2^j so the matrices are rebuilt rarely.

    python3 wall_visc.py M Nz nu ell T out.json [eps | hou]     (ell: a number, or inf; eps: start layer width, default 0.02;
                                                     'hou': Hou's 2021 Navier-Stokes candidate start, period 1)
"""
import sys, json, time, numpy as np
from wall import Wall, L

G = 1 - 1/np.sqrt(2)          # ARS(2,2,2)
D_ = 1 - 1/(2*G)


class Visc(Wall):
    def __init__(s, M, Nz, nu, ell, eps=0.02, case='lh'):
        super().__init__(M, Nz, Lz=1.0 if case == 'hou' else L)
        s.nu, s.ell, s.eps, s.case = nu, ell, eps, case
        if case == 'hou':
            s.floor = 1e-8      # without the radial filter the spectrum flattens near 1e-9 (round-off); treat that as resolved
        s.Fr = np.eye(M)        # no radial filter: it spoils the wall conditions, and the influence step then blows up
                                # (viscosity does the smoothing in r; the z filter stays)
        nk = len(s.k)
        s.A = np.empty((nk, M, M))
        base = s.D2e + np.diag(3/s.r) @ s.De
        for i, kk in enumerate(s.k):
            s.A[i] = base - kk**2*np.eye(M)
        s.d0 = s.De[0]                     # radial derivative at the wall
        s.cache = {}
        s.nonlinear = True

    def mats(s, dt):
        key = round(np.log2(dt), 6)
        if key in s.cache:
            return s.cache[key]
        c = G*dt*s.nu; M = s.M
        I = np.eye(M)
        Bu = I[None] - c*s.A; Bw = Bu.copy()
        rowu = s.d0.copy() if np.isinf(s.ell) else I[0] + s.ell*s.d0
        Bu[:, 0, :] = rowu
        Bw[:, 0, :] = I[0]
        Hu = np.linalg.inv(Bu); Hw = np.linalg.inv(Bw)
        wh = Hw[:, :, 0]                                   # (nk, M): wall vorticity 1, nothing else
        whz = wh.copy(); whz[:, 0] = 0
        ph = np.einsum('kij,kj->ki', s.Ainv, whz)          # its stream function
        gh = ph @ s.d0                                     # its psi1_r at the wall
        out = (Hu, Hw, wh, gh)
        s.cache[key] = out
        return out

    def solve(s, Ru, Rw, dt):
        """Implicit stage: (I - G dt nu A) X = R with the wall conditions."""
        Hu, Hw, wh, gh = s.mats(dt)
        Uh = np.fft.rfft(Ru, axis=1); Uh[0] = 0
        u = np.fft.irfft(np.einsum('kij,jk->ik', Hu, Uh), s.Nz, axis=1)
        Wh = np.fft.rfft(Rw, axis=1); Wh[0] = 0
        wp = np.einsum('kij,jk->ik', Hw, Wh)
        wz = wp.copy(); wz[0] = 0
        pp = np.einsum('kij,jk->ik', s.Ainv, wz)
        gp = s.d0 @ pp
        lam = np.zeros_like(gp) if np.isinf(s.ell) else gp/(s.ell - gh)
        w = np.fft.irfft(wp + wh.T*lam[None, :], s.Nz, axis=1)
        return u, w

    def rhs(s, u, w):
        if not s.nonlinear:
            return np.zeros_like(u), np.zeros_like(w)
        return super().rhs(u, w)

    def step(s, u, w, dt):
        n1 = s.rhs(u, w)
        r2u, r2w = u + dt*G*n1[0], w + dt*G*n1[1]
        u2, w2 = s.solve(r2u, r2w, dt)
        l2u, l2w = (u2 - r2u)/(dt*G), (w2 - r2w)/(dt*G)
        n2 = s.rhs(u2, w2)
        r3u = u + dt*(D_*n1[0] + (1 - D_)*n2[0]) + dt*(1 - G)*l2u
        r3w = w + dt*(D_*n1[1] + (1 - D_)*n2[1]) + dt*(1 - G)*l2w
        u3, w3 = s.solve(r3u, r3w, dt)
        return s.filt(u3), s.filt(w3)

    def bc_res(s, u, w):
        """How well the wall conditions hold: |u1 + ell u1_r| and |psi1_r - ell w1| at r = 1 (slippery: |u1_r|, |w1|)."""
        p = s.psi(w); pr = s.d0 @ p; ur_ = s.d0 @ u
        if np.isinf(s.ell):
            return float(np.abs(ur_).max()), float(np.abs(w[0]).max())
        return float(np.abs(u[0] + s.ell*ur_).max()), float(np.abs(pr - s.ell*w[0]).max())

    def start(s):
        if s.case == 'hou':      # Hou (2021, FoCM 2022) Navier-Stokes candidate: period 1 in z, no-slip wall, action at the axis
            u = 12000*(1 - s.R**2)**18*np.sin(2*np.pi*s.z[None, :])/(1 + 12.5*np.sin(np.pi*s.z[None, :])**2)
            return u, np.zeros_like(u)
        a = 0.0 if np.isinf(s.ell) else s.eps/(s.eps + s.ell)
        g = 1 - a*np.exp(-(1 - s.R**2)/(2*s.eps))
        u = 100*np.exp(-30*(1 - s.R**2)**4)*np.sin(2*np.pi*s.z[None, :]/L)*g
        return u, np.zeros_like(u)


def run(M, Nz, nu, ell, T, out, every=None, eps=0.02, case='lh'):
    s = Visc(M, Nz, nu, ell, eps, case)
    u, w = s.start()
    kz = s.k[Nz//3]; nr = 2*(2*M//3)
    dr = np.abs(np.diff(np.r_[s.r, -s.r[-1]]))[:, None]
    dz = s.L/Nz
    dt0 = 1e-5
    t, rows, t0, nstep = 0.0, [], time.time(), 0
    every = every or T/400
    tnext = 0.0; stop = ''; j = 0
    while t < T - 1e-14:
        ur, uz, pz = s.vel(w)
        om = s.vort(u, w)
        dtc = 0.4*min(dz/(np.abs(uz).max() + 1e-300), (dr/(np.abs(ur) + 1e-300)).min(), 0.5/om.max())
        while dt0/2**j > dtc:
            j += 1
        dt = dt0/2**j
        if t >= tnext - 1e-15 or nstep % 50 == 0:
            i = np.unravel_index(om.argmax(), om.shape)
            row = dict(t=t, dt=dt, wmax=float(om.max()), r_peak=float(s.r[i[0]]), z_peak=float(s.z[i[1]]),
                       gam=float(np.abs(s.R**2*u).max()), u1max=float(np.abs(u).max()),
                       uwall=float(np.abs(u[0]).max()))
            row['bc_u'], row['bc_w'] = s.bc_res(u, w)
            row.update(s.strip(u, w))
            row['zk'] = row['delta_z']*kz; row['rk'] = row['beta_r']*nr
            rows.append(row)
            if t >= tnext - 1e-15:
                print(f"t={t:.6f} wmax={row['wmax']:.4g} gam={row['gam']:.3f} rpk={row['r_peak']:.4f} dz*k={row['zk']:.2f} "
                      f"br*n={row['rk']:.2f} bc={row['bc_u']:.1e},{row['bc_w']:.1e} dt={dt:.1e} {time.time()-t0:.0f}s", flush=True)
                tnext += every
            if not np.isfinite(row['wmax']) or row['wmax'] > 1e7:
                stop = 'diverged'; break
            if dt < 1e-11:
                stop = 'time step below 1e-11'; break
        dt = min(dt, T - t)
        u, w = s.step(u, w, dt); t += dt; nstep += 1
    json.dump(dict(M=M, Nz=Nz, nu=nu, ell=ell, eps=eps, case=case, T=T, t_end=t, stop=stop, steps=nstep, secs=time.time() - t0, rows=rows),
              open(out, 'w'), default=float)
    print('done', M, Nz, nu, ell, 't_end', round(t, 7), stop, f'{time.time()-t0:.0f}s', flush=True)
    return s, u, w


if __name__ == '__main__':
    M, Nz, nu, ell, T, out = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
    a7 = sys.argv[7] if len(sys.argv) > 7 else '0.02'
    if a7 == 'hou':
        run(M, Nz, nu, ell, T, out, case='hou')
    else:
        run(M, Nz, nu, ell, T, out, eps=float(a7))
