"""DRAFT. Axisymmetric Euler in a cylinder with a wall (Luo-Hou setup), in Hou-Li variables.

    u1 = u_theta / r,  w1 = omega_theta / r,  psi1 = psi_theta / r
    u1_t + ur u1_r + uz u1_z = 2 u1 psi1_z
    w1_t + ur w1_r + uz w1_z = (u1^2)_z
    -(d_rr + (3/r) d_r + d_zz) psi1 = w1,   psi1 = 0 on the wall r = 1
    ur = -r psi1_z,   uz = 2 psi1 + r psi1_r

Domain: 0 <= r <= 1 (wall at r = 1), z periodic with period L = 1/6.
Start (Luo and Hou 2014): u1 = 100 exp(-30 (1 - r^2)^4) sin(2 pi z / L), w1 = 0.  Their blow-up time estimate: 0.0035056.

Numerics: Chebyshev in r (even functions, so only r > 0 is stored and the axis is not a grid point), Fourier in z,
RK4, Hou-Li 36th-order filter in both directions.  float64.

    python3 wall.py M Nz T out.json        (M = Chebyshev points in 0 < r <= 1, Nz = Fourier points in z)

Writes rows of diagnostics: t, max |vorticity|, max |circulation r^2 u1| (conserved by Euler: its max must stay at 100),
analyticity-strip widths in z (delta_z, from the Fourier spectrum) and in r (beta_r, from the Chebyshev coefficients),
and where the vorticity peaks.
"""
import sys, json, time, numpy as np

L = 1/6


def cheb(N):
    x = np.cos(np.pi*np.arange(N + 1)/N)
    c = np.ones(N + 1); c[0] = c[-1] = 2; c *= (-1)**np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    D = np.outer(c, 1/c)/(X - X.T + np.eye(N + 1))
    D -= np.diag(D.sum(1))
    return x, D


class Wall:
    def __init__(s, M, Nz, theta=1.0, Lz=L):
        N = 2*M - 1; x, D = cheb(N); mir = N - np.arange(M)
        s.L = Lz
        s.M, s.Nz, s.N, s.theta = M, Nz, N, theta
        s.r = x[:M]
        D2 = D @ D
        s.De = D[:M, :M] + D[:M, mir]; s.D2e = D2[:M, :M] + D2[:M, mir]
        th = np.pi*np.arange(M)/N
        s.Tm = np.cos(np.outer(th, 2*np.arange(M)))           # values = Tm @ (coefficients of T_0, T_2, ..., T_{2M-2})
        s.Ti = np.linalg.inv(s.Tm)
        sig_r = np.exp(-36*(2*np.arange(M)/N)**36)
        s.Fr = s.Tm @ np.diag(sig_r) @ s.Ti
        s.z = Lz*np.arange(Nz)/Nz
        m = np.arange(Nz//2 + 1); s.k = 2*np.pi/Lz*m
        s.sig_z = np.exp(-36*(m/(Nz//2))**36)
        A = -(s.D2e + np.diag(3/s.r) @ s.De)
        Ainv = np.empty((len(m), M, M))
        for i, kk in enumerate(s.k):
            B = A + kk**2*np.eye(M); B[0] = 0; B[0, 0] = 1
            Ainv[i] = np.linalg.inv(B)
        s.Ainv = Ainv
        s.R = s.r[:, None]

    def dz(s, f):
        return np.fft.irfft(1j*s.k*np.fft.rfft(f, axis=1), s.Nz, axis=1)

    def psi(s, w):
        wh = np.fft.rfft(w, axis=1); wh[0] = 0
        ph = np.einsum('kij,jk->ik', s.Ainv, wh)
        return np.fft.irfft(ph, s.Nz, axis=1)

    def vel(s, w):
        p = s.psi(w); pz = s.dz(p)
        return -s.R*pz, 2*p + s.R*(s.De @ p), pz

    def rhs(s, u, w):
        ur, uz, pz = s.vel(w)
        du = -(ur*(s.De @ u) + uz*s.dz(u)) + 2*u*pz
        dw = -(ur*(s.De @ w) + uz*s.dz(w)) + s.dz(u*u)
        return du, dw

    def filt(s, f):
        fh = np.fft.rfft(s.Fr @ f, axis=1)*s.sig_z
        return np.fft.irfft(fh, s.Nz, axis=1)

    def step(s, u, w, dt):
        k1 = s.rhs(u, w)
        k2 = s.rhs(u + dt/2*k1[0], w + dt/2*k1[1])
        k3 = s.rhs(u + dt/2*k2[0], w + dt/2*k2[1])
        k4 = s.rhs(u + dt*k3[0], w + dt*k3[1])
        u = u + dt/6*(k1[0] + 2*k2[0] + 2*k3[0] + k4[0])
        w = w + dt/6*(k1[1] + 2*k2[1] + 2*k3[1] + k4[1])
        return s.filt(u), s.filt(w)

    def vort(s, u, w):
        """|omega| from the three components: omega_r = -r u1_z, omega_theta = r w1, omega_z = 2 u1 + r u1_r."""
        orr = -s.R*s.dz(u); ot = s.R*w; oz = 2*u + s.R*(s.De @ u)
        return np.sqrt(orr**2 + ot**2 + oz**2)

    def strip(s, u, w):
        """Analyticity-strip widths: delta_z from |f_hat(m)| ~ k^-n e^(-delta k); beta_r from |a_2n| ~ e^(-beta 2n).
        By symmetry u1 has only odd z-harmonics and w1 only even ones, so the z-spectrum is the larger of the two,
        each scaled by its own top. Fit over the band below 2/3 of the cutoff. If the spectrum reaches round-off
        (1e-12 of its top) inside that band, the field is resolved to round-off and the width is reported as inf."""
        out = {}
        def fit(A, kk):
            low = np.nonzero(A < getattr(s, 'floor', 1e-12)*A.max())[0]
            if len(low):
                return np.inf, int(low[0])
            X = np.c_[np.ones(len(A)), -np.log(kk), -kk]
            return float(np.linalg.lstsq(X, np.log(A), rcond=None)[0][2]), len(A)
        def nz(F): return F/(F.max() + 1e-300)
        Au = np.abs(np.fft.rfft(u, axis=1)).max(0); Aw = np.abs(np.fft.rfft(w, axis=1)).max(0)
        A = np.maximum(nz(Au), nz(Aw))[1:s.Nz//3]
        out['delta_z'], out['nfit_z'] = fit(A, s.k[1:s.Nz//3])
        au = np.abs(s.Ti @ u).max(1); aw = np.abs(s.Ti @ w).max(1)
        a = np.maximum(nz(au), nz(aw))[1:2*s.M//3]
        out['beta_r'], out['nfit_r'] = fit(a, 2.0*np.arange(1, 2*s.M//3))
        return out


def run(M, Nz, T, out, theta=1.0, every=None):
    s = Wall(M, Nz, theta)
    u = 100*np.exp(-30*(1 - s.R**2)**4)*np.sin(2*np.pi*s.z[None, :]/L)
    w = np.zeros_like(u)
    kz = s.k[Nz//3]; nr = 2*(2*M//3)
    dr = np.abs(np.diff(np.r_[s.r, -s.r[-1]]))[:, None]      # spacing to the next point inward (last: across the axis)
    dz = L/Nz
    t, rows, t0, nstep = 0.0, [], time.time(), 0
    every = every or T/400
    tnext = 0.0; stop = ''
    while t < T:
        ur, uz, pz = s.vel(w)
        om = s.vort(u, w)
        dt = 0.4*min(dz/(np.abs(uz).max() + 1e-300), (dr/(np.abs(ur) + 1e-300)).min(), 0.5/om.max())
        dt = min(dt, T - t)
        if t >= tnext - 1e-15 or nstep % 50 == 0:
            i = np.unravel_index(om.argmax(), om.shape)
            row = dict(t=t, dt=dt, wmax=float(om.max()), r_peak=float(s.r[i[0]]), z_peak=float(s.z[i[1]]),
                       gam=float(np.abs(s.R**2*u).max()), u1max=float(np.abs(u).max()))
            st = s.strip(u, w); row.update(st)
            row['zk'] = row['delta_z']*kz; row['rk'] = row['beta_r']*nr
            rows.append(row)
            if t >= tnext - 1e-15:
                print(f"t={t:.6f} wmax={row['wmax']:.4g} gam={row['gam']:.4f} dz*k={row['zk']:.2f} br*n={row['rk']:.2f} dt={dt:.2e} {time.time()-t0:.0f}s", flush=True)
                tnext += every
            if not np.isfinite(row['wmax']):
                stop = 'diverged'; break
            if t > 0.3*T and min(row['zk'], row['rk']) < 1:
                stop = 'unresolved (strip width below one grid spacing)'; break
        u, w = s.step(u, w, dt); t += dt; nstep += 1
    json.dump(dict(M=M, Nz=Nz, T=T, theta=theta, t_end=t, stop=stop, steps=nstep, secs=time.time() - t0, rows=rows),
              open(out, 'w'), default=float)
    print('done', M, Nz, theta, 't_end', round(t, 7), stop, f'{time.time()-t0:.0f}s', flush=True)
    return s, u, w


if __name__ == '__main__':
    M, Nz, T, out = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
    run(M, Nz, T, out)
