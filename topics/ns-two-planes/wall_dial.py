"""DRAFT. The push-back dial in the Luo-Hou wall setup: axisymmetric Euler in velocity form,

    u_t = -N + grad(phi_wall) + theta * grad(phi_int),   N = (u . grad) u in cylindrical form,
    phi_wall: harmonic, phi_r = N_r on the wall;   phi_int: lap = div N (less the wall's share), zero flux at the wall,

so that at theta = 1 the gradient part of N is removed exactly (real, incompressible flow, the same as wall.py), and at
theta = 0 nothing in the fluid pushes back (pressureless dust in a container). The wall stays a wall at every theta,
by the wall's own share of the pressure, which is never dialed: only the interior push-back against squeezing is.
(The flow through the wall is also reset to zero after every stage, which only removes round-off.)

    N_r = ur ur_r + uz ur_z - ut^2 / r
    N_t = ur ut_r + uz ut_z + ur ut / r
    N_z = ur uz_r + uz uz_z

Chebyshev in r (ur, ut odd in r; uz, phi even), Fourier in z, RK4, Hou-Li filter. Same start as wall.py
(ut = 100 r exp(-30 (1 - r^2)^4) sin(2 pi z / L), ur = uz = 0) and the same diagnostics and stop rule.

    python3 wall_dial.py M Nz theta T out.json
"""
import sys, json, time, numpy as np
from wall import cheb, L


class Dial:
    def __init__(s, M, Nz, theta):
        N = 2*M - 1; x, D = cheb(N); mir = N - np.arange(M)
        s.M, s.Nz, s.N, s.theta = M, Nz, N, theta
        s.r = x[:M]; s.R = s.r[:, None]
        D2 = D @ D
        s.De = D[:M, :M] + D[:M, mir]; s.Do = D[:M, :M] - D[:M, mir]      # d/dr of an even / odd function
        D2e = D2[:M, :M] + D2[:M, mir]
        th = np.pi*np.arange(M)/N
        s.Te = np.cos(np.outer(th, 2*np.arange(M))); s.Tei = np.linalg.inv(s.Te)
        s.To = np.cos(np.outer(th, 2*np.arange(M) + 1)); s.Toi = np.linalg.inv(s.To)
        s.Fe = s.Te @ np.diag(np.exp(-36*(2*np.arange(M)/N)**36)) @ s.Tei
        s.Fo = s.To @ np.diag(np.exp(-36*((2*np.arange(M) + 1)/N)**36)) @ s.Toi
        s.z = L*np.arange(Nz)/Nz
        m = np.arange(Nz//2 + 1); s.k = 2*np.pi/L*m
        s.sig_z = np.exp(-36*(m/(Nz//2))**36)
        Lap = D2e + np.diag(1/s.r) @ s.De
        P = np.empty((len(m), M, M))
        for i, kk in enumerate(s.k):
            B = Lap - kk**2*np.eye(M); B[0] = s.De[0]                     # row 0: Neumann condition phi_r(1) = N_r(1)
            P[i] = np.linalg.pinv(B) if i == 0 else np.linalg.inv(B)       # k = 0: phi is fixed up to a constant
        s.P = P

    def dz(s, f):
        return np.fft.irfft(1j*s.k*np.fft.rfft(f, axis=1), s.Nz, axis=1)

    def rhs(s, ur, ut, uz):
        R = s.R
        Nr = ur*(s.Do @ ur) + uz*s.dz(ur) - ut*ut/R
        Nt = ur*(s.Do @ ut) + uz*s.dz(ut) + ur*ut/R
        Nz = ur*(s.De @ uz) + uz*s.dz(uz)
        # Split the pressure into the wall's part (keeps fluid from going through the wall: always on) and the
        # interior part (pushes back on squeezing: scaled by theta).  phi_wall is harmonic with phi_r = N_r on the wall
        # (for the z-average, k = 0, it is N_r(1) r^2 / 2 so the interior problem is solvable); phi_int has zero
        # wall flux.  theta = 1: their sum is the full pressure, exactly as in wall.py.
        div = s.Do @ Nr + Nr/R + s.dz(Nz)
        dh = np.fft.rfft(div, axis=1); nw = np.fft.rfft(Nr[0])
        dh[1:, 0] -= 2*nw[0]; dh[0] = 0
        phi_i = np.fft.irfft(np.einsum('kij,jk->ik', s.P, dh), s.Nz, axis=1)
        wh = np.zeros_like(dh); wh[0] = nw; wh[0, 0] = 0
        pw = np.einsum('kij,jk->ik', s.P, wh); pw[:, 0] = nw[0]*s.r**2/2
        phi_w = np.fft.irfft(pw, s.Nz, axis=1)
        phi = phi_w + s.theta*phi_i
        Nr = Nr - s.De @ phi; Nz = Nz - s.dz(phi)
        return -Nr, -Nt, -Nz

    def wall(s, ur):
        ur = ur.copy(); ur[0] = 0; return ur

    def step(s, U, dt):
        def add(A, B, h): return [a + h*b for a, b in zip(A, B)]
        k1 = s.rhs(*U); U2 = add(U, k1, dt/2); U2[0] = s.wall(U2[0])
        k2 = s.rhs(*U2); U3 = add(U, k2, dt/2); U3[0] = s.wall(U3[0])
        k3 = s.rhs(*U3); U4 = add(U, k3, dt); U4[0] = s.wall(U4[0])
        k4 = s.rhs(*U4)
        V = [u + dt/6*(a + 2*b + 2*c + d) for u, a, b, c, d in zip(U, k1, k2, k3, k4)]
        V[0] = s.wall(V[0])
        f = lambda F, g: np.fft.irfft(np.fft.rfft(F @ g, axis=1)*s.sig_z, s.Nz, axis=1)
        return [f(s.Fo, V[0]), f(s.Fo, V[1]), f(s.Fe, V[2])]

    def vort(s, ur, ut, uz):
        R = s.R
        orr = -s.dz(ut); ot = s.dz(ur) - s.De @ uz; oz = s.Do @ ut + ut/R
        return np.sqrt(orr**2 + ot**2 + oz**2)

    def strip(s, ur, ut, uz):
        """The same strip widths as wall.py, read off the same two fields: u1 = ut / r and w1 = omega_theta / r.
        The cut is 1e-6 here, not 1e-12: in velocity form the pressure solve and the extra derivatives leave a flat
        round-off plateau near 1e-11 (velocity) to 1e-9 (w1) on the 256 grid, which is not part of the flow, so a fit
        is made only once the whole band stands well clear of it."""
        def fit(A, kk):
            low = np.nonzero(A < 1e-6*A.max())[0]
            if len(low):
                return np.inf
            X = np.c_[np.ones(len(A)), -np.log(kk), -kk]
            return float(np.linalg.lstsq(X, np.log(A), rcond=None)[0][2])
        def nz(F): return F/(F.max() + 1e-300)
        u1 = ut/s.R; w1 = (s.dz(ur) - s.De @ uz)/s.R
        A = np.maximum(nz(np.abs(np.fft.rfft(u1, axis=1)).max(0)), nz(np.abs(np.fft.rfft(w1, axis=1)).max(0)))[1:s.Nz//3]
        a = np.maximum(nz(np.abs(s.Tei @ u1).max(1)), nz(np.abs(s.Tei @ w1).max(1)))[1:2*s.M//3]
        return fit(A, s.k[1:s.Nz//3]), fit(a, 2.0*np.arange(1, 2*s.M//3))


def run(M, Nz, theta, T, out):
    s = Dial(M, Nz, theta)
    ut = 100*s.R*np.exp(-30*(1 - s.R**2)**4)*np.sin(2*np.pi*s.z[None, :]/L)
    U = [np.zeros_like(ut), ut, np.zeros_like(ut)]
    kz = s.k[Nz//3]; nr = 2*(2*M//3)
    dr = np.abs(np.diff(np.r_[s.r, -s.r[-1]]))[:, None]; dzz = L/Nz
    t, rows, t0, nstep, tnext, stop = 0.0, [], time.time(), 0, 0.0, ''
    every = T/400
    while t < T:
        om = s.vort(*U)
        dt = 0.4*min(dzz/(np.abs(U[2]).max() + 1e-300), (dr/(np.abs(U[0]) + 1e-300)).min(), 0.5/om.max())
        dt = min(dt, T - t)
        if t >= tnext - 1e-15 or nstep % 50 == 0:
            dz_, br = s.strip(*U)
            i = np.unravel_index(om.argmax(), om.shape)
            ur, ut_, uz = U
            div = s.Do @ ur + ur/s.R + s.dz(uz)
            row = dict(t=t, dt=dt, wmax=float(om.max()), r_peak=float(s.r[i[0]]), z_peak=float(s.z[i[1]]),
                       gam=float(np.abs(s.R*ut_).max()), squeeze=float(np.abs(div).max()), urmax=float(np.abs(ur).max()),
                       delta_z=dz_, beta_r=br, zk=dz_*kz, rk=br*nr)
            rows.append(row)
            if t >= tnext - 1e-15:
                print(f"t={t:.6f} wmax={row['wmax']:.4g} gam={row['gam']:.4f} squeeze={row['squeeze']:.3g} dz*k={row['zk']:.2f} br*n={row['rk']:.2f} dt={dt:.2e} {time.time()-t0:.0f}s", flush=True)
                tnext += every
            if not np.isfinite(row['wmax']):
                stop = 'diverged'; break
            if min(row["zk"], row["rk"]) < 1 and t > 5e-4:      # early fits on a nearly empty spectrum are noise
                stop = 'unresolved (strip width below one grid spacing)'; break
        U = s.step(U, dt); t += dt; nstep += 1
    json.dump(dict(M=M, Nz=Nz, T=T, theta=theta, t_end=t, stop=stop, steps=nstep, secs=time.time() - t0, rows=rows),
              open(out, 'w'), default=float)
    print('done', M, Nz, theta, 't_end', round(t, 7), stop, f'{time.time()-t0:.0f}s', flush=True)


if __name__ == '__main__':
    run(int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), sys.argv[5])
