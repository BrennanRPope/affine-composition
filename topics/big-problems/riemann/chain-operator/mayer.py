"""The chain's own step as an operator: Mayer's transfer operator for the Gauss map
(the Farey/Stern-Brocot step folded into continued fractions).
L_s f(z) = sum_{n>=1} (z+n)^(-2s) f(1/(z+n)), on Taylor coefficients at z = 1.
Matrix: M[k,l] = (-1)^k/k! * sum_m C(l,m)(-1)^(l-m) (2s+m)_k * zeta(2s+m+k, 2)."""
import mpmath as mp

def matrix(s, N):
    Z = [mp.zeta(2*s + j, 2) for j in range(2*N)]
    M = mp.matrix(N, N)
    for k in range(N):
        fk = (-1)**k / mp.factorial(k)
        for l in range(N):
            acc = 0
            for m in range(l + 1):
                acc += mp.binomial(l, m) * (-1)**(l - m) * mp.rf(2*s + m, k) * Z[m + k]
            M[k, l] = fk * acc
    return M

def dets(s, N=30):
    M = matrix(s, N); I = mp.eye(N)
    return mp.det(I - M), mp.det(I + M)

if __name__ == "__main__":
    mp.mp.dps = 40
    for N in (20, 30):
        print("N", N, "det(1-L_1) at s=1 (should be 0):", mp.nstr(dets(mp.mpf(1), N)[0], 5))
    r1 = mp.mpf("9.53369526135355755434423523592877")   # first Maass cusp form (odd)
    t1 = mp.im(mp.zetazero(1))
    for N in (20, 30, 40):
        a = dets(mp.mpc(0.5, r1), N); b = dets(mp.mpc(0.25, t1/2), N); c = dets(mp.mpc(0.25, t1/2 + 0.7), N)
        print(N, "Maass s=1/2+i r1:", [mp.nstr(abs(x), 4) for x in a],
              " rho1/2:", [mp.nstr(abs(x), 4) for x in b], " control:", [mp.nstr(abs(x), 4) for x in c])
