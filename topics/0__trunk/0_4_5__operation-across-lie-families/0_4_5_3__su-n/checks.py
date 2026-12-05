"""The law on SU(n), n = 2..9: is the Cayley lift's miss a function of the Casimirs? numpy, seed 453, k = 0.7.
The law's lift of A = iH (H Hermitian, traceless) is C = (I + kA)(I - kA)^-1 (0.4.5: the slope of A o_k undo(-A)).
Writes results.json for figures.py."""
import json
import numpy as np

rng = np.random.default_rng(453)
K = 0.7
out, fails = {}, 0


def say(ok, msg, detail=""):
    global fails
    fails += not ok
    print(f"{'PASS' if ok else 'FAIL'}  {msg}" + (f"  ({detail})" if detail else ""))


def herm(n, eig=None):
    if eig is None:
        X = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        H = (X + X.conj().T) / 2
        return H - np.trace(H) / n * np.eye(n)
    U, _ = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
    return U @ np.diag(eig) @ U.conj().T


def cayley(H, k):
    n = len(H); A = 1j * H
    return (np.eye(n) + k * A) @ np.linalg.inv(np.eye(n) - k * A)


def phase(H, k):
    return float(np.angle(np.linalg.det(cayley(H, k))))


def casimirs(H):
    """power sums p_m = tr H^m, m = 1..n: the Casimirs in the defining representation"""
    n = len(H)
    return [float(np.real(np.trace(np.linalg.matrix_power(H, m)))) for m in range(1, n + 1)]


def elementary(p):
    """Newton's identities: e_m from the power sums (e_0 = 1)"""
    e = [1.0]
    for m in range(1, len(p) + 1):
        e.append(sum((-1) ** (i - 1) * e[m - i] * p[i - 1] for i in range(1, m + 1)) / m)
    return e


def phase_from_casimirs(p, k):
    """det(I + ikH) = sum_m (ik)^m e_m = Q; det C = Q / conj(Q), so the phase is 2 arg Q"""
    e = elementary(p)
    Q = sum((1j * k) ** m * e[m] for m in range(len(e)))
    return float(np.angle(Q / np.conj(Q))), Q


# 1. the exact formula, from the Casimirs alone, for every n
worst = 0
for n in range(2, 10):
    for _ in range(20):
        H = herm(n)
        worst = max(worst, abs(np.angle(np.exp(1j * (phase(H, K) - phase_from_casimirs(casimirs(H), K)[0])))))
say(worst < 1e-9, "n = 2..9: the lift's phase is 2 arg sum_m (ik)^m e_m, a function of the Casimirs tr H^m alone", f"worst {worst:.1e}")

# 2. conjugation doesn't move it (it is a class function)
H = herm(5); U, _ = np.linalg.qr(rng.normal(size=(5, 5)) + 1j * rng.normal(size=(5, 5)))
say(abs(phase(H, K) - phase(U @ H @ U.conj().T, K)) < 1e-10, "the phase is the same on a whole conjugacy class (SU(5) example)")

# 3. only the odd Casimirs can make it miss: numerator is k^3 e3 - k^5 e5 + k^7 e7 - ...
ok = True
for n in range(3, 10):
    H = herm(n); e = elementary(casimirs(H))
    im = sum((-1) ** ((m - 1) // 2) * K ** m * e[m] for m in range(3, n + 1, 2))
    re = sum((-1) ** (m // 2) * K ** m * e[m] for m in range(0, n + 1, 2))
    ok &= abs(np.angle(complex(re, im) / complex(re, -im)) - phase(H, K)) < 1e-9
say(ok, "n = 3..9: phase = 2 atan2(-k^3 e3 + k^5 e5 - ..., 1 - k^2 e2 + k^4 e4 - ...): even Casimirs only rescale, odd ones push off SU(n)")

# 4. SU(2) has no odd Casimir: never a miss
say(max(abs(phase(herm(2), k)) for k in (0.3, 0.7, 2.0, 9.0)) < 1e-12, "SU(2): e3 doesn't exist, so the lift always lands in SU(2)")

# 5. symmetric spectrum (H conjugate to -H) => lands in SU(n) for every k
ok = True
for n in range(2, 10):
    a = rng.normal(size=n // 2); eig = np.concatenate([a, -a, [0.0] * (n % 2)])
    H = herm(n, eig)
    ok &= max(abs(phase(H, k)) for k in (0.1, 0.7, 3.0)) < 1e-9
say(ok, "n = 2..9: when H's eigenvalues come in +- pairs, every odd e_m is 0 and the lift stays in SU(n) for every k")

# 6. ... and those H are exactly the so(n) and sp(n/2) directions
ok = True
for n in range(3, 10):
    X = rng.normal(size=(n, n)); S = 1j * (X - X.T) / 2       # i * real antisymmetric = Hermitian, in so(n)
    ok &= max(abs(phase(S, k)) for k in (0.7, 3.0)) < 1e-9
for m in (2, 3, 4):
    n = 2 * m; J = np.block([[np.zeros((m, m)), np.eye(m)], [-np.eye(m), np.zeros((m, m))]])
    X = herm(n); Hs = (X - J.T @ X.conj() @ J) / 2           # the sp(m) part: J Hs J^-1 = -conj(Hs)
    ok &= abs(phase(Hs, K)) < 1e-9 and np.allclose(np.sort(np.linalg.eigvalsh(Hs)), -np.sort(np.linalg.eigvalsh(Hs))[::-1])
say(ok, "the directions of so(n) inside su(n), and of sp(n/2) inside su(n), all have +- spectra and all stay in SU(n)")

# 7. and only those: a single odd e_m left over is enough to miss
ok = True
for n in range(3, 10):
    a = rng.normal(size=n // 2); eig = np.concatenate([a, -a, [0.0] * (n % 2)])
    eig = eig + 0.05 * (rng.normal(size=n)); eig -= eig.mean()
    ok &= abs(phase(herm(n, eig), K)) > 1e-6
say(ok, "n = 3..9: nudge the +- pairs off symmetry and the lift leaves SU(n)")

# 8. onset: generic miss starts at k^3; with e3 = 0 but e5 != 0 (SU(5)), at k^5; with e3 = e5 = 0, e7 != 0 (SU(7)), at k^7
def slope(H):
    ks = np.array([1e-2, 2e-2])
    return float(np.diff(np.log([abs(phase(H, k)) for k in ks]))[0] / np.log(2))
gen = slope(herm(6))
# odd polynomial with real roots, shifted by a constant: real roots, every odd e_m = 0 except the last
def shifted(roots, c):
    r = np.roots(np.poly(roots) - np.r_[np.zeros(len(roots)), c])
    assert np.abs(r.imag).max() < 1e-9
    return r.real
H5 = herm(5, shifted([0, 1, -1, 2, -2], 0.5))
H7 = herm(7, shifted([0, 1, -1, 2, -2, 3, -3], 0.5))
e5, e7 = elementary(casimirs(H5)), elementary(casimirs(H7))
ok8 = abs(gen - 3) < 0.05 and abs(e5[3]) < 1e-9 and abs(slope(H5) - 5) < 0.05 and abs(e7[3]) < 1e-9 and abs(e7[5]) < 1e-9 and abs(slope(H7) - 7) < 0.05
say(ok8, "onset of the miss: k^3 generically, k^5 when the cubic Casimir is 0 (SU(5)), k^7 when cubic and quintic are 0 (SU(7))",
    f"slopes {gen:.2f}, {slope(H5):.2f}, {slope(H7):.2f}")

# 9. SU(3) agrees with 0.4.5.1's formula
H = herm(3)
f3 = -2 * np.arctan(K ** 3 * np.real(np.linalg.det(H)) / (1 + K ** 2 * np.real(np.trace(H @ H)) / 2))
say(abs(f3 - phase(H, K)) < 1e-10, "SU(3): reduces to 0.4.5.1's -2 atan(k^3 det H / (1 + k^2 tr H^2 / 2))")

# 10. the weights' view: phase = sum_j 2 atan(k h_j), which doesn't add to 0 although sum h_j = 0
H = herm(5); h = np.linalg.eigvalsh(H)
say(abs(np.angle(np.exp(1j * (2 * np.arctan(K * h).sum() - phase(H, K))))) < 1e-10, "phase = sum over weights of 2 atan(k h_j); the h_j add to 0, their arctans don't")

# 11. and every +- spectrum direction is a rotation direction in disguise: a change of basis takes it into so(n)
ok = True
for n in range(3, 10):
    a = rng.normal(size=n // 2); eig = np.concatenate([a, -a, [0.0] * (n % 2)])
    V, _ = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
    H = V @ np.diag(eig) @ V.conj().T
    B = np.zeros((n, n), dtype=complex)
    # build W column by column: eigenvector for +a_j and -a_j inside the block (2j, 2j+1)
    W = np.zeros((n, n), dtype=complex)
    for j, x in enumerate(a):
        W[2 * j, j], W[2 * j + 1, j] = 1 / np.sqrt(2), 1j / np.sqrt(2)
        W[2 * j, j + n // 2], W[2 * j + 1, j + n // 2] = 1 / np.sqrt(2), -1j / np.sqrt(2)
        B[2 * j, 2 * j + 1], B[2 * j + 1, 2 * j] = -1j * x, 1j * x
    if n % 2: W[n - 1, n - 1] = 1
    U = W @ V.conj().T
    R = U @ H @ U.conj().T                          # should be B = i * (real antisymmetric)
    ok &= np.allclose(R, B, atol=1e-9) and np.allclose((R / 1j).imag, 0, atol=1e-9) and np.allclose(R / 1j, -(R / 1j).T, atol=1e-9)
say(ok, "n = 3..9: every direction with a +- spectrum is turned into a rotation direction of so(n) by a change of basis")

# data for the pictures
ks = np.logspace(-2, 0.5, 60)
H6 = herm(6)
out["onset"] = {"k": ks.tolist(), "generic SU(6)": [abs(phase(H6, k)) for k in ks],
                "SU(5), cubic = 0": [abs(phase(H5, k)) for k in ks], "SU(7), cubic = quintic = 0": [abs(phase(H7, k)) for k in ks]}
sym = []
for n in range(3, 10):
    a = np.linspace(0.5, 1.5, n // 2); base = np.concatenate([a, -a, [0.0] * (n % 2)])
    d = rng.normal(size=n); d -= d.mean(); d /= np.linalg.norm(d)
    eps = np.linspace(0, 0.3, 31)
    sym.append({"n": n, "eps": eps.tolist(), "miss": [abs(phase(herm(n, base + t * d), K)) for t in eps]})
out["nudge"] = sym
json.dump(out, open("results.json", "w"))
print(f"{11 - fails} of 11 pass")
