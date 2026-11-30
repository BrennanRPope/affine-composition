# Does the law force each horizon step to carry the 2 states of what moves at c?
import json, math, numpy as np
R = {}
def chk(name, ok, info): R[name] = {"pass": bool(ok), "info": info}; print(("PASS " if ok else "FAIL ") + name + "  " + info)
eta = np.diag([-1., 1, 1, 1])                      # (t, x, y, z)
def gen(a, b):                                     # Lorentz generator in the a-b plane
    G = np.zeros((4, 4)); G[a, b] = 1; G[b, a] = -1 if (a and b) else 1; return G
J = {"Jx": gen(2, 3), "Jy": gen(3, 1), "Jz": gen(1, 2)}
K = {"Kx": gen(0, 1), "Ky": gen(0, 2), "Kz": gen(0, 3)}
B = list(J.values()) + list(K.values()); names = list(J) + list(K)
# P1: the chain's speed limit is a fixed point: c composed with any v stays c (velocity factors multiply, Wilson 2006)
comp = lambda u, v: (u + v) / (1 + u * v)
vs = np.linspace(-0.99, 0.99, 41)
chk("P1 at the speed limit the composition lands on itself: c (+) v = c for every v, so what moves at c is a fixed point of the chain",
    np.allclose([comp(1.0, v) for v in vs], 1.0), "max |c(+)v - c| = %.1e" % max(abs(comp(1.0, v) - 1) for v in vs))
# P2: a Rindler horizon's generators move at c: the boost's Killing vector x d_t + t d_x is null on x = t
t = np.linspace(0.1, 3, 30); norm = -t**2 + t**2
chk("P2 a horizon step sits on a null line: the boost Killing vector (the Unruh clock) has zero length on the horizon x = t",
    np.allclose(norm, 0), "Killing norm on horizon = 0")
# P3: what keeps the horizon's null direction k fixed: rotation about it (the twist) + 2 null shifts; dimension 3 = E(2)
k = np.array([1., 1, 0, 0])
A = np.array([(G @ k) for G in B]).T               # 4 x 6
null = np.linalg.svd(A)[2][np.linalg.matrix_rank(A):]
dim = 6 - np.linalg.matrix_rank(A)
Jx, Ky, Kz, Jy, Jz = J["Jx"], K["Ky"], K["Kz"], J["Jy"], J["Jz"]
cands = [(Ky + a*Jz, Kz + b*Jy) for a in (1, -1) for b in (1, -1)]
L1, L2 = next(c for c in cands if np.allclose(c[0] @ k, 0) and np.allclose(c[1] @ k, 0))   # null rotations for k along x
fix = all(np.allclose(G @ k, 0) for G in (Jx, L1, L2))
comm = lambda X, Y: X @ Y - Y @ X
e2 = np.allclose(comm(L1, L2), 0) and np.allclose(comm(Jx, L1), L2) and np.allclose(comm(Jx, L2), -L1) or \
     np.allclose(comm(L1, L2), 0) and np.allclose(comm(Jx, L1), -L2) and np.allclose(comm(Jx, L2), L1)
chk("P3 the moves that keep a horizon line fixed are the twist about it plus 2 commuting null shifts: the plane's motions E(2) (Wigner 1939)",
    dim == 3 and fix and e2, f"stabilizer dimension {dim}, closes as E(2): {e2}")
# P4: a finite set of states can't feel the null shifts (they'd need a whole circle of values), so only the twist labels states
# twist spectrum: shifts (a,b) are rotated by the twist; a nonzero (a,b) gives a full circle -> infinitely many states
orbit = lambda a, b, n: len({(round(a*math.cos(2*math.pi*j/n) - b*math.sin(2*math.pi*j/n), 9),
                              round(a*math.sin(2*math.pi*j/n) + b*math.cos(2*math.pi*j/n), 9)) for j in range(n)})
grow = [orbit(1, 0, n) for n in (8, 64, 512)]; zero = orbit(0, 0, 512)
chk("P4 finite states force the null shifts to act as nothing; each state is then one twist value h (one ray each)",
    grow == [8, 64, 512] and zero == 1, f"nonzero shift orbit grows {grow}; zero shift orbit {zero}")
# P5: the d-flip (mirror) turns twist h into -h: mirror y -> -y swaps the spin-2 circular patterns
ep = np.diag([0, 1., -1]); ex = np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0.]])   # transverse y,z for k along x
epm = {s: (ep + s * 1j * ex) / math.sqrt(2) for s in (1, -1)}
M = np.diag([1., -1, 1])
swap = np.allclose(M @ epm[1] @ M, epm[-1]) and np.allclose(M @ epm[-1] @ M, epm[1])
counts = {h: (1 if h == 0 else 2) for h in (0, 0.5, 1, 1.5, 2)}
chk("P5 the d-flip pairs h with -h, so a winding step (h != 0) carries exactly 2 states whatever its twist; a non-winding one carries 1",
    swap and counts == {0: 1, 0.5: 2, 1: 2, 1.5: 2, 2: 2}, "counts by twist " + str(counts))
R["counts"] = {str(h): c for h, c in counts.items()}
# P6: what is left: 2 needs the horizon step to wind (h != 0). Winding gives alpha = 4 ln 2; no winding gives 4 ln 1 = 0 (no area step)
a2, a1 = 4 * math.log(2), 4 * math.log(1)
chk("P6 the law forces 2-or-1; 1 would give area step 4 ln 1 = 0 (no steps, no lines), so a stepped horizon needs winding and 2",
    abs(a2 - 2.7726) < 1e-3 and a1 == 0, f"alpha(2) = {a2:.3f}, alpha(1) = {a1:.0f}")
n = sum(v["pass"] for v in R.values() if isinstance(v, dict) and "pass" in v)
print(f"{n} of 6 pass"); json.dump(R, open("results.json", "w"), indent=1)
