"""DRAFT checks: more quantum in the one equation 1 + k*A = exp(-k*E*t/hbar) (Nov 28, 2026).
Units hbar = m = 1 unless stated."""
import json
import numpy as np
import sympy as sp

R = {}; out = []
def report(name, ok, msg):
    R[name] = {"pass": bool(ok), "detail": msg}
    out.append(f"{name}: {'PASS' if ok else 'FAIL'}  {msg}")

# Q1 quantised levels: the helix must close on itself.  Ring of circumference L: the space helix e^{ipx} must return
# after one lap, so p_n = 2 pi n / L and E_n = p_n^2/2.  Compare to a grid Hamiltonian on the ring.
L = 2*np.pi; N = 400; dx = L/N
H = (np.diag(np.full(N, 2.0)) - np.diag(np.ones(N-1), 1) - np.diag(np.ones(N-1), -1))
H[0, -1] = H[-1, 0] = -1; H /= (2*dx**2)
ev = np.sort(np.linalg.eigvalsh(H))[:7]
pred = np.sort([0.5*(2*np.pi*nn/L)**2 for nn in [0, 1, -1, 2, -2, 3, -3]])
err1 = np.max(np.abs(ev - pred))
report("Q1", err1 < 1e-3, f"ring: the helix closes only if p = 2 pi n hbar/L; levels {np.round(pred,3).tolist()} vs grid "
       f"{np.round(ev,3).tolist()} (max diff {err1:.1e})")

# Q2 oscillator: closing the helix in phase space, loop phase = 2 pi (n + 1/2)  (the 1/2 is the two turning points)
xg = np.linspace(-12, 12, 1600); h = xg[1]-xg[0]
Ho = (np.diag(np.full(xg.size, 1/h**2) + 0.5*xg**2) - np.diag(np.full(xg.size-1, 0.5/h**2), 1)
      - np.diag(np.full(xg.size-1, 0.5/h**2), -1))
evo = np.linalg.eigvalsh(Ho)[:6]
bs = np.arange(6) + 0.5           # loop area / (2 pi hbar) = E/omega = n + 1/2
err2 = np.max(np.abs(evo - bs))
report("Q2", err2 < 1e-3, f"oscillator: loop phase (area of the orbit)/hbar = 2 pi (n + 1/2) gives E = n + 1/2; "
       f"grid {np.round(evo,4).tolist()} (max diff {err2:.1e})")

# Q3 the horizon loop quantises too: one Euclidean loop of length hbar*beta only allows frequencies 2 pi n kB T/hbar
hbar = 1.054571817e-34; c = 2.99792458e8; G = 6.67430e-11; kB = 1.380649e-23; Msun = 1.98847e30
T = hbar*c**3/(8*np.pi*G*Msun*kB)
w1 = 2*np.pi*kB*T/hbar; kappa = c**4/(4*G*Msun)
ok3 = abs(w1 - kappa/c)/w1 < 1e-12
report("Q3", ok3, f"helix closing on the horizon's Euclidean loop: allowed rates n x 2 pi kB T/hbar = n x kappa/c "
       f"(solar mass: {w1:.3e} per s per step); the loop period itself is the quantisation")

# Q4 interference: composing in time MULTIPLIES lifts (size stays 1); alternatives ADD lifts (size oscillates)
t = np.linspace(0, 20, 4001); E1, E2 = 1.0, 1.3
L1, L2 = np.exp(-1j*E1*t), np.exp(-1j*E2*t)
comp = np.abs(L1*L2); sup = np.abs(L1 + L2)**2
ok4 = np.allclose(comp, 1) and np.allclose(sup, 2 + 2*np.cos((E1-E2)*t)) and sup.min() < 1e-3 and sup.max() > 3.999
# double slit: two paths of lengths r1, r2 to a screen point; intensity |e^{ip r1} + e^{ip r2}|^2
p = 2*np.pi/0.5; d = 10.0; Ls = 200.0; y = np.linspace(-30, 30, 20001)
r1 = np.hypot(Ls, y - d/2); r2 = np.hypot(Ls, y + d/2)
I = np.abs(np.exp(1j*p*r1) + np.exp(1j*p*r2))**2
fringe_pred = 0.5*Ls/d         # wavelength * L / d near the centre
from scipy.signal import find_peaks
pk, _ = find_peaks(I); sp_ = np.diff(y[pk]); spacing = np.median(sp_[np.abs(y[pk][:-1]) < 25])
ok4 = ok4 and abs(spacing - fringe_pred)/fringe_pred < 0.02
R["fringe_spacing"] = [float(spacing), fringe_pred]
report("Q4", ok4, f"two helices in sequence: |L1 L2| = 1 always; as alternatives: |L1 + L2|^2 = 2 + 2 cos((E1-E2)t), "
       f"from 0 to 4 (beats). Double slit: fringe spacing {spacing:.3f} vs lambda L/d = {fringe_pred:.3f}. "
       "The law gives the multiplying; the adding is an extra rule")

# Q5 Hawking heat as entanglement: across a horizon each mode pair's amplitude is the lift of HALF a Euclidean loop,
# e^{-E (hbar beta/2)/hbar}; hiding the far side leaves probabilities = full-loop lifts = Boltzmann weights
Ew = 1.0; beta = 1.3                      # in units kB = hbar = 1
nmax = 200; nn = np.arange(nmax)
amp = np.exp(-nn*Ew*beta/2); amp /= np.linalg.norm(amp)          # |psi> = sum amp_n |n>_near |n>_far
psi = np.diag(amp)                                             # amplitude matrix
rho_near = psi @ psi.conj().T                                  # trace out the far side
p_near = np.real(np.diag(rho_near))
p_thermal = np.exp(-nn*Ew*beta)*(1 - np.exp(-Ew*beta))
offdiag = np.max(np.abs(rho_near - np.diag(p_near)))
S_ent = -np.sum(p_near[p_near > 0]*np.log(p_near[p_near > 0]))
x = Ew*beta
S_th = x/(np.exp(x) - 1) - np.log(1 - np.exp(-x))
ok5 = np.allclose(p_near, p_thermal, atol=1e-14) and offdiag < 1e-15 and abs(S_ent - S_th) < 1e-12
report("Q5", ok5, f"pair state with half-loop amplitudes: hiding the far side leaves exactly Boltzmann weights at T = 1/beta "
       f"(max diff {np.max(abs(p_near-p_thermal)):.1e}); entanglement entropy {S_ent:.10f} = thermal entropy {S_th:.10f}")

# Q6 the far side is half a turn round -1/k: Wick angle pi maps the near wedge onto the far one (x -> -x, t -> -t)
rho_, kap, cc, tau = sp.symbols('rho kappa c tau', positive=True)
Z = rho_*sp.exp(sp.I*kap*tau/cc)
half = sp.simplify(Z.subs(tau, tau + sp.pi*cc/kap) + Z)
ok6 = half == 0
report("Q6", ok6, "Z = rho e^(i kappa tau/c): half a loop (tau -> tau + pi c/kappa) gives Z -> -Z, the mirror point across the "
       "horizon; amplitude = half turn, probability = |amplitude|^2 = full turn (the Born rule as two half turns)")

# Q7 measured from -1/k, sequences multiply and alternatives add: both are arithmetic of the displacement D = A - (-1/k)
A1, A2, kk = sp.symbols('A1 A2 k')
D = lambda A: A + 1/kk
seq = A1 + A2 + kk*A1*A2                       # the law
ok7a = sp.simplify(kk*D(seq) - (kk*D(A1))*(kk*D(A2))) == 0
Asup = A1 + A2 + 1/kk                          # the A whose lift is L1 + L2
ok7b = sp.simplify((1 + kk*Asup) - ((1 + kk*A1) + (1 + kk*A2))) == 0 and sp.simplify(D(Asup) - (D(A1) + D(A2))) == 0
report("Q7", ok7a and ok7b, "with D = A - (-1/k): the law is k D(a o b) = (k D(a))(k D(b)) (sequence multiplies) and superposing lifts is "
       "D_sum = D1 + D2 (alternatives add). Both read from the same origin, -1/k; the adding is plain addition, not the law")

npass = sum(v["pass"] for v in R.values() if isinstance(v, dict) and "pass" in v)
ntot = sum(1 for v in R.values() if isinstance(v, dict) and "pass" in v)
out.append(f"\n{npass} of {ntot} pass")
print("\n".join(out))
open("checks_output.txt", "w").write("\n".join(out) + "\n")
json.dump(R, open("results.json", "w"), indent=1, default=str)
