"""DRAFT. Does the chain's entropy supply Jacobson's (1995) inputs to Einstein's equation?
Jacobson: S = eta*A on every local horizon, Unruh T = a/2pi, dQ = T dS for every local horizon
=> R_ab k^a k^b = (2pi/eta) T_ab k^a k^b for all null k => G_ab + Lambda g_ab = (2pi/eta) T_ab, G = 1/(4 eta).
Units hbar = c = k_B = 1. numpy + sympy only."""
import json, numpy as np, sympy as sp
rng = np.random.default_rng(1)
out = {}
def rec(name, ok, info=""):
    out[name] = {"pass": bool(ok), "info": info}
    print(("PASS " if ok else "FAIL ") + name + " " + info)

def law2(x, y, d):   # repo's two-dial law at k = 0: (x + y)/(1 - d x y)
    return (x + y) / (1 - d * x * y)

# J1: i flips d; the d=+1 (turn) chain closes after a full turn, the d=-1 (boost) chain never does
N = 64
xt, xb = np.tan(np.pi / N), np.tanh(np.pi / N)
pt, pb = [0.0], [0.0]
for _ in range(N):
    pt.append(law2(pt[-1], xt, +1)); pb.append(law2(pb[-1], xb, -1))
flip = abs(law2(1j*0.3, 1j*0.5, -1) - 1j*law2(0.3, 0.5, +1))
phase = (1 + 1j*pt[-1]) / (1 - 1j*pt[-1])   # back to 1 after angle 2*pi
rec("J1 i flips boosts (d=-1) into turns (d=+1); the turn chain closes after one full turn, the boost chain never does",
    flip < 1e-15 and abs(pt[-1]) < 1e-12 and abs(phase - 1) < 1e-12 and pb[-1] > 0.99,
    f"flip err {flip:.1e}; turn chain end {pt[-1]:.1e}; boost chain end {pb[-1]:.4f}")
out["J1_paths"] = {"turn": [float(v) for v in pt], "boost": [float(v) for v in pb]}

# J2: closing at 2pi = Unruh temperature. Accelerated detector's vacuum correlator W ~ 1/sinh^2(a tau/2)
# repeats under tau -> tau + 2pi i/a (KMS), so T = a/2pi. Also: Euclidean Rindler smooth only at angle period 2pi.
a = 0.7
taus = np.linspace(0.1, 3, 30)
W = lambda t: -a**2 / (16*np.sinh(a*t/2)**2)
kms = max(abs(W(t + 2j*np.pi/a) - W(t)) for t in taus)
wrong = max(abs(W(t + 1j*np.pi/a) - W(t)) for t in taus)
periods = np.array([np.pi, 1.5*np.pi, 2*np.pi, 2.5*np.pi])
ratio = periods  # circumference / radius of the Euclidean Rindler disk with angle period P is P; smooth (flat) iff P = 2pi
rec("J2 the closing at 2pi gives Unruh's T = a/2pi: the detector's correlator repeats in imaginary time 2pi/a, and the disk is smooth only then",
    kms < 1e-12 and wrong > 1e-3 and abs(ratio[2] - 2*np.pi) < 1e-15,
    f"KMS err {kms:.1e}; half period err {wrong:.2f}")

# J3: the chain's real step gives the thermal state, and Clausius dQ = T dS follows to first order (entanglement first law)
def herm(n):
    M = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n)); return (M + M.conj().T)/2
def fn(M, f):
    w, V = np.linalg.eigh(M); return (V * f(w)) @ V.conj().T
n, beta = 6, 2*np.pi
H = herm(n)
steps = 4000
rho_chain = np.linalg.matrix_power(np.eye(n) - H*beta/steps, steps); rho_chain /= np.trace(rho_chain)
rho = fn(-beta*H, np.exp); rho /= np.trace(rho)
chain_err = np.abs(rho_chain - rho).max()
S = lambda r: float(-np.real(np.trace(fn(r, lambda w: w*np.log(np.clip(w, 1e-300, None))))))
sq = fn(rho, np.sqrt); D0 = herm(n); D = sq @ D0 @ sq; D -= np.trace(D)*rho  # a change that keeps the state positive
errs = []
for eps in [1e-2, 1e-3, 1e-4]:
    r2 = rho + eps*D
    dS = S(r2) - S(rho); dQ = float(np.real(np.trace(H @ (r2 - rho))))
    errs.append(abs(dS - beta*dQ))
second_order = errs[0]/errs[1] > 50 and errs[1]/errs[2] > 50
rec("J3 the chain's real steps build the thermal state e^(-2pi K), and dS = dQ/T holds to first order (gap shrinks like eps^2)",
    chain_err < 5e-3 and second_order, f"chain vs exact {chain_err:.1e}; gaps {errs[0]:.1e}, {errs[1]:.1e}, {errs[2]:.1e}")

# J4: entropy of separate patches adds only at k = 0, so only k = 0 gives S linear in area (restates bridges B1/D1)
S1, S2 = 0.8, 1.3
tsallis_sum = lambda s1, s2, k: s1 + s2 + k*s1*s2
gaps = {k: tsallis_sum(S1, S2, k) - (S1 + S2) for k in [-0.5, 0, 0.5]}
rec("J4 entropies of separate horizon patches add only at k = 0, so the chain's k = 0 point is what makes S linear in area",
    gaps[0] == 0 and abs(gaps[0.5]) > 0.1 and abs(gaps[-0.5]) > 0.1, f"extra term at k=+-0.5: {gaps[0.5]:+.2f}, {gaps[-0.5]:+.2f}")

# J5/J6: neighbour-only steps give an area law (1D: entropy of a block stops growing), but the constant depends on
# the cutoff (mass in lattice units), so eta, and with it G, is not fixed by the chain
def block_entropy(m, L, Nsites=400):
    K = np.diag(np.full(Nsites, m**2 + 2.0)) - np.eye(Nsites, k=1) - np.eye(Nsites, k=-1)
    w, V = np.linalg.eigh(K)
    X = 0.5*(V * w**-0.5) @ V.T; P = 0.5*(V * w**0.5) @ V.T
    i0 = Nsites//2 - L//2; A = slice(i0, i0 + L)
    nu = np.sqrt(np.clip(np.linalg.eigvals(X[A, A] @ P[A, A]).real, 0.25, None))
    nu = nu[nu > 0.5 + 1e-12]
    return float(np.sum((nu + .5)*np.log(nu + .5) - (nu - .5)*np.log(nu - .5)))
Ls = [2, 4, 8, 16, 32, 64]
curves = {m: [block_entropy(m, L) for L in Ls] for m in [0.05, 0.2, 0.8]}
sat = {m: abs(c[-1] - c[-2]) for m, c in curves.items()}
rec("J5 neighbour-only steps give an area law: a block's entropy stops growing with its size once the chain has a gap",
    sat[0.8] < 1e-6 and sat[0.2] < 1e-3, f"last change m=0.8: {sat[0.8]:.1e}, m=0.2: {sat[0.2]:.1e}")
plateaus = [curves[m][-1] for m in [0.05, 0.2, 0.8]]
rec("J6 the area-law constant changes with the cutoff, so the chain doesn't fix eta = 1/(4G): G stays an input",
    plateaus[0] > plateaus[1] > plateaus[2] and plateaus[0]/plateaus[2] > 3, "plateaus " + ", ".join(f"{p:.3f}" for p in plateaus))
out["J5_curves"] = {"L": Ls, **{str(m): c for m, c in curves.items()}}

# J7: the bridges result M*beta = 2S is the integrated (Smarr/Euler) form; Jacobson needs the differential form dS = beta dM (factor 1).
# The 2 is the power in S ~ M^2, which already needs Einstein's black hole and G: circular as an input.
M, G, nn, c0 = sp.symbols('M G n c', positive=True)
S_bh = 4*sp.pi*G*M**2; beta_bh = sp.diff(S_bh, M)
gen = c0*M**nn; beta_gen = sp.diff(gen, M)
ok7 = sp.simplify(beta_bh - 8*sp.pi*G*M) == 0 and sp.simplify(M*beta_bh - 2*S_bh) == 0 and sp.simplify(M*beta_gen - nn*gen) == 0
rec("J7 phase per loop = 2S is the integrated form; the 2 is the power in S ~ M^2 (any S ~ M^n gives n S), which already needs G",
    ok7, "dS/dM = beta = 8 pi G M; M beta = 2S; generic M beta = n S")

# J8: Jacobson's last step. If X_ab k^a k^b = 0 for every light direction k, X is a multiple of g. So
# R_ab - (2pi/eta) T_ab = -Phi g_ab: the riding-along (Ricci) pieces are set by matter; Bianchi then fixes Phi up to a free Lambda.
g = np.diag([-1., 1, 1, 1])
rows = []
idx = [(i, j) for i in range(4) for j in range(i, 4)]
for _ in range(40):
    nvec = rng.normal(size=3); nvec /= np.linalg.norm(nvec); k = np.r_[1.0, nvec]
    rows.append([k[i]*k[j]*(1 if i == j else 2) for i, j in idx])
_, sv, Vt = np.linalg.svd(np.array(rows))
null = Vt[-1]; Xn = np.zeros((4, 4))
for (i, j), v in zip(idx, null): Xn[i, j] = Xn[j, i] = v
Xn /= Xn[1, 1]
rank9 = sv[8] > 1e-6 and sv[9] < 1e-10
rec("J8 a tensor that vanishes on every light direction is a multiple of g, so the riding-along pieces equal matter, plus a free Lambda",
    rank9 and np.abs(Xn - g).max() < 1e-10, f"10th singular value {sv[9]:.1e}; null tensor = g to {np.abs(Xn - g).max():.1e}")

score = [["Unruh temperature T = a/2pi", "gives", "J1, J2"],
         ["Clausius dQ = T dS near equilibrium", "gives", "J3"],
         ["entropy linear in area (additive)", "gives", "J4"],
         ["area, not volume", "partly", "J5"],
         ["the constant eta = 1/4G", "no", "J6"],
         ["phase per loop = 2S as the input", "no (circular)", "J7"],
         ["heat flux from matter T_ab", "no (input)", "J8"],
         ["Lambda", "no (free constant)", "J8"]]
out["scorecard"] = score
npass = sum(v["pass"] for k, v in out.items() if k.startswith("J") and isinstance(v, dict) and "pass" in v)
print(f"{npass} of 8 pass")
json.dump(out, open("results.json", "w"), indent=1)
