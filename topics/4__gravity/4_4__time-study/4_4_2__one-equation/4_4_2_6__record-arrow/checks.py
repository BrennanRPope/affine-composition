"""DRAFT checks: can records only form in the arrow's direction? (Nov 28, 2026)
Model: a qubit in (|0> + |1>)/sqrt2 next to N surrounding spins. If the qubit is 1, spin j turns at rate w_j; the overlap of
the two record states is g(t) = prod_j cos(w_j t), which is the law at k = -1 with x_j = 1 - cos(w_j t) (../4_4_2_3__decohere D2)."""
import json, numpy as np

R = {}; out = []
def report(name, ok, msg, **extra):
    R[name] = {"pass": bool(ok), "detail": msg, **extra}
    out.append(f"{name}: {'PASS' if ok else 'FAIL'}  {msg}")

rng = np.random.default_rng(11)
def freqs(N): return rng.uniform(0.5, 1.5, N)*np.sqrt(2.0/N)    # sum w^2 ~ 2, so the overlap decays on a time ~1
def g(w, t): return np.prod(np.cos(np.outer(t, w)), axis=1)

# R1 exact reversal undoes a record: run forward t, then backward t -> overlap back to 1 (Loschmidt echo, perfect)
w = freqs(40); t = 3.0
fwd = g(w, np.array([t]))[0]
back = np.prod(np.cos(w*t - w*t))
ok1 = abs(fwd) < 0.05 and abs(back - 1) < 1e-12
report("R1", ok1, f"40 surrounding spins: after time 3 the record overlap is {fwd:+.3f} (nearly -1/k); running every spin exactly "
       "backward brings it to 1.000. A record is not one-way in the law's steps themselves")

# R2 from a blank start (no records at t = 0) records form toward the future AND the past: g(-t) = g(t)
ts = np.linspace(-6, 6, 241)
gt = g(w, ts)
ok2 = np.allclose(gt, gt[::-1]) and abs(gt[120] - 1) < 1e-12 and abs(gt[0]) < 0.05 and abs(gt[-1]) < 0.05
report("R2", ok2, "starting blank at t = 0, the overlap falls toward -1/k in both directions of time (g(-t) = g(t) exactly). "
       "Records point away from the blank moment, whichever way that is")

# R3 large surroundings make records stick: share of the time in [5, 2000] that the overlap stays within 0.05 of -1/k
tt = np.linspace(5, 2000, 400000)
stick = {}
for N in [2, 4, 10, 40]:
    stick[N] = float(np.mean(np.abs(g(freqs(N), tt)) < 0.05))
ok3 = stick[2] < 0.5 and stick[40] > 0.999 and stick[2] < stick[4] < stick[10] <= stick[40]
report("R3", ok3, "share of the time the record stays at -1/k (|g| < 0.05), t from 5 to 2000: " +
       ", ".join(f"N = {N}: {s:.3f}" for N, s in stick.items()) + ". With many spins a record almost never comes back",
       stick=stick)

# R4 an imperfect reversal fails more the more spins hold the record: each spin (rate 0.5-1.5) runs time 1 forward, then is
# reversed with its rate off by a random 5%
d = 0.05; t = 1.0
echo = {}
for N in [4, 40, 400, 4000]:
    wN = rng.uniform(0.5, 1.5, N); errs = rng.normal(0, d, N)
    echo[N] = float(np.prod(np.cos(errs*wN*t)))
vals = list(echo.values())
ok4 = vals[0] > 0.95 and vals[-1] < 0.05 and all(vals[i] > vals[i+1] for i in range(len(vals)-1))
report("R4", ok4, "every spin reversed with a 5% error: echo overlap " + ", ".join(f"N = {N}: {e:.3f}" for N, e in echo.items()) +
       ". Undoing a record needs every holder reversed precisely, which fails as the surroundings grow", echo=echo)

# R5 a record is entanglement: the qubit's entropy is a one-to-one function of |g|, so records growing = entropy growing
def S(gabs):
    lam = np.array([(1 + gabs)/2, (1 - gabs)/2]); lam = lam[lam > 1e-15]
    return float(-(lam*np.log2(lam)).sum())
ok5 = True; tab = []
for ga in [1, 0.8, 0.5, 0.2, 0]:
    # build the joint state explicitly with one effective record qubit of overlap ga
    e1 = np.array([1, 0], complex); e2 = np.array([ga, np.sqrt(1 - ga**2)], complex)
    psi = (np.kron([1, 0], e1) + np.kron([0, 1], e2))/np.sqrt(2)
    rho = np.outer(psi, psi.conj()).reshape(2, 2, 2, 2).trace(axis1=1, axis2=3)
    ev = np.linalg.eigvalsh(rho); ev = ev[ev > 1e-15]
    Sn = float(-(ev*np.log2(ev)).sum())
    ok5 &= abs(Sn - S(ga)) < 1e-12; tab.append((ga, Sn))
ok5 &= all(tab[i][1] < tab[i+1][1] for i in range(len(tab)-1))
report("R5", ok5, "the qubit's entanglement entropy is 0 at g = 1 and rises to 1 bit at g = 0 (-1/k): " +
       ", ".join(f"g = {a}: {s:.3f}" for a, s in tab) + ". The record arrow and the entropy arrow are the same arrow, from the same blank start",
       table=tab)

# R6 energy bounded below doesn't pick the direction: an excited atom next to 200 field modes all in their lowest state
# (the bath can't go lower: a blank tape). The emitted photon is the record. Its odds grow the same toward future and past.
Nm = 200; w0 = 1.0
wk = np.linspace(0.5, 1.5, Nm); gk = 0.02*np.ones(Nm)
H = np.diag(np.r_[w0, wk]); H[0, 1:] = gk; H[1:, 0] = gk
ev, V = np.linalg.eigh(H)
ce = lambda t: (V[0, :]**2 * np.exp(-1j*ev*t)).sum()
ts6 = np.linspace(0, 40, 81)
Pf = np.array([1 - abs(ce(t))**2 for t in ts6]); Pb = np.array([1 - abs(ce(-t))**2 for t in ts6])
gamma = 2*np.pi*gk[0]**2/(wk[1] - wk[0])
ok6 = np.allclose(Pf, Pb, atol=1e-12) and Pf[-1] > 0.9 and min(ev) > 0
report("R6", ok6, f"excited atom + 200 field modes in their lowest state (all energies > 0, bounded below): odds a photon record "
       f"exists at t = +40: {Pf[-1]:.3f}, at t = -40: {Pb[-1]:.3f}. Decay rate {gamma:.3f} (Fermi's rule). Stable matter supplies the "
       "blank tape, but records still form on both sides of the blank moment", gamma=float(gamma))

npass = sum(v["pass"] for v in R.values()); ntot = len(R)
out.append(f"\n{npass} of {ntot} pass")
print("\n".join(out))
open("checks_output.txt", "w").write("\n".join(out) + "\n")
json.dump(R, open("results.json", "w"), indent=1, default=str)
