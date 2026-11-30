"""Onsager's vortex temperature, swept from pairing through randomness to clumped order, and three ways
the scaling dial k could track it.

A neutral crowd of N point vortices (N/2 spin +1, N/2 spin -1) in the unit disk, with image vortices for the
wall.  Energy (Kirchhoff-Routh, Lin 1941):
    H = sum_{i<j} s_i s_j G(z_i, z_j) + (1/2) sum_i g(z_i),
    G(z, w) = -(1/2pi) log|z - w| + (1/2pi) log|1 - z conj(w)|,   g(z) = (1/2pi) log(1 - |z|^2).
Metropolis sampling of exp(-beta H) at fixed N.  All temperatures run side by side as one batch.
Plain names: scaling dial k, wall -1/k, lift 1 + k*a.  numpy only; a few seconds.
"""
import json, numpy as np

N = 20                     # vortices: 10 spin +1, 10 spin -1
CORE = 0.01                # soft core so close pairs never blow up
BETAN = np.array([-120, -90, -60, -40, -25, -12, 0, 12, 25, 40, 60, 90, 120], float)  # beta * N (crowd-scaled)
SWEEPS, BURN, EVERY = 2400, 600, 6


def pair_G(z, w):
    d2 = np.abs(z - w)**2 + CORE**2
    return (-0.5*np.log(d2) + np.log(np.abs(1 - z*np.conj(w))))/(2*np.pi)


def self_g(z):
    return np.log(np.clip(1 - np.abs(z)**2, 1e-12, None))/(2*np.pi)


def energy(z, s):
    """z: (..., n) complex, s: (n,).  Returns (...,)."""
    G = pair_G(z[..., :, None], z[..., None, :])
    n = z.shape[-1]; iu = np.triu_indices(n, 1)
    S = s[:, None]*s[None, :]
    return (S[iu]*G[..., iu[0], iu[1]]).sum(-1) + 0.5*self_g(z).sum(-1)


def sample(seed=0):
    rng = np.random.default_rng(seed)
    s = np.array([1.0]*(N//2) + [-1.0]*(N//2))
    B = len(BETAN); beta = BETAN/N
    r = np.sqrt(rng.random((B, N)))*0.9; z = r*np.exp(2j*np.pi*rng.random((B, N)))
    step = np.full(B, 0.15); acc = np.zeros(B); tries = 0
    kept = []
    for sweep in range(SWEEPS):
        for i in rng.permutation(N):
            znew = z[:, i] + step*(rng.normal(size=B) + 1j*rng.normal(size=B))
            ok = np.abs(znew) < 0.995
            others = np.delete(np.arange(N), i)
            def local(zi):
                return (s[i]*s[others][None, :]*pair_G(zi[:, None], z[:, others])).sum(1) + 0.5*self_g(zi)
            dE = np.where(ok, local(np.where(ok, znew, z[:, i])) - local(z[:, i]), np.inf)
            a = rng.random(B) < np.exp(np.clip(np.where(ok, -beta*np.where(ok, dE, 0.0), -np.inf), -50, 50))
            a &= ok
            z[a, i] = znew[a]; acc += a; tries += 1
        if sweep < BURN and sweep % 50 == 49:   # tune step toward ~40% acceptance during burn-in
            rate = acc/tries; step *= np.where(rate > 0.4, 1.15, 0.87); step = np.clip(step, 0.005, 0.5)
            acc[:] = 0; tries = 0
        if sweep >= BURN and sweep % EVERY == 0:
            kept.append(z.copy())
    return s, np.array(kept)            # (samples, B, N)


def order_measures(s, Z):
    D = np.abs((Z*s).sum(-1))/(N/2)                       # dipole: 0 random, up to ~2 two clumps at the wall
    d = np.abs(Z[..., :, None] - Z[..., None, :]); d[..., np.arange(N), np.arange(N)] = np.inf
    nn = d.argmin(-1)
    same = (s[nn] == s).mean(-1)                           # share whose nearest neighbour has the same spin
    E = energy(Z, s)/N
    return D, same, E


def nonadditivity(s, Z, rng):
    """Tie 2.  Split each sample into two random halves (5 + and 5 - each).  Does the crowd's energy compose by the
    law, E(A and B) = E_A + E_B + kappa*E_A*E_B, with one kappa per temperature?  Compared with plain addition and
    with the long-range rule (add square roots, then square), which is what energy growing like N^2 would give."""
    out = []; pooled = []
    pos, neg = np.where(s > 0)[0], np.where(s < 0)[0]
    for b in range(Z.shape[1]):
        EA, EB, EAB = [], [], []
        for t in range(Z.shape[0]):
            pa, na = rng.permutation(pos), rng.permutation(neg)
            A = np.r_[pa[:N//4], na[:N//4]]; Bh = np.r_[pa[N//4:], na[N//4:]]
            EA.append(energy(Z[t, b, A], s[A])); EB.append(energy(Z[t, b, Bh], s[Bh])); EAB.append(energy(Z[t, b], s))
        EA, EB, EAB = map(np.array, (EA, EB, EAB)); EI = EAB - EA - EB; x = EA*EB
        kappa = float((x*EI).sum()/(x*x).sum())            # best single kappa (least squares)
        scale = np.sqrt((EAB**2).mean())
        err = lambda pred: float(np.sqrt(((EAB - pred)**2).mean())/scale)
        row = dict(betaN=float(BETAN[b]), kappa=kappa, corr=float(np.corrcoef(x, EI)[0, 1]),
                   err_plain_sum=err(EA + EB), err_law_best_kappa=err(EA + EB + kappa*x),
                   err_constant_offset=err(EA + EB + EI.mean()),
                   mean_EA=float(EA.mean()), mean_Eint=float(EI.mean()))
        if (EA > 0).all() and (EB > 0).all():
            row["err_root_rule"] = err((np.sqrt(EA) + np.sqrt(EB))**2)
            pooled.append((EA, EB, EAB))
        out.append(row)
    # Across the clumped temperatures together: one kappa for the law, against one scale factor c, E_AB = c (E_A + E_B)
    EA, EB, EAB = (np.concatenate(v) for v in zip(*pooled)); x = EA*EB; EI = EAB - EA - EB; u = EA + EB
    kappa = float((x*EI).sum()/(x*x).sum()); c = float((u*EAB).sum()/(u*u).sum())
    scale = np.sqrt((EAB**2).mean()); err = lambda pred: float(np.sqrt(((EAB - pred)**2).mean())/scale)
    across = dict(temperatures=[r["betaN"] for r in out if "err_root_rule" in r], kappa=kappa, err_law=err(u + kappa*x),
                  scale_c=c, err_scale=err(c*u), err_root_rule=err((np.sqrt(EA) + np.sqrt(EB))**2))
    return out, across


def harmonic_partner_check(s, z):
    """Tie 3.  The lens's crowd phase (its lift at the dial i) and Onsager's stream function are the angle and the
    size of one complex number, prod_j (w - z_j)^{s_j}: Cauchy-Riemann, checked by finite differences."""
    import importlib.util, pathlib
    p = pathlib.Path(__file__).resolve().parent / "fluid_lens.py"
    for alt in ("fluid-lens/fluid_lens.py", "fluid-lens/sketch/fluid_lens.py"):
        if not p.exists():
            p = pathlib.Path(__file__).resolve().parents[1] / alt
    spec = importlib.util.spec_from_file_location("fluid_lens", p); fl = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fl)
    rng = np.random.default_rng(3); w = 0.7*np.sqrt(rng.random(40))*np.exp(2j*np.pi*rng.random(40))
    w = w[np.min(np.abs(w[:, None] - z[None, :]), 1) > 0.05]
    h = 1e-6
    size = lambda q: np.sum(s[None, :]*np.log(np.abs(q[:, None] - z[None, :])), 1)   # = -2 pi psi (free space)
    wrap = lambda a: (a + np.pi) % (2*np.pi) - np.pi
    dRx = (size(w + h) - size(w - h))/(2*h); dRy = (size(w + 1j*h) - size(w - 1j*h))/(2*h)
    dIx = wrap(fl.crowd_phase(z, s, w + h) - fl.crowd_phase(z, s, w - h))/(2*h)
    dIy = wrap(fl.crowd_phase(z, s, w + 1j*h) - fl.crowd_phase(z, s, w - 1j*h))/(2*h)
    return float(max(np.max(np.abs(dRx - dIy)), np.max(np.abs(dRy + dIx)))/np.max(np.abs(dRx)))


def lift_identity_check(rng):
    """Tie 1: with the lift set to the Boltzmann weight, 1 + k a = exp(-beta E), the law at k = -beta adds energies.
    Exact by construction; checked here on random energies at several temperatures."""
    worst = 0.0
    for beta in (-2.0, -0.3, 0.3, 2.0):
        k = -beta; E1, E2 = rng.normal(size=1000), rng.normal(size=1000)
        a = lambda E: np.expm1(-beta*E)/k
        comp = a(E1) + a(E2) + k*a(E1)*a(E2)
        worst = max(worst, float(np.max(np.abs(comp - a(E1 + E2))/(1 + np.abs(a(E1 + E2))))))
    return worst


if __name__ == "__main__":
    s, Z = sample()
    D, same, E = order_measures(s, Z)
    rng = np.random.default_rng(1)
    res = dict(N=N, betaN=BETAN.tolist(), samples=int(Z.shape[0]),
               dipole=D.mean(0).tolist(), dipole_err=(D.std(0)/np.sqrt(Z.shape[0]/10)).tolist(),
               same_spin_neighbour=same.mean(0).tolist(), energy_per_vortex=E.mean(0).tolist(),
               energy_spread=E.std(0).tolist(),
               nonadditivity=None, lift_identity_worst=lift_identity_check(rng),
               harmonic_partner_worst=harmonic_partner_check(s, Z[-1, list(BETAN).index(0)]))
    res["nonadditivity"], res["across_clumped"] = nonadditivity(s, Z, rng)
    # inverse temperature read back from energy fluctuations: d<E>/d beta = -Var(E)  (a consistency check)
    Etot = E*N; beta = BETAN/N
    slope = np.gradient(Etot.mean(0), beta); var = Etot.var(0)
    res["fluct_check"] = dict(minus_dE_dbeta=(-slope).tolist(), var_E=var.tolist())
    json.dump(res, open("results.json", "w"), indent=1)
    snaps = {f"b{int(b)}": Z[-1, i] for i, b in enumerate(BETAN)}
    np.savez("snapshots.npz", s=s, **{k: np.c_[v.real, v.imag] for k, v in snaps.items()})
    for b, d_, sm, e in zip(BETAN, res["dipole"], res["same_spin_neighbour"], res["energy_per_vortex"]):
        print(f"beta*N {b:6.0f}  dipole {d_:.3f}  same-spin neighbour {sm:.3f}  energy/vortex {e:+.4f}")
    for row in res["nonadditivity"]:
        print(f"beta*N {row['betaN']:6.0f}  kappa {row['kappa']:+7.3f}  err: sum {row['err_plain_sum']:.3f}  law {row['err_law_best_kappa']:.3f}"
              f"  offset {row['err_constant_offset']:.3f}  root {row.get('err_root_rule', float('nan')):.3f}")
    print("across clumped temperatures:", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in res["across_clumped"].items()})
    print("lift identity worst rel err", res["lift_identity_worst"])
    print("crowd phase vs Onsager stream function, Cauchy-Riemann worst rel err", res["harmonic_partner_worst"])
