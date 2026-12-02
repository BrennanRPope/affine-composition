"""4.4.29.33 The clock net's critical point, fresh from the current axioms (Dec 2, 2026).

Built only from docs/AXIOMS.md as of Dec 2, 05:48, nothing reused from earlier flow work:
- each cell holds a clock, a unit complex value e^{i theta} (axiom 2; complex values from axioms 6 and 7, C82);
- three space directions (C82 gives 1 + 3), so the net is a cubic lattice, periodic, L^3 cells;
- frames tend to agree with neighbours (axiom 3): the cost of a link is |e^{i a} - e^{i b}|^2 / 2 = 1 - cos(a - b),
  the one neighbour cost unchanged when every value is multiplied by the same turn (axiom 2: no shared zero; axiom 6);
- the log reads its last two entries (axiom 5, x = 2) with no loss, so each clock keeps a rate w and the total
  cost (links plus rates) is kept: nothing is added from outside, there is no heat bath and no random number after
  the start.
The one free number is the cost per cell the net starts with. "Temperature" is not put in: it is read off as the
mean squared rate, and checked against the temperature read from the turns alone (configurational).
Writes runs_results.json. About two minutes on one core.
"""
import json, time, numpy as np
DT = 0.05

def force(th):
    f = np.zeros_like(th)
    for ax in range(3):
        for s in (1, -1):
            f += np.sin(np.roll(th, s, ax) - th)
    return f

def lap_cos(th):          # sum over neighbours of cos(theta_j - theta_i), the curvature of the cost
    c = np.zeros_like(th)
    for ax in range(3):
        for s in (1, -1):
            c += np.cos(np.roll(th, s, ax) - th)
    return c

def link_cost(th):
    return sum((1 - np.cos(np.roll(th, -1, ax) - th)).sum() for ax in range(3))

def run(L, e_target, seed, t_eq=500.0, t_meas=1000.0):
    rng = np.random.default_rng(seed)
    N = L**3
    th = 0.05 * rng.normal(size=(L, L, L))
    w = rng.normal(size=(L, L, L)); w -= w.mean()
    # scale the rates so the starting cost per cell is e_target
    c0 = link_cost(th) / N
    w *= np.sqrt(max(2 * (e_target - c0), 1e-9) / (w**2).mean())
    f = force(th)
    t, rec = 0.0, []
    n_eq, n_meas, every = int(t_eq / DT), int(t_meas / DT), int(1.0 / DT)
    e_start = (link_cost(th) + 0.5 * (w**2).sum()) / N
    for k in range(n_eq + n_meas):
        w += 0.5 * DT * f; th += DT * w; f = force(th); w += 0.5 * DT * f
        if k >= n_eq and (k - n_eq) % every == 0:
            z = np.exp(1j * th).mean()
            m2 = abs(z)**2
            Tk = (w**2).mean()
            Tc_num, Tc_den = (f**2).sum(), lap_cos(th).sum()
            rec.append((m2, Tk, Tc_num, Tc_den))
    r = np.array(rec)
    e_end = (link_cost(th) + 0.5 * (w**2).sum()) / N
    m2, m4 = r[:, 0].mean(), (r[:, 0]**2).mean()
    return dict(L=L, e=e_target, T_kin=float(r[:, 1].mean()), T_conf=float(r[:, 2].sum() / r[:, 3].sum()),
                m2=float(m2), ratio=float(m4 / m2**2), drift=float(abs(e_end - e_start)))

if __name__ == '__main__':
    t0 = time.time(); out = []
    energies = [2.4, 2.6, 2.8, 2.9, 3.0, 3.05, 3.1, 3.15, 3.2, 3.3, 3.5, 3.8]
    for L in (8, 12, 16):
        for e in energies:
            res = [run(L, e, 1000 * L + int(100 * e) + s) for s in range(2 if L < 16 else 1)]
            avg = {k: float(np.mean([x[k] for x in res])) if k not in ('L',) else L for k in res[0]}
            out.append(avg)
            print(f"L={L:2d} e={e:.2f}  T_kin={avg['T_kin']:.3f}  T_conf={avg['T_conf']:.3f}  m2={avg['m2']:.4f}  "
                  f"ratio={avg['ratio']:.3f}  drift={avg['drift']:.1e}  ({time.time()-t0:.0f}s)", flush=True)
    json.dump(out, open('runs_results.json', 'w'), indent=1)
