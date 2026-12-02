"""3.3.3.1 R2: can a weakly syncing long link avoid outrunning light?

On the random 3D net of reach.py (16000 clocks, 12 links each), small turns obey the
linear sync wave theta'' = -sum_j w_ij (theta_i - theta_j) (the axioms' clock net at
small amplitude).  One clock is kicked (rate 1).  A far clock, the farthest by links,
is watched.  Run with no long link, and with one long link of sync strength eps (1e-6,
1e-4, 1e-2) joining the kicked clock to the far one.  Records the far clock's turn
against time, and for the plain net the time the kick first reaches each distance
(turn above 1e-6), which is the net's light cone.  Writes leak_results.json.
"""
import json
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.csgraph import shortest_path
from reach import net

N, A = net(16000, 0, 3)
rng = np.random.default_rng(5); s = int(rng.integers(N))
D = shortest_path(A, unweighted=True, indices=[s])[0]; f = int(np.argmax(D)); Dmax = int(D[f])
dt, T = 0.02, 60.0

def run(eps, watch_cone=False):
    W = A.copy().astype(float)
    if eps:
        S = coo_matrix(([eps, eps], ([s, f], [f, s])), shape=(N, N)); W = (W + S).tocsr()
    L = diags(np.asarray(W.sum(1)).ravel()) - W
    th = np.zeros(N); v = np.zeros(N); v[s] = 1.0
    first = np.full(N, np.inf); ts, far = [], []
    a = -(L @ th)
    for k in range(int(T / dt) + 1):
        t = k * dt
        if k % 10 == 0:
            ts.append(t); far.append(float(abs(th[f])))
        if watch_cone:
            hit = (np.abs(th) > 1e-6) & ~np.isfinite(first); first[hit] = t
        v += 0.5 * dt * a; th += dt * v; a = -(L @ th); v += 0.5 * dt * a
    out = dict(eps=eps, t=ts, far=far)
    if watch_cone:
        cone = []
        for d in range(1, Dmax + 1):
            sel = D == d
            cone.append(dict(d=d, t=float(np.min(first[sel]))))
        out['cone'] = cone
    return out

if __name__ == '__main__':
    res = dict(N=N, Dmax=Dmax, runs=[run(0, True)] + [run(e) for e in (1e-6, 1e-4, 1e-2)])
    base = res['runs'][0]; arr = next((c['t'] for c in base['cone'] if c['d'] == Dmax), None)
    print(f"far clock {Dmax} links away; the kick reaches it (above 1e-6) at t = {arr}")
    for r in res['runs'][1:]:
        t = np.array(r['t']); a = np.array(r['far'])
        i = np.argmax(a > 1e-6) if (a > 1e-6).any() else None
        print(f"eps {r['eps']:g}: far clock passes 1e-6 at t = {t[i] if i is not None else None}")
    json.dump(res, open('leak_results.json', 'w'))
