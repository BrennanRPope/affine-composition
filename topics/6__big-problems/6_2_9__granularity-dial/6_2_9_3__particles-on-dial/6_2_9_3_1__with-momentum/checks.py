"""Checks for 6.2.9.3.1: read runs_results.json (and the parent's), plus a live check. Under a second."""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from momentum import run, memory_step, DT  # noqa: E402

R = json.load(open('runs_results.json'))
P = json.load(open('../runs_results.json'))
TS = [str(t) for t in R['times']]
results = []


def check(name, ok, msg):
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'} {name}: {msg}")


def mean(g, key, T):
    return float(np.mean([r[key][T] for r in R['gas'][g].values()]))


# M0 rule-it-out: momentum alone does not free a stuck pair at rest
a = R['at_rest']
drift = abs(a['cost_after'] - a['cost_before']) / a['cost_before']
check('M0', a['before'] == a['after'] and a['max_rate'] < 1e-3 and drift < 1e-6,
      f"a pair stuck 14 cells apart, given momentum and no push, is still at {a['after']} after 1000 time units "
      f"(largest rate {a['max_rate']:.1e}, cost kept to {drift:.0e})")

# M1 let go from rest, momentum stretches the reach, then stops
met = [r for r, t in R['release'] if t is not None and np.isfinite(t)]
held = [r for r, t in R['release'] if t is None or not np.isfinite(t)]
sync_reach = max(c for b, c, t in P['pin'] if b == 1 and t is not None and np.isfinite(t))
check('M1', max(met) < min(held) and max(met) > sync_reach and min(held) <= 20,
      f"released from rest with momentum, pairs meet up to {max(met)} cells apart and never from {min(held)} "
      f"(sync alone: up to {sync_reach})")

# M2 a push carries a particle only a few cells
moved = {v: path[-1][1] - path[0][1] for v, path in R['kick'] if path[-1][1] is not None}
check('M2', len(moved) == len(R['kick']) and max(moved.values()) < 10,
      f"pushed toward each other from 60 cells apart, the +1 moves {moved} cells in 150 time units (meeting needs 30)")

# G1 with no loss the net never cools: it boils
n0 = [mean('0.0', 'n', T) for T in TS]
h0 = [mean('0.0', 'heat', T) for T in TS]
check('G1', min(n0) > 5000 and max(h0) / min(h0) < 1.1,
      f"with no loss the net holds {min(n0):.0f} to {max(n0):.0f} kept turns throughout, made and unmade, and its motion "
      f"stays at {min(h0):.2f} to {max(h0):.2f}")

# G2 with light loss it cools slowly, sweeps most particles away, then freezes
sync_end = float(np.mean([r['n'][TS[-1]] for r in P['gas'].values()]))
nl = [mean('0.02', 'n', T) for T in TS]
check('G2', nl[-1] < 0.3 * sync_end and nl[-1] == mean('0.02', 'n', '320') and mean('0.02', 'heat', TS[-1]) < 1e-6,
      f"light loss ends with {nl[-1]:.0f} kept turns, frozen from t = 320 on, against {sync_end:.0f} for sync alone")

# G3 with heavy loss it is close to plain sync
nh = mean('0.2', 'n', TS[-1])
check('G3', abs(nh / sync_end - 1) < 0.2 and mean('0.2', 'n', TS[-1]) == mean('0.2', 'n', '640'),
      f"heavy loss freezes with {nh:.0f}, within {abs(nh / sync_end - 1):.0%} of sync alone")

# F1 to F3 friction check (Dec 2; friction.py -> friction_results.json): no hidden loss in the code
F = json.load(open('friction_results.json'))
check('F1', F['clean']['max_rel_drift'] < 1e-4 and F['pair20']['max_rel_drift'] < 3e-3
      and 3 < F['pair20']['max_rel_drift'] / F['pair20_half_step']['max_rel_drift'] < 5,
      f"with no loss the step keeps the total cost to {F['clean']['max_rel_drift']:.0e} on a calm net and "
      f"{F['pair20']['max_rel_drift']:.0e} with particles, and halving the step cuts that four times: a step-size wobble, not a leak")
check('F2', F['count_read_only'] and F['reverse']['max_theta_error'] < 1e-10 and F['reverse']['end_x'] == F['reverse']['start_x'],
      f"counting particles changes nothing, and a pushed run reversed comes home to cell {F['reverse']['end_x']:.0f} "
      f"with turns off by {F['reverse']['max_theta_error']:.0e}: nothing was lost")
near = [r[2] for r in F['push']]
check('F3', near[0] > 0.3 and min(near[:5]) < 0.01,
      f"the push leaves as ripples: the share of motion near the particles falls from {near[0]:.0%} to {min(near[:5]):.1%} by t = 40")

# L1 live: momentum is the log reading its last two steps
rng = np.random.default_rng(0)
th0 = rng.uniform(-3, 3, (32, 32))
th, w, traj = th0.copy(), np.zeros_like(th0), [th0.copy()]
for k in range(100):
    th, w, _ = run(th, w, 0.0, DT)
    traj.append(th.copy())
a_, b_ = traj[0], traj[1]
for k in range(1, 100):
    a_, b_ = b_, memory_step(b_, a_, 1.0)
err = float(np.abs(b_ - traj[100]).max())
check('L1', err < 1e-8, f"theta_next = theta + (theta - theta_prev) + dt²·pull reproduces the momentum run to {err:.0e}")

print(f"\n{sum(results)} of {len(results)} pass")
if __name__ == '__main__':
    sys.exit(0 if all(results) else 1)
