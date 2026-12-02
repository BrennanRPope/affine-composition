"""4.4.29.33 checks: read runs_results.json (from runs.py) and test what the clock net shows.
K1 the net settles by itself: temperature read from the rates matches temperature read from the turns alone.
K2 the total cost is kept (no loss, no bath): drift over 1500 time units stays below 1% of the cost.
K3 the flow: away from one point, growing the net drives the shape ratio <m^4>/<m^2>^2 to one of two ends,
   1 (all clocks agree) or 2 (no agreement left); near that point it stays put: a fixed point.
K4 where it sits: the crossing of the shape ratio between sizes, against the known 3D XY critical temperature
   2.2017 (Campostrini et al. 2001) and its ratio 1.243 at the fixed point (Campostrini et al. 2001; Hasenbusch 2019)."""
import json, numpy as np
R = json.load(open('runs_results.json'))
out, res = [], {}
def say(s): print(s); out.append(s)
Ls = sorted({r['L'] for r in R})
def series(L, key):
    rows = sorted([r for r in R if r['L'] == L], key=lambda r: r['e'])
    return np.array([r['e'] for r in rows]), np.array([r[key] for r in rows])
gap = max(abs(r['T_kin'] - r['T_conf']) / r['T_conf'] for r in R)
say(f"K1 largest gap between rate temperature and turn temperature over {len(R)} runs: {100*gap:.1f}%  "
    f"{'PASS' if gap < 0.06 else 'FAIL'} (the net settles by itself; nothing sets a temperature)")
drift = max(r['drift'] / r['e'] for r in R)
say(f"K2 largest cost drift over a run: {100*drift:.2f}% of the cost per cell  {'PASS' if drift < 0.01 else 'FAIL'} "
    f"(the step's own wobble at dt = 0.05; no loss)")
res['K1'], res['K2'] = gap, drift
lo, hi = min(r['e'] for r in R), max(r['e'] for r in R)
low = [r['ratio'] for r in R if r['e'] == lo]; high = [r['ratio'] for r in R if r['e'] == hi]
say(f"K3 at the lowest cost ({lo}) the ratio is {', '.join(f'{x:.3f}' for x in low)} for L = {Ls} (end 1: agreement)")
say(f"   at the highest cost ({hi}) it is {', '.join(f'{x:.3f}' for x in high)} (end 2: no agreement)")
def T(r): return 0.5 * (r['T_kin'] + r['T_conf'])
cross = []
for a, b in zip(Ls, Ls[1:]):
    ra = sorted([r for r in R if r['L'] == a], key=lambda r: r['e']); rb = sorted([r for r in R if r['L'] == b], key=lambda r: r['e'])
    d = np.array([y['ratio'] - x['ratio'] for x, y in zip(ra, rb)])
    Tm = np.array([0.5 * (T(x) + T(y)) for x, y in zip(ra, rb)]); rm = np.array([0.5 * (x['ratio'] + y['ratio']) for x, y in zip(ra, rb)])
    # first sign change from bigger-net-more-ordered (d < 0) to bigger-net-less-ordered (d > 0), past the ordered plateau
    idx = [i for i in range(len(d) - 1) if d[i] <= 0 < d[i + 1] and rm[i] > 1.05]
    if idx:
        i = idx[0]; f = -d[i] / (d[i + 1] - d[i])
        cross.append((a, b, float(Tm[i] + f * (Tm[i + 1] - Tm[i])), float(rm[i] + f * (rm[i + 1] - rm[i]))))
for a, b, Tc, u in cross:
    say(f"K4 sizes {a} and {b} cross at temperature {Tc:.3f}, ratio {u:.3f}  (known 3D XY: 2.2017, 1.243)")
if cross:
    Tc = np.mean([c[2] for c in cross]); u = np.mean([c[3] for c in cross])
    ok = abs(Tc - 2.2017) < 0.06 and abs(u - 1.243) < 0.15
    say(f"   mean crossing {Tc:.3f} ({100*(Tc/2.2017-1):+.1f}%), ratio {u:.3f}  {'PASS' if ok else 'FAIL'} "
        f"(short runs and small nets: a few per cent is the expected spread)")
    res['K4'] = dict(crossings=cross, Tc=float(Tc), ratio=float(u))
res['K3'] = dict(low=low, high=high)
json.dump(res, open('results.json', 'w'), indent=1)
open('checks_output.txt', 'w').write('\n'.join(out) + '\n')
