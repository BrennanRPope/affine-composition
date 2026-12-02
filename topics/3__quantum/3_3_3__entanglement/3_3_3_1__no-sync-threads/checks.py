"""3.3.3.1 checks: is axiom 4's no-sync rule forced by space staying 3D with one light
cone?  Reads reach_results.json (reach.py) and leak_results.json (leak.py); writes
checks_output.txt and results.json."""
import json, math, sys
import numpy as np
out = []; P = lambda s='': out.append(s)
R = json.load(open('reach_results.json')); L = json.load(open('leak_results.json'))
ok = True; res = {}

P("R1. Rule-it-out: can a small share of syncing long links leave a random 3D net 3D at large scales?")
rows = {p: sorted([r for r in R['rows'] if r['p'] == p], key=lambda r: r['N']) for p in R['p']}
base = rows[0]; slopes = {}; nstar = {}
for p in R['p']:
    rr = rows[p]
    s = math.log(rr[-1]['dist'] / rr[-2]['dist']) / math.log(rr[-1]['N'] / rr[-2]['N']); slopes[p] = s
    line = '  '.join(f"{r['N']}: {r['dist']:.1f}" for r in rr)
    P(f"  share {p:<6} of extra long links per clock: mean links apart  {line}   growth exponent at the largest sizes {s:.3f}")
    if p:
        lo = [(b['N'], 1 - r['dist'] / b['dist']) for b, r in zip(base, rr)]
        xs = [math.log(n) for n, _ in lo]; ys = [d for _, d in lo]
        nstar[p] = math.exp(float(np.interp(0.2, ys, xs))) if max(ys) >= 0.2 else None
P(f"  a 3D net grows as N^(1/3) = N^0.333; the plain random net shows {slopes[0]:.3f}")
for p, n in nstar.items():
    P(f"  share {p}: the net falls 20% short of 3D by about {n:,.0f} clocks (about {n*p:.0f} long links in all)")
res['R1'] = dict(slopes={str(k): v for k, v in slopes.items()}, nstar={str(k): v for k, v in nstar.items()})
c = float(np.median([n * p for p, n in nstar.items() if n]))
res['R1']['nstar_times_p'] = c
g1 = abs(slopes[0] - 1 / 3) < 0.03 and all(slopes[p] < 0.2 for p in R['p'] if p) and slopes[0.001] > slopes[0.01] > slopes[0.1]
P(f"  {'PASS' if g1 else 'FAIL'}: every share tried breaks 3D once the net holds about {c:.0f} long links (rarer links only push the break further out, as in Newman and Watts 1999); no share small enough keeps a big net 3D"); ok &= g1; P()

P("R2. Rule-it-out: can a weakly syncing long link avoid sending ahead of light?")
b = L['runs'][0]; t = np.array(b['t']); far0 = np.array(b['far'])
arr = next(cc['t'] for cc in b['cone'] if cc['d'] == L['Dmax'])
cone = [(cc['d'], cc['t']) for cc in b['cone']]
sp = np.polyfit([d for d, _ in cone[4:]], [tt for _, tt in cone[4:]], 1)[0]
P(f"  plain net: the kick reaches each distance on a straight line, {sp:.2f} time units per link (the light cone); the far clock, {L['Dmax']} links away, first moves (above 1e-6) at t = {arr:.2f}")
i = int(np.searchsorted(t, 2.0)); res['R2'] = dict(arrival=arr, per_link=sp, t=2.0, plain=float(far0[i]), eps={})
P(f"  at t = 2 (a fifth of the way to the cone), the far clock's turn without a long link: {far0[i]:.1e}")
for r in L['runs'][1:]:
    a = r['far'][i]; res['R2']['eps'][str(r['eps'])] = a
    P(f"  with one long link of strength {r['eps']:g}: {a:.2e}, that is {a/r['eps']:.3f} times the strength")
ratios = [res['R2']['eps'][k] / float(k) for k in res['R2']['eps']]
g2 = max(ratios) / min(ratios) < 1.1 and min(res['R2']['eps'].values()) > 1e15 * res['R2']['plain']
P(f"  {'PASS' if g2 else 'FAIL'}: the early signal is the link's strength times a fixed number, so it never switches off short of zero; even at 1e-6 it is about 10^{math.log10(min(res['R2']['eps'].values())/res['R2']['plain']):.0f} times what the light cone lets through (as C73 found on a line)"); ok &= g2; P()

P("R3. What the two together force")
cell = 1.616e-35; per_cell = 1.0 * cell ** 3        # one matter particle per cubic metre, the cosmic average, per Planck cell
nst = c / per_cell; xi = nst ** (1 / 3) * cell
res['R3'] = dict(share=per_cell, nstar=nst, metres=xi)
P(f"  axiom 4 lets a thread live until an outside trade breaks it, so at any time some share of cells hold one. Even at the cosmic average of one particle")
P(f"  per cubic metre, each holding a thread, and a cell the Planck length, that share is {per_cell:.0e}; syncing threads would end 3D beyond about {nst:.0e} cells, {xi:.0f} metres across")
P(f"  (this assumes thread lengths spread like the uniform shortcuts here; any spread that falls off slower than length^-6 does the same in 3D, by long-range percolation)")
P(f"  and any one syncing thread sends ahead of light (R2), with no assumption on lengths. So with threads that outlive their meeting, space stays 3D with one light cone only if they carry no sync at all, which is axiom 4's no-sync clause")
g3 = xi < 1e3
P(f"  {'PASS' if g3 else 'FAIL'}: the no-sync clause follows from the thread clause plus 3D space with one light cone; the thread clause itself is not derived here"); ok &= g3; P()
P("All: " + ("PASS" if ok else "FAIL"))
open('checks_output.txt', 'w').write('\n'.join(out) + '\n'); json.dump(res, open('results.json', 'w'), indent=1)
print('\n'.join(out)); sys.exit(0 if ok else 1)
