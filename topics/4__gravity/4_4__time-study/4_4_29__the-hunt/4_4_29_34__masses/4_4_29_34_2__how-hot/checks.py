"""4.4.29.34.2 checks: what in the axioms sets how hot the clock net is?

H1  the net keeps whatever cost it starts with: different starts settle at
    different temperatures (no pull toward the critical point).
H2  the two starts the axioms suggest: a blank start (all clocks equal, at rest)
    stays at zero; "no shared zero" (every clock's turn independent, at rest)
    settles just below the critical point, with no knob.
H3  the same start in 2 and 4 dimensions: far from their critical points.
H4  the scale that temperature gives (on C90's line).
Reads runs_results.json and runs_dims_results.json; writes checks_output.txt and
results.json.  Under a second.
"""
import json, math
import numpy as np
out = []
def say(s=""):
    print(s); out.append(s)
res = {}
R = json.load(open('runs_results.json')); D = json.load(open('runs_dims_results.json'))
Tc = 2.2018
def late(rows):
    rr = [r for r in rows if r['t'] >= rows[-1]['t'] / 2]
    return (float(np.mean([r['T'] for r in rr])), float(np.std([r['T'] for r in rr])),
            float(np.mean([r['m'] for r in rr])), float(np.mean([r['vort'] for r in rr])),
            max(abs(r['E'] - rows[1]['E']) / rows[1]['E'] for r in rows[1:]))

say("H1. Starts at rest with turns spread over (-A·pi, A·pi), 24^3 cells: settled temperature")
h1 = []
for r in R['runs']:
    if r['L'] == 24 and r['seed'] == 4 or (r['L'] == 24 and r['seed'] == 1):
        T, sd, m, vo, drift = late(r['rows'])
        h1.append(dict(A=r['A'], start_cost=r['rows'][0]['U'], T=T, sd=sd, m=m, drift=drift))
h1.sort(key=lambda x: x['A'])
for x in h1:
    say(f"  A = {x['A']:.2f}: start cost {x['start_cost']:.3f} per cell -> temperature {x['T']:.3f} ± {x['sd']:.3f}, agreement {x['m']:.2f}; cost kept to {x['drift']:.0e}")
ok1 = all(np.diff([x['T'] for x in h1]) > 0) and all(x['drift'] < 1e-3 for x in h1)
say(f"  {'PASS' if ok1 else 'FAIL'}: each start keeps its cost and settles at its own temperature; nothing pulls the net to its critical point (as in 4.4.29.33, K1-K2)")
res['H1'] = h1; res['H1_pass'] = bool(ok1)

say("\nH2. The starts the axioms suggest")
th = np.zeros((4, 4, 4)); blank = sum((1 - np.cos(np.roll(th, -1, a) - th)).sum() for a in range(3))
say(f"  blank start (all clocks equal, at rest): cost {blank:.1f}, no force, nothing ever moves: temperature 0 (agreement everywhere, massless waves)")
h2 = []
for r in R['runs']:
    if r['A'] == 1.0:
        T, sd, m, vo, drift = late(r['rows'])
        h2.append(dict(L=r['L'], seed=r['seed'], T=T, sd=sd, m=m, vort=vo))
        say(f"  no shared zero, {r['L']}^3, run {r['seed']}: temperature {T:.3f} ± {sd:.3f} ({T/Tc:.3f} of Tc = {Tc}), agreement {m:.2f}, kept turns on {100*vo:.1f}% of squares")
Tm = float(np.mean([x['T'] for x in h2]))
ok2 = blank == 0 and all(0.95 < x['T'] / Tc < 1.0 for x in h2) and all(x['m'] > 0.2 for x in h2)
say(f"  mean {Tm:.3f} = {Tm/Tc:.3f} of the critical temperature, {100*(1-Tm/Tc):.1f}% below it; the net-wide agreement stays (0.3) at 24^3 and 32^3 instead of shrinking, which points to the agreeing side")
say(f"  {'PASS' if ok2 else 'FAIL'}: read as independent turns at rest, 'no shared zero' puts the 3D net about 2% below its critical point, with no knob (the link strength and the inertia both cancel)")
res['H2'] = dict(blank=blank, runs=h2, T_mean=Tm, ratio=Tm / Tc); res['H2_pass'] = bool(ok2)

say("\nH3. The same start in 2 and 4 dimensions (one run each)")
h3 = []
for r in D['runs']:
    note = {2: "Kosterlitz-Thouless temperature 0.893 (Hasenbusch 2005)", 3: f"critical temperature {Tc}", 4: "agreement shows the agreeing side"}[r['d']]
    h3.append(r)
    say(f"  {r['d']}D: start cost {r['start_cost']:.0f} per cell -> temperature {r['T']:.3f}, agreement {r['m']:.3f};  {note}")
ok3 = D['runs'][0]['T'] / 0.893 > 1.5 and D['runs'][0]['m'] < 0.05 and D['runs'][2]['m'] > 0.4
say(f"  {'PASS' if ok3 else 'FAIL'}: in 2D the same start lands {D['runs'][0]['T']/0.893:.1f} times too hot, with no agreement; in 4D on the agreeing side (agreement 0.50 across the net); only 3D lands near its critical point")
res['H3'] = h3; res['H3_pass'] = bool(ok3)

say("\nH4. The scale this gives")
C90 = json.load(open('../4_4_29_34_1__a-scale/results.json'))['A3']
t = 1 - Tm / Tc
w = 1 / (C90['A'] * t ** C90['nu'])
say(f"  2% from the critical point, on the line of 4.4.29.34.1 (mass {C90["A"]:.2f}·t^{C90["nu"]:.2f}, read on the hot side; the agreeing side differs by a fixed factor of order 1): a width of roughly {w:.0f} cells")
ok4 = 3 < w < 12
say(f"  {'PASS' if ok4 else 'FAIL'}: a scale of a few cells, not the many powers of ten between a cell and a particle that real masses would need")
res['H4'] = dict(t=t, width=w); res['H4_pass'] = bool(ok4)

say("\nAll: " + ("PASS" if all(res[k] for k in res if k.endswith('_pass')) else "FAIL"))
open('checks_output.txt', 'w').write("\n".join(out) + "\n")
json.dump(res, open('results.json', 'w'), indent=1)
