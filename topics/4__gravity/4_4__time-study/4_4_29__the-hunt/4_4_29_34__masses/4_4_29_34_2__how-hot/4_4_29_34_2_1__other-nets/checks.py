"""4.4.29.34.2.1 checks: does the 3D near-miss of 4.4.29.34.2 hold on other nets?
Reads tc_results.json, tc_fine_results.json, settle_results.json (from tc.py,
tc_fine.py, settle.py) and the cubic runs of ../results.json.  Writes
checks_output.txt and results.json."""
import json, sys
import numpy as np
out = []; P = lambda s='': out.append(s)
tc = json.load(open('tc_results.json')); tf = json.load(open('tc_fine_results.json'))
st = json.load(open('settle_results.json')); parent = json.load(open('../results.json'))
TC_SC_LIT = 2.2018
Tc = {k: v['Tc'] for k, v in tc.items()}; Tc.update({k: v['Tc'] for k, v in tf.items()})
S = {}
for r in st: S.setdefault(r['name'], []).append(r)
def settled(nm): return float(np.mean([r['T'] for r in S[nm]]))
LABEL = {'sc': 'cubic grid (6 links)', 'bcc': 'body-centred grid (8)', 'fcc': 'face-centred grid (12)',
         'delaunay': 'random net, Delaunay (15.5, no knob)', 'rgg6': 'random net, links within a radius (6)',
         'rgg12': 'random net, links within a radius (12)', 'sw02': 'brain-like, 2% long links that sync',
         'sw10': 'brain-like, 10% long links that sync', 'cut10': 'brain-like, 10% long links as entanglement threads'}
ok = True; res = {'Tc': Tc, 'rows': {}}

P("G1. The measuring tool: each net's own critical temperature from where <m^4>/<m^2>^2 for 1000 and 8000 points cross")
e = Tc['sc'] / TC_SC_LIT - 1
P(f"  cubic grid control: {Tc['sc']:.3f} against the literature 2.2018 ({e:+.1%})")
def rstar(nm):
    if nm in tf: v = tf[nm]; return float(np.interp(v['Tc'], v['T'], v['R1000']))
    v = tc[nm]; return float(np.interp(v['Tc'], v['T2'], v['s2']['1000']['R']))
res['Rstar'] = {nm: rstar(nm) for nm in LABEL}
P(f"  (ratio at the crossing {res['Rstar']['sc']:.2f})")
for nm in ['bcc', 'fcc', 'delaunay', 'rgg6', 'rgg12', 'cut10', 'sw02', 'sw10']:
    P(f"  {LABEL[nm]}: {Tc[nm]:.3f}  (ratio at the crossing {res['Rstar'][nm]:.2f})")
g1 = abs(e) < 0.01 and all(Tc[k] for k in LABEL)
P(f"  {'PASS' if g1 else 'FAIL'}: the tool finds the cubic grid's known point to within 1%, so differences of a few per cent between nets are real"); ok &= g1; P()

P("G2. Started with no shared zero (random turns at rest), lossless: where each net settles, against its own critical point")
for nm in LABEL:
    T = settled(nm) if nm != 'sc' else parent['H2']['T_mean']
    ref = TC_SC_LIT if nm == 'sc' else Tc[nm]
    r = T / ref; res['rows'][nm] = dict(T=T, Tc=ref, ratio=r, links=float(S[nm][0]['links']), dim=float(S[nm][0]['dim']),
                                       share6=float(S[nm][0]['share6']), m=float(np.mean([x['m'] for x in S[nm]])))
    P(f"  {LABEL[nm]}: settles at {T:.3f}, {r:.3f} of its critical point ({r-1:+.1%}), agreement {res['rows'][nm]['m']:.2f}")
R = res['rows']
g2 = R['delaunay']['ratio'] < 0.9 and R['rgg6']['ratio'] > 1.2 and abs(R['sc']['ratio'] - 1) < 0.02
P(f"  {'PASS' if g2 else 'FAIL'}: the near-miss is the cubic grid's own. The random 3D net with no knob lands {1-R['delaunay']['ratio']:.0%} below its point; "
  f"a sparse random net lands {R['rgg6']['ratio']-1:.0%} above; the landings spread from {min(r['ratio'] for r in R.values()):.2f} to {max(r['ratio'] for r in R.values()):.2f} of the critical point, so no net shape is singled out"); ok &= g2; P()

P("G3. Brain-like nets: mostly short links plus a few long ones")
for nm in ['delaunay', 'sw02', 'sw10', 'cut10']:
    r = R[nm]
    P(f"  {LABEL[nm]}: growth exponent {r['dim']:.2f} (3 for a 3D net), {r['share6']:.0%} of the net within 6 links; critical point {r['Tc']:.2f}; settles {r['ratio']-1:+.1%}")
g3 = R['sw02']['dim'] > 3.5 and R['sw10']['dim'] > 4.5 and abs(R['cut10']['dim'] - R['delaunay']['dim']) < 0.1 \
     and R['sw10']['Tc'] > R['sw02']['Tc'] > R['delaunay']['Tc'] and abs(R['cut10']['ratio'] - R['delaunay']['ratio']) < 0.02
P(f"  {'PASS' if g3 else 'FAIL'}: long links that sync raise the critical point and stop the net looking 3D (2% of links already put "
  f"{R['sw02']['share6']:.0%} of it within 6 links); read as entanglement threads (axiom 4: no sync), the net stays 3D and lands where the plain random net does"); ok &= g3; P()
P("All: " + ("PASS" if ok else "FAIL"))
open('checks_output.txt', 'w').write('\n'.join(out) + '\n'); json.dump(res, open('results.json', 'w'), indent=1)
print('\n'.join(out)); sys.exit(0 if ok else 1)
