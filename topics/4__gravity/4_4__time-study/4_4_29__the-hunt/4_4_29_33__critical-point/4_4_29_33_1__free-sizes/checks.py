"""Checks for 4.4.29.33.1 (free clock sizes). Reads runs_results.json and vortex_profile.json,
writes checks_output.txt and results.json."""
import json, numpy as np
R = json.load(open('runs_results.json')); V = json.load(open('vortex_profile.json'))
out, res, ok_all = [], {}, True
def say(s): out.append(s); print(s)
def check(name, ok, text):
    global ok_all; ok_all &= bool(ok); say(f"{name} {'PASS' if ok else 'FAIL'}: {text}"); res[name] = bool(ok)

b0, a0 = R['F1']['0.0']; b5, a5 = R['F1']['0.5']
check('F1', a0 < 1e-20 and a5 > 0.1,
      f"sizes free with the sync cost alone: share of energy in short waves {b0:.1e} -> {a0:.1e} (stays empty: the net is "
      f"linear and never settles, so no temperature, no critical point, nothing binds); control with a size-holding cost: "
      f"{b5:.1e} -> {a5:.2f}. Ruled out.")
f2 = R['F2']
check('F2', f2['fair_log'] < 1e-9 and f2['fair_sym'] < 1e-9 and f2['split'] < 1e-9 and f2['dip_end'] < 1e-9,
      f"costs fair to every shared multiplication: unchanged under psi -> c psi ({f2['fair_log']:.0e}, {f2['fair_sym']:.0e}); "
      f"log-ratio cost = size part + turn part to {f2['split']:.0e}; a vortex's dipped core (size spread "
      f"{f2['dip_start']:.2f} in log size) relaxes to uniform size ({f2['dip_end']:.0e}). The core stays a point. Ruled out.")
F3 = R['F3']; lam = np.array([float(k) for k in F3]); rh = np.array([F3[k]['r_half'] for k in F3])
small = lam <= 0.2; c = rh[small] * np.sqrt(lam[small])
check('F3', c.max() / c.min() < 1.05 and rh[lam >= 2].max() <= 1.0,
      f"borrowed size-holding cost lam/4 (|psi|^2-1)^2: core radius where |psi|^2 = 1/2 is "
      f"{', '.join(f'{r:.2f}' for r in rh)} cells for lam = {', '.join(f'{l:g}' for l in lam)}; "
      f"radius x sqrt(lam) = {c.min():.2f}-{c.max():.2f} for lam <= 0.2 (width = {c.mean():.2f}/sqrt(lam), set by the knob); "
      f"lam >= 2 gives a core under one cell. Forced fit.")
res['F3_const'] = float(c.mean())
F4 = R['F4']; Ls = sorted({r['L'] for r in F4})
def row(L, T): return next(r for r in F4 if r['L'] == L and abs(r['T'] - T) < 1e-9)
tc_ok = all(row(L, 1.0)['ratio'] < 1.25 and row(L, 1.3)['ratio'] > 1.5 for L in Ls)
xmax = max(r['xi_size'] for r in F4)
check('F4', xmax < 4 and all(row(L, 1.3)['xi_size'] < 1.0 for L in Ls) and tc_ok,
      f"at temperature (lam = 0.5): agreement ratio runs from ~1 at T = 0.6 to "
      f"{', '.join(f'{row(L, 1.3)['ratio']:.2f}' for L in Ls)} at T = 1.3 for {', '.join(f'{L}^3' for L in Ls)}, so the "
      f"critical point sits near T = 1.1; size ripples reach at most {xmax:.2f} cells (largest just below it, "
      f"growing with the box there: the critical point's wide correlations, not a wider core) and under one cell above it.")
T6 = next(v for v in V if abs(v['T'] - 0.6) < 1e-9); hot = [v for v in V if v['T'] >= 1.0]
check('F5', T6['core_fraction'] < 0.1 and T6['profile'][1] > 0.9 and min(v['core_fraction'] for v in hot) > 0.6,
      f"kept turns at temperature: share of cells touching one goes "
      f"{', '.join(f'{v['core_fraction']:.2f}' for v in V)} for T = {', '.join(f'{v['T']:g}' for v in V)}; "
      f"at T = 0.6 the size at a core is {T6['profile'][0]:.2f} of the mean and back to {T6['profile'][1]:.2f} one cell "
      f"out. Near the critical point the turns don't widen, they multiply until they touch most cells.")
say(f"ALL {'PASS' if ok_all else 'FAIL'}")
open('checks_output.txt', 'w').write('\n'.join(out) + '\n')
json.dump(res, open('results.json', 'w'), indent=1)
