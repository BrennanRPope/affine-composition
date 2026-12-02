"""4.4.29.33.3.1.1 checks: do tangles that gain and lose threads, sliding or rolling, let a wound kept turn last?
Reads runs_none.json, runs_slide.json, runs_roll.json, runs_long.json (thread_runs.py) and the parent page's
runs_results.json (the wound-turn baseline, no threads); runs the rule tests in test_rules.py. Nothing else is run.
S0 the hand-added rule does what it says (test_rules.py, written before the runs): 9 of 9.
S1 with threads off the code gives back the wound-turn baseline (same seed, same widths, same heat).
S2 cold: with threads, sliding or rolling, the pair 16 apart is still stuck: threads don't unstick a cold kept turn.
S3 sliding barely changes the warm runs: every pair still meets, within about 1.5 times the baseline's time (+30 at most).
S4 rolling slows the pair 16 apart: it meets, but at least twice as late as the baseline.
S5 rolling, balanced pair (48 apart), run to t = 3000: it outlasts the baseline more than twice over, and the line says whether it ever meets.
S6 threads per tangle: a level with wander, not a runaway; rolling carries more than sliding (its trail).
S7 the hand-added rule doesn't keep the cost: cutting and mending links leaks energy, and the warm net cools a little."""
import json, subprocess, sys
import numpy as np
out, res, npass, N = [], {}, 0, 0
def say(s): print(s); out.append(s)
def check(name, ok, text, **kw):
    global npass, N
    N += 1; npass += bool(ok); res[name] = dict(ok=bool(ok), **kw); say(f"{name} {text}  {'PASS' if ok else 'FAIL'}")
def load(fn): return {(r['d'], r['heat0']): r['rows'] for r in json.load(open(fn))['runs']}
B = load('../runs_results.json'); NO = load('runs_none.json'); S = load('runs_slide.json'); R = load('runs_roll.json'); LG = load('runs_long.json')
def met(rows): return next((x['t'] for x in rows if x['paired'] < 0.5), None)
tr = subprocess.run([sys.executable, 'test_rules.py'], capture_output=True, text=True).stdout.strip().splitlines()[-1]
check('S0', tr == '9 of 9 pass', f"rule tests: {tr}")
nb = NO[(16, 0.5)]; bb = B[(16, 0.5)][:len(nb)]
same = all(a['width'] == b['width'] and a['paired'] == b['paired'] and abs(a['heat'] - b['heat']) < 1e-9 for a, b in zip(nb, bb))
check('S1', same and met(nb) == met(B[(16, 0.5)]), f"threads off: the first {nb[-1]['t']:.0f} time units match the wound-turn run row for row; met at t = {met(nb):.0f} both")
cold = [S[(16, 0.0)], R[(16, 0.0)]]
check('S2', all(all(x['width'] == 16 for x in r) for r in cold), f"cold pair 16 apart with threads: width 16 throughout, sliding and rolling, for {cold[0][-1]['t']:.0f} time units")
keys = [(16, 0.5), (16, 1.0), (48, 1.0)]
mb = {k: met(B[k]) for k in keys}; ms = {k: met(S[k]) for k in keys}; mr = {k: met(R[k]) for k in keys}
check('S3', all(ms[k] is not None and ms[k] <= max(1.5 * mb[k], mb[k] + 30) for k in keys),
      "sliding: met at " + ', '.join(f"{ms[k]:.0f} (baseline {mb[k]:.0f}) for d={k[0]}, heat {k[1]}" for k in keys), met={str(k): ms[k] for k in keys}, baseline={str(k): mb[k] for k in keys})
k16 = [(16, 0.5), (16, 1.0)]
check('S4', all(mr[k] is not None and mr[k] >= 2 * mb[k] for k in k16),
      "rolling: pair 16 apart met at " + ', '.join(f"{mr[k]:.0f} (baseline {mb[k]:.0f}) at heat {k[1]}" for k in k16), met={str(k): mr[k] for k in k16})
lg = LG[(48, 1.0)]; tl = met(lg)
w900 = next(x['width'] for x in lg if x['t'] >= 900)
say(f"   rolling balanced pair: width {lg[0]['width']:.0f} at t = 0, {w900:.0f} at t = 900, " + (f"met at t = {tl:.0f}" if tl else f"still {lg[-1]['width']:.0f} apart at t = {lg[-1]['t']:.0f}") + f" (baseline met at {mb[(48, 1.0)]:.0f}; sliding at {ms[(48, 1.0)]:.0f})")
check('S5', lg[-1]['t'] >= 3000 and (tl is None or tl > 2 * mb[(48, 1.0)]),
      "rolling balanced pair outlasts the baseline more than twice over" + (f" but meets at t = {tl:.0f}" if tl else f" and has not met by t = {lg[-1]['t']:.0f}"), met_at=tl, t_end=lg[-1]['t'])
def tpc(rows):
    tm = met(rows)
    late = [x['threads'] / x['cores'] for x in rows if 100 <= x['t'] < tm and x['cores'] > 0]   # while the pair lives
    return float(np.mean(late)), float(np.std(late))
ss, rr = tpc(S[(48, 1.0)]), tpc(lg)
check('S6', ss[1] < ss[0] and rr[1] < rr[0] and rr[0] > ss[0],
      f"threads per core face, balanced pair at heat 1.0, from t = 100 until it meets: sliding {ss[0]:.2f} ± {ss[1]:.2f}, rolling {rr[0]:.2f} ± {rr[1]:.2f}", slide=ss, roll=rr)
def drift(rows): return rows[-1]['energy'] / rows[0]['energy'] - 1
dS, dR = drift(S[(48, 1.0)]), drift(lg)
check('S7', dS < -0.005 and dR < dS and abs(drift(nb)) < 0.005,
      f"energy over the balanced run: threads off {100*drift(nb):+.2f}% (100 time units), sliding {100*dS:+.1f}% (900), rolling {100*dR:+.1f}% (3000); heat {lg[1]['heat']:.2f} at t = 10 -> {lg[-1]['heat']:.2f} rolling",
      slide=dS, roll=dR)
say(f"{npass} of {N} pass")
json.dump(res, open('results.json', 'w'), indent=1)
open('checks_output.txt', 'w').write('\n'.join(out) + '\n')
