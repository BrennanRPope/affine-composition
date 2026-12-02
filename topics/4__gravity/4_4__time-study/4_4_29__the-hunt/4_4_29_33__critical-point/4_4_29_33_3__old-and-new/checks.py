"""4.4.29.33.3 checks: put the earlier clock-net runs (6.2.9.3.1, Dec 1 to 2) beside today's (4.4.29.33, 4.4.29.34.2)
and test what the comparison claims. Reads saved results only; runs nothing new.
O1 same experiment, two names: the old lossless 2D run from random turns at rest (6.2.9.3.1 G1) settles at the same
   heat as today's 2D no-shared-zero start (4.4.29.34.2 H3).
O2 that heat is on the hot side of the 2D net's own point (0.893, Hasenbusch 2005), and the old lossless count of kept
   turns never falls: no freeze without loss.
O3 with light loss the count is swept out as the heat falls through the 2D point, then freezes once the heat is gone,
   leaving stuck kept turns.
O4 today's lossless 3D runs from the same start sit just below the 3D point (2.2018) and their kept-turn density stays
   level for the whole run: no freeze.
O5 a cooler lossless 3D start (turns spread over half a turn) keeps few kept turns, still level: sparse, not frozen.
O7 (runs.py) the level 3D counts are not a frozen set: of the faces carrying a kept turn at t = 300, the share still
   carrying the same one falls to the chance level within 20 time units; and cooled with loss the 3D net keeps none.
O6 where the old runs and today's sit against each net's own critical point (the map in the figure)."""
import json, numpy as np
OLD = '../../../../../6__big-problems/6_2_9__granularity-dial/6_2_9_3__particles-on-dial/6_2_9_3_1__with-momentum/runs_results.json'
HOT = '../../4_4_29_34__masses/4_4_29_34_2__how-hot/'
T2, T3 = 0.893, 2.2018      # known points: 2D (Hasenbusch 2005), 3D cubic (Campostrini et al. 2001)
old = json.load(open(OLD)); hot_runs = json.load(open(HOT + 'runs_results.json'))['runs']
hot = json.load(open(HOT + 'results.json')); cp = json.load(open('../results.json'))
out, res = [], {}
def say(s): print(s); out.append(s)
times = old['times']
def gas(g, key): return np.array([np.mean([old['gas'][g][s][key][str(t)] for s in old['gas'][g]]) for t in times])
h0, n0 = gas('0.0', 'heat'), gas('0.0', 'n')
h2, n2 = gas('0.02', 'heat'), gas('0.02', 'n')
h20, n20 = gas('0.2', 'heat'), gas('0.2', 'n')
T2new = [r for r in hot['H3'] if r['d'] == 2][0]['T']
gap = abs(h0[-1] - T2new) / T2new
say(f"O1 old 2D lossless run (225², 4 seeds) settles at heat {h0[-1]:.3f}; today's 2D no-shared-zero start (128²) at {T2new:.3f}: "
    f"{100*gap:.1f}% apart  {'PASS' if gap < 0.02 else 'FAIL'} (the same experiment under two names)")
late = n0[times.index(160):].mean() / n0[times.index(10):times.index(160)].mean()
say(f"O2 that heat is {h0[-1]/T2:.2f} times the 2D point {T2} (hot side); kept turns per cell {n0[-1]/old['L']**2:.3f}, "
    f"late/early count {late:.3f}  {'PASS' if h0[-1] > T2 and abs(late-1) < 0.05 else 'FAIL'} (no loss: it never freezes)")
above = [t for t, h in zip(times, h2) if h > T2]; below = [t for t, h in zip(times, h2) if h < T2]
t_in, t_out = above[-1], below[0]
swept = 1 - n2[times.index(times[times.index(t_out) + 1])] / n2[0]
frozen = [t for t, h in zip(times, h2) if h < 0.01]
fz = n2[times.index(frozen[0]):]
say(f"O3 loss 0.02: heat passes the 2D point between t = {t_in} and {t_out}; by the next record {100*swept:.1f}% of the starting "
    f"kept turns are gone; heat below 0.01 from t = {frozen[0]}, count then stays at {fz[0]:.1f} to the end")
say(f"   loss 0.2 (cools fast, heat below the point by t = {[t for t,h in zip(times,h20) if h<T2][0]}): freezes at {n20[-1]:.1f}  "
    f"{'PASS' if swept > 0.9 and np.ptp(fz) == 0 and fz[0] > 0 and n20[-1] > fz[0] else 'FAIL'} (loss cools it through the point; cold, the rest are stuck)")
res.update(O1=[float(h0[-1]), T2new], O2=float(late), O3=[t_in, t_out, float(swept), float(fz[0]), float(n20[-1])])
lev, Ts = [], []
for r in hot_runs:
    if r['A'] != 1.0: continue
    rows = [x for x in r['rows'] if x['t'] >= 500]
    v = np.array([x['vort'] for x in rows]); half = len(v) // 2
    lev.append(v[half:].mean() / v[:half].mean()); Ts.append(np.mean([x['T'] for x in rows]))
dens = np.mean([x['vort'] for r in hot_runs if r['A'] == 1.0 for x in r['rows'] if x['t'] >= 500])
okT = all(abs(t / T3 - 0.98) < 0.02 for t in Ts)
say(f"O4 today's lossless 3D runs (24³, 24³, 32³) from no shared zero: temperature {', '.join(f'{t:.3f}' for t in Ts)} "
    f"({100*(np.mean(Ts)/T3-1):+.1f}% from the 3D point); kept-turn density {dens:.3f} per face, last half / first half "
    f"{', '.join(f'{x:.3f}' for x in lev)}  {'PASS' if okT and all(abs(x-1) < 0.05 for x in lev) else 'FAIL'} (no loss: the count holds level)")
r5 = [r for r in hot_runs if r['A'] == 0.5][0]; rows = [x for x in r5['rows'] if x['t'] >= 100]
v5 = np.array([x['vort'] for x in rows]); half = len(v5) // 2; lev5 = v5[half:].mean() / v5[:half].mean()
T5 = np.mean([x['T'] for x in rows])
say(f"O5 cooler 3D start (turns spread over half a turn): temperature {T5:.3f} ({T5/T3:.2f} of the point), density "
    f"{v5.mean():.4f} per face, last half / first half {lev5:.3f}  {'PASS' if v5.mean() > 0 and abs(lev5-1) < 0.15 else 'FAIL'} "
    f"(few kept turns, level: sparse; O7 tests whether they are frozen)")
res.update(O4=dict(T=[float(t) for t in Ts], dens=float(dens), level=[float(x) for x in lev]),
           O5=dict(T=float(T5), dens=float(v5.mean()), level=float(lev5)))
R7 = json.load(open('runs_results.json'))['runs']
okay = True
for r in R7:
    if r['gamma'] == 0:
        chance = r['density'] / 2
        ok = r['keep_20'] < 2 * chance and r['keep_100'] < 2 * chance; okay &= ok
        say(f"O7 lossless 3D, turns over {'a full' if r['A'] == 1 else 'half a'} turn (T = {r['T']:.2f}, density {r['density']:.4f}): share of the "
            f"t = 300 kept turns still in place after 1, 5, 20, 100 time units: {r['keep_1']:.3f}, {r['keep_5']:.3f}, "
            f"{r['keep_20']:.3f}, {r['keep_100']:.3f} (chance {chance:.4f}; frozen would be 1)")
    else:
        okay &= r['density'] == 0
        say(f"   with loss {r['gamma']} the 3D net is cold by t = 300 (T = {r['T']:.1e}) and keeps {r['density']:.0%} of faces pierced: "
            f"its loops shrank away, where the 2D net kept stuck pairs")
say(f"   {'PASS' if okay else 'FAIL'} (warm: made and unmade, none lasts; cold: none left in 3D)")
res['O7'] = R7
MAP = [('old: sync alone, 2D (C75)', 0.0, 'old'), ('old: loss 0.2, 2D, frozen', 0.0, 'old'),
       ('old: loss 0.02, 2D, frozen', 0.0, 'old'), ('old: no loss, 2D, boils', h0[-1] / T2, 'old'),
       ('today: no shared zero, 2D', T2new / T2, 'new'), ('today: no shared zero, 3D cubic', np.mean(Ts) / T3, 'new'),
       ('today: turns over half a turn, 3D', T5 / T3, 'new'), ('today: point found, 3D cubic', cp['K4']['Tc'] / T3, 'new'),
       ('today: random 3D net (C93)', 1 - 0.125, 'new'), ('today: sparse random 3D net (C93)', 1.48, 'new')]
say("O6 where each run sits, as a share of its own net's critical point:")
for name, x, _ in MAP: say(f"   {x:5.2f}  {name}")
res['O6'] = [[n, float(x), k] for n, x, k in MAP]
p = sum(s.endswith(')') and 'PASS' in s for s in out); f = sum('FAIL' in s for s in out)
say(f"{p} of {p+f} checks pass")
open('checks_output.txt', 'w').write('\n'.join(out) + '\n')
json.dump(res, open('results.json', 'w'), indent=1)
