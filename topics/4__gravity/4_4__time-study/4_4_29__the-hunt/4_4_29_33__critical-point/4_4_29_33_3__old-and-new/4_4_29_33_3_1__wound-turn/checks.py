"""4.4.29.33.3.1 checks: does a warm, lossless 3D clock net carry a wound pair of kept turns past the old 12-cell floor?
Reads runs_results.json (runs.py), control_results.json (control.py) and miss_small_box_log.txt; runs nothing new.
W1 cold control: a pair wound round the 96 x 96 x 8 box, 16 cells apart (past the 12-cell floor of C75), settled and
   released with no heat, stays exactly where it is for 600 time units: the floor holds here.
W2 warm (heat 0.5, about a quarter of the 3D point 2.2018): the same pair meets within 100 time units and stays gone.
W3 warmer (heat 1.0): the pair meets too; afterwards the band reads no more than the noise of a net with no pair.
W4 balanced (48 apart, half the box, so the pulls cancel) at heat 1.0: the lines close in on each other and meet within
   700 time units, the pair's middle staying put while they close.
W5 a miss kept: at heat 1.5 the band measure is swamped; a net with no pair at all reads a band about 10 wide, the same
   as the paired run, so that run says nothing either way.
W6 a miss kept: in the first box (36 cells a side) even the cold pair 14 apart met within 50 time units: that box is
   too small to have a floor at all, which is why the box was widened."""
import json, re, numpy as np
T3 = 2.2018                      # 3D cubic critical point (Campostrini et al. 2001)
R = {(r['d'], r['heat0']): r['rows'] for r in json.load(open('runs_results.json'))['runs']}
C = json.load(open('control_results.json'))
out, res, npass = [], {}, 0
def say(s): print(s); out.append(s)
def check(name, ok, text, **kw):
    global npass
    npass += ok; res[name] = dict(ok=bool(ok), **kw); say(f"{name} {text}  {'PASS' if ok else 'FAIL'}")
def met(rows): return next((x['t'] for x in rows if x['paired'] < 0.5), None)
cold = R[(16, 0.0)]
check('W1', all(x['width'] == 16 and x['paired'] == 1 for x in cold),
      f"cold pair 16 apart: band width {min(x['width'] for x in cold):.0f} to {max(x['width'] for x in cold):.0f} in every slice for {cold[-1]['t']:.0f} time units",
      t_end=cold[-1]['t'])
w5 = R[(16, 0.5)]; t5 = met(w5); after5 = [x for x in w5 if x['t'] >= t5]
check('W2', t5 is not None and t5 <= 100 and all(x['paired'] == 0 for x in after5),
      f"heat {w5[-1]['heat']:.2f} ({w5[-1]['heat']/T3:.2f} of the 3D point): pair 16 apart met at t = {t5:.0f}, no band left in any slice to t = {w5[-1]['t']:.0f}",
      met_at=t5, heat=w5[-1]['heat'])
w1 = R[(16, 1.0)]; t1 = met(w1); after1 = np.mean([x['paired'] for x in w1 if x['t'] > t1 + 50])
noise1 = np.mean([x['paired'] for x in C['1.0'] if x['t'] > 0])
check('W3', t1 is not None and t1 <= 100 and after1 <= noise1 + 0.15,
      f"heat {w1[-1]['heat']:.2f}: pair 16 apart met at t = {t1:.0f}; afterwards {after1:.2f} of slices show a band, a net with no pair shows {noise1:.2f}",
      met_at=t1, after=after1, noise=noise1)
b = R[(48, 1.0)]; tb = met(b); before = [x for x in b if x['t'] < tb]
drift = max(abs(x['mid'] - 48) for x in before)
check('W4', tb is not None and tb <= 700 and drift <= 5 and before[-1]['width'] < 0.5 * before[0]['width'],
      f"balanced pair 48 apart at heat 1.0: width {before[0]['width']:.0f} -> {before[-1]['width']:.0f}, met at t = {tb:.0f}; middle within {drift:.1f} cells of 48 while closing",
      met_at=tb, drift=drift)
h = R[(16, 1.5)]; wh = np.median([x['width'] for x in h if x['t'] >= 200]); wn = np.median([x['width'] for x in C['1.5'] if x['t'] >= 20])
check('W5', wn >= 8 and abs(wh - wn) <= 4,
      f"miss kept: at heat {h[-1]['heat']:.2f} the paired run reads a band {wh:.0f} wide, a net with no pair reads {wn:.0f}: the measure is noise there",
      paired=wh, nopair=wn)
log = open('miss_small_box_log.txt').read()
m0 = re.search(r'd=14 heat0=0\.0:.*met at ([\d.]+)', log); t0 = float(m0.group(1)) if m0 else None
check('W6', t0 is not None and t0 <= 50,
      f"miss kept: in the 36-cell box the cold pair 14 apart met at t = {t0:.0f}: no floor in a box that small", met_at=t0)
say(f"{npass} of 6 pass")
json.dump(res, open('results.json', 'w'), indent=1)
open('checks_output.txt', 'w').write('\n'.join(out) + '\n')
