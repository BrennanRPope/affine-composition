"""Checks for 6.2.9.3: read runs_results.json, plus small live checks. Well under a second."""
import json, sys
import numpy as np
sys.path.insert(0, '.')
from particles import charges, view, enclosed, pair

R = json.load(open('runs_results.json'))
L, G = R['L'], R['gas']
TS = [str(t) for t in R['times']]
results = []


def check(name, ok, msg):
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'} {name}: {msg}")


def mean_n(T):
    return np.mean([r['n'][T] for r in G.values()])


# R1 rule-it-out: a coarse view keeps a region's kept turn exactly, away from its edge
far = sum(e['far'] for r in G.values() for t in r['edge'].values() for e in t.values())
far_bad = sum(e['far_bad'] for r in G.values() for t in r['edge'].values() for e in t.values())
check('R1', far > 5000 and far_bad == 0,
      f"{far} coarse cells with no kept turn within half a block of their edge: {far_bad} read wrongly")

# R2 the only misreads are kept turns sitting near the edge (the block smears them)
near = sum(e['near'] for r in G.values() for t in r['edge'].values() for e in t.values())
near_bad = sum(e['near_bad'] for r in G.values() for t in r['edge'].values() for e in t.values())
check('R2', near_bad > 0, f"{near_bad} of {near} cells with a kept turn within half a block of the edge read wrongly "
      f"({near_bad / near:.0%})")

# D1 what is seen depends only on block size over spacing: one curve
xs, ys = [], []
for r in G.values():
    for T in TS:
        n = r['n'][T]
        for b, v in r['view'][T].items():
            xs.append(int(b) * np.sqrt(n) / L)
            ys.append(v['n'] / n)
xs, ys = np.array(xs), np.array(ys)
edges = np.array([0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 8.0])
med = [np.median(ys[(xs >= a) & (xs < b)]) for a, b in zip(edges[:-1], edges[1:])]
spread = [np.percentile(ys[(xs >= a) & (xs < b)], 90) - np.percentile(ys[(xs >= a) & (xs < b)], 10)
          for a, b in zip(edges[:-1], edges[1:])]
check('D1', all(np.diff(med) < 0) and med[0] > 0.9 and med[-1] < 0.25 and max(spread) < 0.45,
      f"share seen by block/spacing bin {[round(float(m), 2) for m in med]}, falling smoothly, "
      f"10–90% spread at most {max(spread):.2f}")

# F1 the finest net freezes: it stops losing kept turns
n40, n80, n1280, n2560 = (mean_n(t) for t in ('40', '80', '1280', '2560'))
check('F1', (n40 - n80) / n40 > 0.2 and (n1280 - n2560) / n1280 < 0.05,
      f"kept turns fall {(n40 - n80) / n40:.0%} from t = 40 to 80 but {(n1280 - n2560) / n1280:.1%} "
      f"from 1280 to 2560 (mean {n2560:.0f} left in {L}×{L})")

# P1 the grain holds a pair apart by a fixed number of cells, at every grain
pin = {}
for b, c, t in R['pin']:
    pin.setdefault(b, {})[c] = t
reach = {b: max([c for c, t in d.items() if t is not None and np.isfinite(t)], default=0) for b, d in pin.items()}
held = {b: min([c for c, t in d.items() if t is None or not np.isfinite(t)], default=99) for b, d in pin.items()}
check('P1', all(reach[b] < held[b] for b in pin) and held[1] == held[3] and 0 <= held[5] - held[1] <= 2,
      f"pairs meet up to {reach} cells apart and are held from {held} cells (grain b: cells of b; "
      f"at b = 5 the box is only {L // 5} cells across and the pair's images pull it on)")

# E1 a coarse engine is the finest net in bigger cells: count at t = fine count at t / b^2, over b^2
last = str(R['times'][-1])
lt, ln = np.log(R['times']), np.log([mean_n(T) for T in TS])
pred = {b: np.exp(np.interp(np.log(int(last) / int(b) ** 2), lt, ln)) / int(b) ** 2 for b in ('3', '5', '9')}
got = {b: np.mean([r['engine'][b][last] for r in G.values()]) for b in ('3', '5', '9')}
tol = {'3': 0.2, '5': 0.2, '9': 0.4}
check('E1', all(abs(got[b] / pred[b] - 1) < tol[b] for b in got) and got['3'] < n2560,
      f"at t = {last} the engines hold " + ", ".join(f"{got[b]:.1f} (cells of {b}; predicted {pred[b]:.1f})"
                                                       for b in got) + f", against {n2560:.0f} in the finest net")

# A1 own turns or a shared tick: the same count
et = R['every_turn']
diff = max(abs(np.mean([et[s][T] for s in et]) / np.mean([G[s]['n'][T] for s in et]) - 1) for T in ('40', '160', '640'))
check('A1', diff < 0.15, f"cells on their own turns vs all at once: counts differ by at most {diff:.0%}")

# L1 live: a +/- pair is seen at every grain, and the coarse count equals the fine sum inside
ok = True
for b in (1, 3, 5, 9):
    th = pair(225, b, 45)
    q = charges(th)
    ok &= sorted(q[q != 0].tolist()) == [-1, 1]
fine = pair(225, 1, 45)
for b in (3, 5, 9):
    v, _ = view(fine, b)
    ok &= bool((charges(v) == enclosed(charges(fine), b)).all())
check('L1', ok, "a +1/−1 pair 45 cells apart reads +1 and −1 at grains 1, 3, 5, 9, and each coarse view of it "
      "matches the fine count inside every block")

print(f"\n{sum(results)} of {len(results)} pass")
if __name__ == '__main__':
    sys.exit(0 if all(results) else 1)
