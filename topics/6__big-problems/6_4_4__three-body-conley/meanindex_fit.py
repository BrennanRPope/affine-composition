"""DRAFT. Does the word predict the mean index?  Same test design as the period rule
(../6_4_2__three-body-word-formula/period_runs.py): fit on 4/5 of the orbits, test on the held-out 1/5, 5 folds, same seed.
Models:  letters only (Delta = c L);  letters + reversals;  a price per run length (Delta = sum_k c_k n_k);
and, for comparison, the period itself (Delta = c T*).  Then: is the held-out miss small enough to say anything about
the fractional part, which is where stability lives?  Writes meanindex_fit.json."""
import json, os, numpy as np
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__))

def runs(w):
    n = len(w); i0 = next((i for i in range(n) if w[i].isupper() != w[i - 1].isupper()), 0); u = w[i0:] + w[:i0]
    out, cur = [], 1
    for x, y in zip(u, u[1:]):
        if x.isupper() == y.isupper(): cur += 1
        else: out.append(cur); cur = 1
    out.append(cur); return out

KS = [1, 2, 3, 4, 5]
def feats(w):
    r = runs(w)
    return dict(L=len(w), R=len(r), n=[sum(1 for x in r if x == k) for k in KS] + [sum(1 for x in r if x > 5)])

if __name__ == '__main__':
    M = [r for r in json.load(open(os.path.join(HERE, 'meanindex.json'))) if r['passes']]
    # same fold split as the period rule: permutation of the 695 catalog rows, keep the ones present here
    ll = json.load(open(os.path.join(HERE, '..', '6_4_2__three-body-word-formula', 'data', 'li-liao-695.json')))
    pos = {o['cls']: i for i, o in enumerate(ll)}
    rng = np.random.default_rng(5); perm = rng.permutation(len(ll)); fold_of = {}
    for k, part in enumerate(np.array_split(perm, 5)):
        for i in part: fold_of[int(i)] = k
    F = [feats(r['word']) for r in M]
    y = np.array([r['Delta_exact'] for r in M]); Ts = np.array([r['Tstar'] for r in M])
    fold = np.array([fold_of[pos[r['cls']]] for r in M])
    models = {'letters only': lambda f, r: [f['L']],
              'letters + reversals': lambda f, r: [f['L'], f['R']],
              'price per run length': lambda f, r: f['n'],
              'period T* (not from the word)': lambda f, r: [r['Tstar']],
              'run prices + period': lambda f, r: f['n'] + [r['Tstar']]}
    out = dict(n=len(M), gap_parity=dict(Counter(r['gap_int'] % 2 for r in M)))
    for nm, fn in models.items():
        X = np.array([fn(f, r) for f, r in zip(F, M)], float); pred = np.zeros_like(y)
        for k in range(5):
            te = fold == k; w = np.linalg.lstsq(X[~te], y[~te], rcond=None)[0]; pred[te] = X[te] @ w
        res = y - pred; w = np.linalg.lstsq(X, y, rcond=None)[0]
        out[nm] = dict(coeffs=w.tolist(), heldout_abs_sd=float(np.std(res)), heldout_rel_sd=float(np.std(res / y)),
                       heldout_rel_sd_of_period_rule=0.00285,
                       heldout_max_abs=float(np.max(np.abs(res))), within_half=float(np.mean(np.abs(res) < 0.5)),
                       within_tenth=float(np.mean(np.abs(res) < 0.1)), res=res.tolist(), pred=pred.tolist())
    # per-letter and per-run views
    out['Delta_per_letter'] = dict(mean=float(np.mean(y / np.array([f['L'] for f in F]))),
                                   sd=float(np.std(y / np.array([f['L'] for f in F]))))
    # does the run model know the fractional part? compare predicted and true Delta mod 2 on the stable orbits
    pr = np.array(out['price per run length']['pred'])
    ee = np.array([r['klass'] == 'E-E' for r in M])
    dfrac = ((y - pr + 1) % 2) - 1
    out['stable_fraction_miss_sd'] = float(np.std(dfrac[ee])); out['n_stable'] = int(ee.sum())
    out['uniform_miss_sd'] = float(2 / np.sqrt(12))
    json.dump(out, open(os.path.join(HERE, 'meanindex_fit.json'), 'w'))
    print('orbits', out['n'], 'gap parity', out['gap_parity'])
    for nm in models:
        o = out[nm]; print('%-32s coeffs %s  held-out sd %.3f (rel %.2f%%), max %.2f, within 0.5: %.0f%%'
                           % (nm, np.round(o['coeffs'], 3), o['heldout_abs_sd'], 100 * o['heldout_rel_sd'],
                              o['heldout_max_abs'], 100 * o['within_half']))
    print('Delta per letter', out['Delta_per_letter'])
    print('stable orbits: miss of Delta mod 2, sd %.3f (a blind guess gives %.3f)' % (out['stable_fraction_miss_sd'], out['uniform_miss_sd']))
