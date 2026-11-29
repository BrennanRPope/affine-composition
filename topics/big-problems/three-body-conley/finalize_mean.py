"""DRAFT. Turn meanindex.jsonl (one orbit per line, from meanindex.py) into meanindex.json: adds the exact fractional
part from the monodromy (mean_hat, cz.json) and the whole-number part from the estimate.  meanindex.py calls this at
the end; it can also be run by itself on a partial file."""
import json, os, numpy as np
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__))

def finalize(quiet=False):
    czd = {r['cls']: r for r in json.load(open(os.path.join(HERE, 'cz.json')))}
    rows = [json.loads(l) for l in open(os.path.join(HERE, 'meanindex.jsonl'))]
    out = [r for r in rows if 'failed' not in r]
    for r in out:
        c = czd[r['cls']]; r['mean_hat'] = c['mean_hat']; r['gap'] = r['Delta'] - c['mean_hat']
        r['gap_int'] = int(round(r['gap'])); r['gap_err'] = abs(r['gap'] - round(r['gap']))
        r['Delta_exact'] = c['mean_hat'] + r['gap_int']; r['robust'] = bool(c['rel_pal'] < 1e-6)
        r['passes'] = bool(r['gap_err'] < 0.25 and r['gap_int'] % 2 == 0)   # parity law: the whole-number part is even
    json.dump(out, open(os.path.join(HERE, 'meanindex.json'), 'w'))
    if not quiet:
        g = np.array([r['gap_err'] for r in out]); rb = np.array([r['robust'] for r in out])
        print(len(out), 'orbits,', len(rows) - len(out), 'failed; integer check: median err %.2e, within 0.25: %d of %d '
              '(well-converged orbits: %d of %d)' % (np.median(g), (g < 0.25).sum(), len(g), (g[rb] < 0.25).sum(), rb.sum()))
        print('gap parity', dict(Counter(r['gap_int'] % 2 for r in out if r['gap_err'] < 0.25)),
              '; pass both (within 0.25 and even): %d' % sum(r['passes'] for r in out))
    return out

if __name__ == '__main__':
    finalize()
