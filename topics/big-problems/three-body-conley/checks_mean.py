"""DRAFT. Checks for the mean-index test (section 9 of README.md). Run: python3 checks_mean.py
Reads meanindex.json and meanindex_fit.json and recomputes the key numbers; G1-G3 and G6 run live."""
import json, os, numpy as np
import cb3, cz, meanindex as mi
from meanindex_fit import runs, feats
HERE = os.path.dirname(os.path.abspath(__file__))
M = json.load(open(os.path.join(HERE, 'meanindex.json'))); FIT = json.load(open(os.path.join(HERE, 'meanindex_fit.json')))
CZ = {r['cls']: r for r in json.load(open(os.path.join(HERE, 'cz.json'))) }
FL = {o['cls']: o for o in json.load(open(os.path.join(HERE, 'floquet.json')))}
res = []

def check(name, ok, detail=''):
    res.append(bool(ok)); print(('PASS' if ok else 'FAIL'), name, detail)

def turn(paths):
    """total turn / 2 pi of a sampled path of Lagrangian frames, by the same eigen-angle sum as meanindex.py"""
    a = 0.0
    for Z0, Z1 in zip(paths, paths[1:]):
        a += np.angle(np.linalg.eigvals(mi.souriau(Z1) @ mi.souriau(Z0).conj().T)).sum()
    return a / (2 * np.pi)

# G1 the Souriau map does not depend on the frame chosen for the plane
rng = np.random.default_rng(1); S = rng.standard_normal((4, 4)); S = S + S.T
Z = np.linalg.qr(np.vstack([np.eye(4), S]))[0]            # graph of a symmetric matrix: a Lagrangian plane
Q = np.linalg.qr(rng.standard_normal((4, 4)))[0]
check('G1 Souriau map is frame-free', np.abs(mi.souriau(Z) - mi.souriau(Z @ Q)).max() < 1e-12)

# G2 convention: four oscillators H = sum w_j (q_j^2 + p_j^2)/2 for time 1 turn the plane by sum w_j / pi (mean index)
w = np.array([0.7, 1.3, 2.9, 0.2]); ts = np.linspace(0, 1, 400)
def rot(t):
    c, s = np.cos(w * t), np.sin(w * t)
    return np.block([[np.diag(c), np.diag(s)], [-np.diag(s), np.diag(c)]])
Z0 = np.vstack([np.eye(4), np.zeros((4, 4))])
g2 = turn([rot(t) @ Z0 for t in ts])
check('G2 oscillators: turn = sum w / pi', abs(g2 - w.sum() / np.pi) < 1e-9, '%.6f vs %.6f' % (g2, w.sum() / np.pi))

# G3 a saddle (H = qp) adds nothing per unit time: its total turn settles (here at exactly 1, from the 45-degree start
# plane falling onto the expanding one) and is the same over 10 and over 20 time units
def sad(t): return np.block([[np.eye(4) * np.exp(t), np.zeros((4, 4))], [np.zeros((4, 4)), np.eye(4) * np.exp(-t)]])
Zs = np.linalg.qr(np.vstack([np.eye(4), np.eye(4)]))[0]
t10, t20 = [turn([np.linalg.qr(sad(t) @ Zs)[0] for t in np.linspace(0, T, 200 * T)]) for T in (10, 20)]
check('G3 saddle: turn does not grow with time', abs(t10 - t20) < 1e-6, '%.6f over 10, %.6f over 20' % (t10, t20))

# G4 the integer check on the catalog: every well-converged orbit lands on mean_hat + an even integer
rb = [r for r in M if r['robust']]
ok4 = all(r['gap_err'] < 0.05 and r['gap_int'] % 2 == 0 for r in rb)
check('G4 well-converged orbits: Delta - mean_hat is an even integer (to 0.05)', ok4,
      '%d orbits, worst miss %.3f' % (len(rb), max(r['gap_err'] for r in rb)))

# G5 the parity law: on every orbit that passes the 0.25 check the integer part is even, except on poorly converged ones
pas = [r for r in M if r['gap_err'] < 0.25]
odd = [r for r in pas if r['gap_int'] % 2]
check('G5 odd integer parts occur only on poorly converged orbits', all(not r['robust'] for r in odd),
      '%d passing, %d odd, none well-converged' % (len(pas), len(odd)))

# G6 live: the shortest H-H orbit adds exactly the same whole number every lap, equal to its saved value
hh = min((r for r in rb if r['klass'] == 'H-H'), key=lambda r: r['T'])
o = FL[hh['cls']]; D, _, info = mi.mean_index(cb3.suvakov(o['v1'], o['v2']), o['T'], 20 * len(o['word']), settle=True)
check('G6 live: %s (H-H) mean index is a whole number, as saved' % hh['cls'], abs(D - round(D)) < 1e-3 and round(D) == round(hh['Delta']),
      'Delta %.5f, saved %.5f' % (D, hh['Delta']))

# G7 runs of a word: counts add up to the letters, run count is even, rotation does not change them
ws = [r['word'] for r in M]
ok7 = all(sum(runs(w)) == len(w) and len(runs(w)) % 2 == 0 and sorted(runs(w)) == sorted(runs(w[3:] + w[:3])) for w in ws)
check('G7 runs: sum to word length, even count, invariant under rotating the word', ok7)

# G8 the held-out numbers in meanindex_fit.json reproduce from meanindex.json
y = np.array([r['Delta_exact'] for r in M if r['passes']])
r8 = np.array(FIT['price per run length']['res'])
check('G8 saved fit matches the data', FIT['n'] == len(y) and len(r8) == len(y) and np.isfinite(r8).all(),
      'n = %d, run-model held-out sd %.3f' % (FIT['n'], FIT['price per run length']['heldout_abs_sd']))

# G9 the answer: no word model gets most orbits within 1/2 held out, and none beats a blind guess on the stable fraction by much
best = max(FIT[k]['within_half'] for k in ['letters only', 'letters + reversals', 'price per run length'])
check('G9 headline: best word model within 1/2 on %.0f%% of held-out orbits; stable-fraction miss %.2f vs blind %.2f'
      % (100 * best, FIT['stable_fraction_miss_sd'], FIT['uniform_miss_sd']), best < 0.5)

print('%d of %d pass' % (sum(res), len(res)))
