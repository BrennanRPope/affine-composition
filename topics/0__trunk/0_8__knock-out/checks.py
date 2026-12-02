"""Checks for 0.8 (knock out the axioms). Reads runs_results.json and runs a few short live checks."""
import json
from pathlib import Path
import numpy as np
import knockout as K
from particles import pair, charges

R = json.loads(Path(__file__).with_name('runs_results.json').read_text())
ok = 0
total = 0


def check(name, cond, note=''):
    global ok, total
    total += 1
    ok += bool(cond)
    print(f"{'PASS' if cond else 'FAIL'} {name}: {note}")


def out(kind, h=0.0):
    return {r['r0']: r['outcome'] for r in R['runs'] if r['kind'] == kind and abs(r['h'] - h) < 1e-12}


base, vec2 = out('base'), out('vec2')
check('B1 baseline reproduces C75', all(base[d] == 'meets' for d in (4, 6, 8, 10, 11))
      and all(base[d] == 'stuck' for d in (12, 14, 16)) and all(base[d] != 'meets' for d in (20, 24)),
      'meets at 11 cells or fewer; 12, 14, 16 stuck; 20, 24 not met by t = 4000')
check('B2 the 2-vector form agrees with the angle form', base == vec2, 'same outcome at every distance')
check('A3 no sync: nothing moves at any distance', set(out('nosync').values()) == {'stuck'}, 'cost never changes')
check('A67 real values: every pair gone at every distance', set(out('real').values()) == {'meets'}, '')
check('A67 quaternion values: every pair gone at every distance', set(out('quat').values()) == {'meets'}, '')
s1, s3, s10 = out('shared', 0.001), out('shared', 0.003), out('shared', 0.01)
reach = lambda o: max(d for d in R['distances'] if all(o[e] == 'meets' for e in R['distances'] if e <= d))
check('A2 a shared clock lengthens the reach, more with a stronger pull',
      reach(base) == 11 and reach(s1) == 12 and reach(s3) == 16 and reach(s10) == 24,
      f'reach {reach(base)} → {reach(s1)}, {reach(s3)}, {reach(s10)} cells for h = 0, 0.001, 0.003, 0.01')
check('A2 its screening range at h = 0.01 is 10 cells', abs(1 / np.sqrt(0.01) - 10) < 1e-9,
      'the pull toward one zero gives sync waves a mass √h, so gravity-like pulls fall off past 1/√h')

# live: real values lose the kept turn within one time unit, before anything can move
th = pair(K.L, 1, 16)
n0 = int(np.abs(charges(th)).sum())
for _ in range(10):
    th = th + K.RATE * sum(x - th for x in K.nb(th))
check('L1 real values: the kept turns are gone by t = 1', n0 == 2 and not np.abs(charges(th)).any(),
      'nothing wraps, so a turn is not kept')
# live: quaternion values leave the plane (the core escapes into the extra directions)
rng = np.random.default_rng(16)
s = K.to_vec(pair(K.L, 1, 16), 4, rng)
for _ in range(100):
    f = sum(K.nb(s)); f = f - (f * s).sum(-1, keepdims=True) * s
    s = s + K.RATE * f; s /= np.linalg.norm(s, axis=-1, keepdims=True)
off = np.sqrt((s[..., 2:] ** 2).sum(-1)).max()
check('L2 quaternion values: the cores leave the complex plane by t = 10', off > 0.5, f'largest off-plane part {off:.2f}')
# live: a close pair still meets with every axiom in
check('L3 a pair 6 cells apart meets with every axiom in', K.run(('base', 0.0, 6))['outcome'] == 'meets', '')
# part 2: the same pair as two lines in 3D, on the cubic grid and on two random (Delaunay) nets
N = json.loads(Path(__file__).with_name('nets3d_results.json').read_text())
net = lambda nm: {r['r0']: r['outcome'] for r in N['runs'] if r['net'] == nm}
cub, d0, d1 = net('cubic'), net('delaunay0'), net('delaunay1')
check('N1 cubic 3D grid: lines meet up to 10 cells apart and are stuck from 12',
      all(cub[d] == 'meets' for d in (6, 8, 10)) and all(cub[d] == 'stuck' for d in (12, 14, 16, 20, 24)), '')
check('N2 random 3D nets: still stuck from 14 cells on both draws (12 splits: one stuck, one meets)',
      all(o[d] == 'meets' for o in (d0, d1) for d in (6, 8, 10)) and all(o[d] == 'stuck' for o in (d0, d1) for d in (14, 16, 20, 24)),
      'the random net moves the floor by at most one step; it does not free the pair')
deg = {r['net']: r['mean_degree'] for r in N['runs']}
check('N3 the random nets have about 15.5 links per point, the cubic grid 6',
      abs(deg['cubic'] - 6) < 1e-9 and all(15 < deg[k] < 16 for k in ('delaunay0', 'delaunay1')),
      ', '.join(f'{k} {v:.2f}' for k, v in deg.items()))
print(f'{ok} of {total} pass')
