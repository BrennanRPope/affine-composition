"""Pictures for 6.2.9.3. Figure 1 reruns one net (about a minute); figure 2 reads runs_results.json."""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, '.')
from particles import charges, view, run_fine, wrap

os.makedirs('figures', exist_ok=True)
R = json.load(open('runs_results.json'))
L = R['L']


def strip():
    times, bs = [10, 80, 640, 2560], [1, 5, 15]
    snap = run_fine(L, 1, times)
    fig, ax = plt.subplots(len(bs), len(times), figsize=(10.5, 8.2))
    for i, b in enumerate(bs):
        for j, T in enumerate(times):
            v, _ = view(snap[T], b)
            q = charges(v)
            a = ax[i, j]
            a.imshow(wrap(v).T, origin='lower', cmap='twilight', vmin=-np.pi, vmax=np.pi,
                     extent=(0, L, 0, L), interpolation='nearest')
            for s, col in ((1, '#d62728'), (-1, '#1f77b4')):
                p = np.argwhere(q == s)
                a.scatter((p[:, 0] + 1) * b, (p[:, 1] + 1) * b,   # plaquette centres
                          s=10 if b == 1 else 22, c=col, edgecolors='white', linewidths=0.5)
            a.set_xticks([]); a.set_yticks([])
            a.set_title(f't = {T}: {int(np.abs(q).sum())} seen', fontsize=9)
            if j == 0:
                a.set_ylabel('every cell' if b == 1 else f'blocks of {b}×{b}', fontsize=10)
    fig.suptitle('Kept turns (red +1, blue −1) on the clock net, seen at three grains\n'
                 'colour = the clock\'s turn; the finest net stops changing after t ≈ 1000', fontsize=11)
    fig.tight_layout()
    fig.savefig('figures/1-frame-strip.png', dpi=110)


def panels():
    g = R['gas']
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.1))
    # (a) what a coarse view keeps
    a = ax[0]
    for s, r in g.items():
        for T in map(str, R['times']):
            n = r['n'][T]
            ell = L / np.sqrt(n)
            for b in map(str, R['bs']):
                a.scatter(int(b) / ell, r['view'][T][b]['n'] / n, s=6, c='k', alpha=0.25)
    a.set_xscale('log')
    a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a.set_xticks([0.2, 0.5, 1, 2, 5])
    a.set_xticklabels(['0.2', '0.5', '1', '2', '5'])
    a.set_xlabel('block size / spacing between kept turns')
    a.set_ylabel('share of kept turns still seen')
    a.set_title('(a) a coarse view keeps far-apart turns,\ndrops close pairs: one smooth curve', fontsize=10)
    # (b) fine vs coarse engine
    a = ax[1]
    ts = R['times']
    fine = np.array([[r['n'][str(T)] for T in ts] for r in g.values()]).mean(0)
    a.loglog(ts, fine, 'k-o', ms=4, label='finest net')
    for b, col in zip(('3', '5', '9'), ('#2ca02c', '#ff7f0e', '#9467bd')):
        et = [int(t) for t in next(iter(g.values()))['engine'][b]]
        e = np.array([[r['engine'][b][str(t)] for t in et] for r in g.values()]).mean(0)
        a.loglog(et, np.maximum(e, 0.3), '-s', ms=4, c=col, label=f'coarse engine, cells of {b}')
    a.set_xlabel('time'); a.set_ylabel('kept turns in the box')
    a.set_title('(b) every grain freezes;\na coarser engine freezes with fewer', fontsize=10)
    a.legend(fontsize=8)
    # (c) pinning in cells
    a = ax[2]
    for k, (b, col) in enumerate(zip((1, 3, 5), ('k', '#2ca02c', '#ff7f0e'))):
        rows = [p for p in R['pin'] if p[0] == b]
        c = [p[1] for p in rows]
        t = [p[2] for p in rows]
        met = [(ci, ti / b ** 2) for ci, ti in zip(c, t) if ti is not None and np.isfinite(ti)]
        stuck = [ci for ci, ti in zip(c, t) if ti is None or not np.isfinite(ti)]
        if met:
            a.semilogy(*zip(*met), '-o', c=col, ms=9 - 2.5 * k, lw=3.5 - k, label=f'cells of {b}')
        a.scatter(stuck, [3e3 * 1.25 ** -k] * len(stuck), marker='x', c=col, s=40)
    a.text(8.1, 3.6e3, 'never meet (×)', fontsize=8)
    a.set_xlabel('starting distance of a +/− pair, in cells')
    a.set_ylabel('time to meet, in cell units (t / b²)')
    a.set_title('(c) the grain holds a pair more than\nabout 12 cells apart (cells of 1 and 3 coincide)', fontsize=10)
    a.legend(fontsize=8, loc='lower right')
    fig.tight_layout()
    fig.savefig('figures/2-keeps-drops-freezes.png', dpi=110)


if __name__ == '__main__':
    panels()
    strip()
