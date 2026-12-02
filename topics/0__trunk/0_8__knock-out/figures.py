"""Pictures for 0.8 (knock out the axioms). Reads runs_results.json; writes figures/."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).parent
R = json.loads((HERE / 'runs_results.json').read_text())
OUT = HERE / 'figures'
OUT.mkdir(exist_ok=True)
COL = {'meets': '#2a9d8f', 'stuck': '#e76f51', 'open': '#adb5bd', 'unwinds': '#6c8ebf'}
MELT = ('real', 'quat')   # here the pair doesn't meet: the turn itself comes undone

ROWS = [('base', 0.0, 'All axioms (C75)'),
        ('vec2', 0.0, 'All axioms, as 2-vectors (check)'),
        ('shared', 0.001, 'Axiom 2 out: shared clock, h = 0.001'),
        ('shared', 0.003, 'Axiom 2 out: shared clock, h = 0.003'),
        ('shared', 0.01, 'Axiom 2 out: shared clock, h = 0.01'),
        ('nosync', 0.0, 'Axiom 3 out: no sync'),
        ('real', 0.0, 'Axioms 6, 7 out: real values'),
        ('quat', 0.0, 'Axioms 6, 7 out: quaternion values')]


def find(kind, h, r0):
    for r in R['runs']:
        if r['kind'] == kind and abs(r['h'] - h) < 1e-12 and r['r0'] == r0:
            return r


def fig1():
    D = R['distances']
    fig, ax = plt.subplots(figsize=(11, 5.6))
    for i, (kind, h, label) in enumerate(ROWS):
        y = len(ROWS) - i
        for j, r0 in enumerate(D):
            r = find(kind, h, r0)
            o = 'unwinds' if (kind in MELT and r['outcome'] == 'meets') else r['outcome']
            ax.add_patch(Rectangle((j, y), 0.95, 0.9, color=COL[o]))
            txt = {'meets': f"meets\nt={r['t']:.0f}", 'unwinds': f"comes\nundone", 'stuck': 'stuck',
                   'open': 'not met\nby 4000'}[o]
            ax.text(j + 0.47, y + 0.45, txt, ha='center', va='center', fontsize=7, color='white')
        ax.text(-0.15, y + 0.45, label, ha='right', va='center', fontsize=9)
    y = 0
    ax.add_patch(Rectangle((0, y), len(D) - 0.05, 0.9, facecolor='none', edgecolor='#555', ls='--'))
    ax.text(len(D) / 2, y + 0.45, 'Axiom 5 changed to x = 2 (momentum): not rerun here. C78 found the reach grows '
            'from 11 to 18 cells, and stuck pairs stay stuck.', ha='center', va='center', fontsize=8)
    ax.text(-0.15, y + 0.45, 'Axiom 5 (x = 2), from C78', ha='right', va='center', fontsize=9)
    ax.set_xlim(-0.1, len(D))
    ax.set_ylim(-0.2, len(ROWS) + 1.1)
    ax.set_xticks(np.arange(len(D)) + 0.47)
    ax.set_xticklabels([str(d) for d in D])
    ax.set_xlabel('cells between the +1 and the −1 kept turn at the start')
    ax.set_yticks([])
    for s in ('top', 'right', 'left'):
        ax.spines[s].set_visible(False)
    ax.set_title('1. Which knock-out lets a far pair meet?  green meets · red stuck · grey not met by t = 4000 · '
                 'blue the turn itself comes undone',
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / '1-which-knockout-unfreezes.png', dpi=130)


def fig2():
    r0 = 16
    fig, ax = plt.subplots(figsize=(8, 4.6))
    for kind, h, label in ROWS:
        if kind in ('vec2', 'nosync'):
            continue
        r = find(kind, h, r0)
        tr = np.array(r['trace']) if r['trace'] else np.zeros((0, 2))
        t = np.concatenate([[0.1], tr[:, 0]]) if len(tr) else np.array([0.1, r['t']])
        c = np.concatenate([[r['c0']], tr[:, 1]]) if len(tr) else np.array([r['c0'], r['c0']])
        o = 'turn comes undone' if kind in MELT else r['outcome']
        ax.plot(t, c, label=f"{label} ({o})")
    ax.axhline(find('nosync', 0.0, r0)['c0'], color='k', ls=':', lw=1, label='Axiom 3 out: no sync (never moves)')
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel('time (the first point is the start)')
    ax.set_ylabel("total cost of the net (the pair's energy)")
    ax.set_title(f'2. Pair started {r0} cells apart: with every axiom in the cost stalls; knocked out, it meets or comes undone (lines end there)',
                 fontsize=9)
    ax.legend(fontsize=7, loc='lower left')
    fig.tight_layout()
    fig.savefig(OUT / '2-cost-against-time.png', dpi=130)


# What each key result needs, read from its derivation (not rerun here), except the freezing row (rerun).
AX = ['1 operation', '2 own frames', '3 sync', '4 threads', '5 last x', '6, 7 how cells\nturn, combine']
NEED, NOT, VIA, OR = 'needs it', 'not used', 'only via 3D', 'in place of 4?\n(3.3.3.2)'
DEP = [
    ("Newton's 1/r² pull (4.4.29.18)", [NEED, NEED, NEED, NOT, NOT, VIA]),
    ('Light bending, Mercury, γ = 1 (C69)', [NEED, NEED, NEED, NOT, NOT, VIA]),
    ('Energy price = clock rate (C70)', [NEED, NEED, NEED, NOT, NOT, VIA]),
    ('Gravity waves at light speed (4.4.29.23)', [NEED, NEED, NEED, NOT, NEED, VIA]),
    ('Entanglement reaches 2√2 (C72)', [NEED, NOT, NOT, NEED, NOT, OR]),
    ('Complex values, one time and 3 space (C82)', [NEED, NEED, NEED, NOT, NOT, NEED]),
    ('Particles freeze past ~12 cells (C75, rerun)', [NEED, NEED, NEED, NOT, NOT, NEED]),
]
DCOL = {NEED: '#264653', NOT: '#e9ecef', VIA: '#8ab17d', OR: '#e9c46a'}


def fig3():
    fig, ax = plt.subplots(figsize=(10.5, 4.6))
    for i, (name, row) in enumerate(DEP):
        y = len(DEP) - i
        for j, v in enumerate(row):
            ax.add_patch(Rectangle((j, y), 0.95, 0.9, color=DCOL[v]))
            ax.text(j + 0.47, y + 0.45, v, ha='center', va='center', fontsize=7,
                    color='white' if v == NEED else '#333')
        ax.text(-0.15, y + 0.45, name, ha='right', va='center', fontsize=9)
    for j, a in enumerate(AX):
        ax.text(j + 0.47, len(DEP) + 1.15, a, ha='center', va='center', fontsize=8)
    ax.set_xlim(-0.1, len(AX))
    ax.set_ylim(0.8, len(DEP) + 1.6)
    ax.axis('off')
    ax.set_title('3. What each key result needs (read from its derivation; the freezing row rerun here)', fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / '3-what-needs-what.png', dpi=130)


def gap(run):
    """Distance between the two line cores at the end, from the cost profile along the pair's row."""
    p = np.array(run['profile'])
    pk = [i for i in range(1, len(p) - 1) if p[i] > p[i - 1] and p[i] >= p[i + 1] and p[i] > 0.3 * p.max()]
    return pk[-1] - pk[0] if len(pk) > 1 else 0


def fig4():
    N = json.loads((HERE / 'nets3d_results.json').read_text())
    nets = [('cubic', 'Cubic 3D grid (6 links)'), ('delaunay0', 'Random 3D net, draw 1 (15.5 links)'),
            ('delaunay1', 'Random 3D net, draw 2 (15.5 links)')]
    D = N['distances']
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 3.6), gridspec_kw={'width_ratios': [1.25, 1]})
    for y, (nm, label) in enumerate(nets):
        for x, d in enumerate(D):
            r = next(q for q in N['runs'] if q['net'] == nm and q['r0'] == d)
            a.add_patch(Rectangle((x, -y - 1), 0.95, 0.9, color=COL[r['outcome']]))
            a.text(x + 0.47, -y - 0.55, 'meets' if r['outcome'] == 'meets' else 'stuck', ha='center', va='center',
                   fontsize=7, color='white')
        a.text(-0.15, -y - 0.55, label, ha='right', va='center', fontsize=9)
    for x, d in enumerate(D):
        a.text(x + 0.47, 0.2, str(d), ha='center', fontsize=8)
    a.text(len(D) / 2, 0.75, 'starting distance between the two lines (cells)', ha='center', fontsize=8)
    a.set_xlim(-0.1, len(D)); a.set_ylim(-3.2, 1.1); a.axis('off')
    a.set_title('4a. The frozen pair as lines in 3D: meets or stuck', fontsize=10)
    mk = {'cubic': ('s', '#264653'), 'delaunay0': ('o', '#e9c46a'), 'delaunay1': ('^', '#f4a261')}
    for nm, label in nets:
        rs = [q for q in N['runs'] if q['net'] == nm]
        b.plot([q['r0'] for q in rs], [0 if q['outcome'] == 'meets' else gap(q) for q in rs], marker=mk[nm][0],
               color=mk[nm][1], ls='-', label=label.split(' (')[0])
    b.plot([0, 26], [0, 26], color='#adb5bd', ls=':', lw=1, label='did not move')
    b.set_xlabel('starting distance (cells)'); b.set_ylabel('distance at the end (cells; 0 = met)')
    b.set_xlim(4, 26); b.set_ylim(-1, 26); b.legend(fontsize=8, frameon=False)
    b.set_title('4b. On the random nets the lines crawl a little closer, then snag', fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / '4-random-3d-net.png', dpi=130)


if __name__ == '__main__':
    fig1(); fig2(); fig3(); fig4()
    print('wrote', sorted(p.name for p in OUT.glob('*.png')))
