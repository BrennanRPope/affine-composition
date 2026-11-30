"""Figures w1-w9 for the widened paper (DRAFT). Run: python3 figures.py -> figures/*.png"""
import os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Ellipse, Rectangle
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'figures'); os.makedirs(D, exist_ok=True)
C = dict(proved='#2e8b57', observed='#1f6fb4', assumed='#e08a00', open='#8c8c8c', ours='#c2185b')
plt.rcParams.update({'font.size': 10})
def box(ax, x, y, w, h, text, col, fs=9):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.02', fc=col, ec='k', alpha=0.18))
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.02', fc='none', ec=col, lw=2))
    ax.text(x + w/2, y + h/2, text, ha='center', va='center', fontsize=fs, wrap=True)
def key(ax, y=-0.06):
    for i, (k, v) in enumerate([('proved', 'proved'), ('observed', 'observed'), ('assumed', 'assumed or put in'), ('ours', 'ours (a reading)'), ('open', 'open')]):
        ax.add_patch(Rectangle((0.02 + 0.19*i, y), 0.025, 0.03, color=C[k], transform=ax.transAxes, clip_on=False))
        ax.text(0.05 + 0.19*i, y + 0.015, v, transform=ax.transAxes, va='center', fontsize=8)

# w1 the map of the paper
fig, ax = plt.subplots(figsize=(11, 6.2)); ax.set_xlim(0, 11); ax.set_ylim(0, 6.4); ax.axis('off')
ax.text(5.5, 6.2, 'w1. The bridge, not a unification: three sides meet at one shift rule', ha='center', fontsize=12, weight='bold')
box(ax, 0.2, 4.3, 3.2, 1.4, 'Part 1. Why quantum needs i\nenergy zero is a convention\n-> one shared J, J^2 = -1', C['proved'])
box(ax, 0.2, 2.5, 3.2, 1.5, 'Part 2. Information side\nlinear mixing -> k = 0\nquantum interference stops at 2\nball 2.83, square 4', C['proved'])
box(ax, 0.2, 1.0, 3.2, 1.2, 'three-slit data:\n|k| < 0.07', C['observed'])
box(ax, 3.9, 2.6, 3.2, 2.2, 'Part 3. The hinge\na constant shift is a convention\nexactly when its generator\ncommutes with everything\n+ the action picture', C['ours'], 9.5)
box(ax, 7.6, 4.3, 3.2, 1.4, 'Part 4. Gravity weighs the\nenergy zero: rho * volume\n(cosmological constant)', C['proved'])
box(ax, 7.6, 2.5, 3.2, 1.5, 'spinning black hole from a\nshift of the source by i*a\n(Newman-Janis; checked,\nnot explained)', C['assumed'])
box(ax, 7.6, 1.0, 3.2, 1.2, 'spinning bubble: potential zero\nis physical -> spin needs charge', C['proved'])
box(ax, 3.9, 0.35, 3.2, 1.6, 'Part 5. Open\nquantum gravity not reached\nlead: fixed 4-volume\n(unimodular) restores the\nconvention and a clock', C['open'])
for (x0, y0, x1, y1) in [(3.4, 5.0, 3.9, 4.2), (3.4, 3.2, 3.9, 3.5), (7.1, 4.2, 7.6, 5.0), (7.1, 3.4, 7.6, 3.2), (7.1, 3.0, 7.6, 1.6), (5.5, 2.6, 5.5, 1.95)]:
    ax.annotate('', (x1, y1), (x0, y0), arrowprops=dict(arrowstyle='->', lw=1.5))
key(ax, 0.0); fig.savefig(f'{D}/w1-the-bridge-map.png', dpi=150, bbox_inches='tight'); plt.close()

# w2 one shift rule, three uses
fig, axs = plt.subplots(1, 3, figsize=(13, 3.9)); cs = np.linspace(0, 10, 200)
rng = np.random.default_rng(1)
from scipy.linalg import expm
def herm(n): a_ = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n)); return (a_ + a_.conj().T)/2
Hm, Gm, Om = herm(4), herm(4), herm(4); ps = rng.normal(size=4) + 1j*rng.normal(size=4); ps /= np.linalg.norm(ps)
ev = lambda M: np.real(np.vdot(expm(-1j*M*1.3) @ ps, Om @ expm(-1j*M*1.3) @ ps))
axs[0].plot(cs, [ev(Hm + c_*np.eye(4)) for c_ in cs], color=C['proved'], lw=2.5, label='shift by c * 1: unchanged (computed)')
axs[0].plot(cs, [ev(Hm + c_*Gm) for c_ in cs], color=C['open'], lw=1.5, ls='--', label='shift by c * G, G not commuting (computed)')
axs[0].set(title='A. Quantum: energy zero is a convention', xlabel='constant added to every energy, c', ylabel='a measured average'); axs[0].legend(fontsize=7.5, loc='lower left')
axs[1].plot(cs, 0*cs, color=C['open'], lw=2, label='Abelian field: E = 0')
axs[1].plot(cs, 0.086*cs, color=C['proved'], lw=2.5, label='non-Abelian: |E| = |[A, phi]| grows')
axs[1].set(title='B. Spinning bubble: potential zero is physical', xlabel='constant potential, c0', ylabel='field from the constant (one random A)'); axs[1].legend(fontsize=8)
t = np.linspace(0, 2, 200)
for r0, ls in [(0.01, ':'), (0.04, '--'), (0.16, '-')]:
    axs[2].plot(t, np.exp(np.sqrt(8*np.pi*r0/3)*t), color=C['proved'], ls=ls, lw=2, label=f'rho = {r0}')
axs[2].set(title='C. Gravity: the energy zero is weighed', xlabel='time (G = 1)', ylabel='size of the universe a(t)'); axs[2].legend(fontsize=8)
fig.suptitle('w2. One rule, three uses: a constant shift is invisible only when it commutes with everything', weight='bold')
fig.tight_layout(); fig.savefig(f'{D}/w2-one-rule-three-uses.png', dpi=150, bbox_inches='tight'); plt.close()

# w3 the action picture
fig, axs = plt.subplots(1, 3, figsize=(13, 4.2))
tt = np.linspace(0, 1, 100)
for q, lab in [(np.sin(np.pi*tt), 'path 1'), (0.3*np.sin(2*np.pi*tt), 'path 2')]: axs[0].plot(tt, q, lw=2, label=lab)
axs[0].text(0.5, -0.92, 'each path: S -> S - c T\nsame T for every path\n-> one shared phase e^{-icT/hbar}', ha='center', fontsize=9, color=C['proved'])
axs[0].set(title='A. Quantum: the constant is a shared phase', xlabel='time (0 to T)', ylabel='position'); axs[0].set_ylim(-1.25, 1.2); axs[0].legend(fontsize=8)
axs[1].add_patch(Rectangle((0.1, 0.2), 0.3, 0.5, fc=C['ours'], alpha=0.25, ec='k')); axs[1].text(0.25, 0.45, 'volume V1', ha='center')
axs[1].add_patch(Rectangle((0.55, 0.1), 0.4, 0.75, fc=C['ours'], alpha=0.45, ec='k')); axs[1].text(0.75, 0.47, 'volume V2', ha='center')
axs[1].text(0.5, -0.08, 'each geometry: S -> S - rho V\nV differs -> the constant pushes:\nT_mn = -rho g_mn (a cosmological constant)', ha='center', va='top', fontsize=9, color=C['proved'])
axs[1].set(title='B. Gravity: the constant is weighed by volume', xlim=(0, 1), ylim=(-0.35, 1)); axs[1].axis('off')
for x0 in (0.1, 0.55): axs[2].add_patch(Rectangle((x0, 0.2), 0.35, 0.55, fc=C['open'], alpha=0.3, ec='k'))
axs[2].text(0.275, 0.47, 'V0', ha='center'); axs[2].text(0.725, 0.47, 'V0', ha='center')
axs[2].text(0.5, -0.08, 'fix the total volume (unimodular):\nS -> S - rho V0 for every geometry\n-> a shared factor again, and a clock', ha='center', va='top', fontsize=9, color=C['open'])
axs[2].set(title='C. The lead: fixed volume restores the convention', xlim=(0, 1), ylim=(-0.35, 1)); axs[2].axis('off')
fig.suptitle('w3. Is it action? Yes. A constant energy adds (constant) x (how much spacetime) to the action', weight='bold')
fig.tight_layout(); fig.savefig(f'{D}/w3-the-action-picture.png', dpi=150, bbox_inches='tight'); plt.close()

# w4 interference orders on the dial
fig, ax = plt.subplots(figsize=(7.5, 4.4)); k = np.linspace(-1, 1, 300); w = 1/3
ax.plot(k, k*w*w, color=C['ours'], lw=2, label='law: two-path term k w^2')
ax.plot(k, k**2*w**3, color=C['ours'], lw=2, ls='--', label='law: three-path term k^2 w^3')
ax.axhline(0, color=C['proved'], lw=3, alpha=0.6, label='quantum: three-path term is exactly 0 (Sorkin)')
ax.axvspan(-0.073, 0.073, color=C['observed'], alpha=0.25, label='three-slit data allow |k| < 0.073')
ax.set(xlabel='the law\'s dial k', ylabel='interference term (equal slits, w = 1/3)', title='w4. Interference order: the law at k != 0 has a three-path term, quantum does not')
ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(f'{D}/w4-interference-orders.png', dpi=150, bbox_inches='tight'); plt.close()

# w5 ball vs square
fig, axs = plt.subplots(1, 2, figsize=(11, 4.4))
th = np.linspace(0, 2*np.pi, 300)
axs[0].add_patch(Rectangle((-1, -1), 2, 2, fc=C['open'], alpha=0.15, ec=C['open'], lw=2))
axs[0].plot(np.cos(th), np.sin(th), color=C['proved'], lw=2.5)
axs[0].plot([1, 0, -1, 0, 1], [0, 1, 0, -1, 0], color=C['assumed'], lw=2)
axs[0].text(0, 0, 'circle a = 2: quantum\nsquare a -> inf: PR box\ndiamond a = 1: score 2', ha='center', va='center', fontsize=8)
axs[0].set(aspect='equal', title='A. State shapes: the circle is quantum', xlim=(-1.3, 1.3), ylim=(-1.3, 1.3))
a = np.linspace(1, 8, 200); axs[1].plot(a, 2**(2 - 1/a), color=C['ours'], lw=2)
for val, lab, col in [(2, 'classical 2 (a = 1)', C['assumed']), (2*np.sqrt(2), 'quantum 2.83 (a = 2)', C['proved']), (4, 'square 4 (a -> inf)', C['open'])]:
    axs[1].axhline(val, color=col, ls='--'); axs[1].text(8.1, val, lab, va='center', fontsize=8, color=col)
axs[1].plot([2], [2*np.sqrt(2)], 'o', color=C['proved'])
axs[1].set(xlabel='shape exponent a (|x|^a + |y|^a <= 1)', ylabel='best CHSH score 2^(2 - 1/a)', title='B. Bit-flip symmetry plus smoothness picks a = 2'); axs[1].set_xlim(1, 8)
fig.suptitle('w5. Why a ball and not a square: the shape sets the Bell ceiling', weight='bold')
fig.tight_layout(); fig.savefig(f'{D}/w5-ball-vs-square.png', dpi=150, bbox_inches='tight'); plt.close()

# w6 Euclidean to real time
fig, ax = plt.subplots(figsize=(6.4, 5.4)); s = np.linspace(0, 2*np.pi, 300)
ax.plot(np.cos(s), np.sin(s), color=C['proved'], lw=2.5, label='imaginary k: e^{i c t} turns (a phase, invisible)')
x = np.linspace(0, 2.2, 50); ax.plot(np.exp(0.5*x), 0*x, color=C['ours'], lw=2.5, label='real k: e^{c tau} grows (Euclidean weight; de Sitter)')
ax.plot([0], [0], 'k+'); ax.annotate('Wick rotation\ntau -> i t', (0.75, 0.68), (1.3, 1.25), arrowprops=dict(arrowstyle='->'))
ax.set(aspect='equal', xlim=(-1.4, 3.2), ylim=(-1.4, 1.6), xlabel='real part', ylabel='imaginary part',
       title='w6. One fused shift 1 + k a: the sign of k^2 decides turn or grow')
ax.legend(fontsize=8, loc='lower right'); fig.tight_layout(); fig.savefig(f'{D}/w6-turn-or-grow.png', dpi=150, bbox_inches='tight'); plt.close()

# w7 scorecard
rows = [('A single shared i from the energy-zero convention', 'proved', 'theorem + 32 checks, parts in Lean'),
        ('Real formulations that match experiment carry that i', 'proved', 'three papers checked'),
        ('Linear mixing pins the entropy dial at k = 0', 'proved', 'Faddeev 1956; lift is ours'),
        ('Quantum interference stops at order 2; the law at k != 0 does not', 'proved', 'Sorkin 1994; Sugeno form'),
        ('Experiment caps |k| < 0.073', 'observed', 'Kauten 2017, forgiving reading'),
        ('One shift rule read in three places', 'ours', 'our reading of textbook facts'),
        ('Gravity weighs a constant energy (rho x volume)', 'proved', 'textbook; Weinberg 1989'),
        ('Spin from a shift by i a (Newman-Janis)', 'assumed', 'checked to 50 digits, unexplained'),
        ('Fixed 4-volume restores the convention and a clock', 'proved', 'in a model universe (Nov 28); Unruh 1989 known'),
        ('A changing constant from a quantum source', 'observed', 'none tested survives SN + DESI + CMB (Nov 29)'),
        ('Quantum gravity', 'open', 'not reached')]
fig, ax = plt.subplots(figsize=(11.5, 5.2)); ax.axis('off')
ax.text(0, 1.02, 'w7. Scorecard: what is proved, observed, put in, ours and open', weight='bold', fontsize=12, transform=ax.transAxes)
for i, (claim, st, src) in enumerate(rows):
    y = 0.92 - i*0.09
    ax.add_patch(Rectangle((0, y - 0.03), 0.02, 0.06, color=C[st], transform=ax.transAxes))
    ax.text(0.03, y, claim, va='center', transform=ax.transAxes, fontsize=9.5)
    ax.text(0.62, y, st, va='center', color=C[st], weight='bold', transform=ax.transAxes, fontsize=9)
    ax.text(0.72, y, src, va='center', transform=ax.transAxes, fontsize=8.5)
fig.savefig(f'{D}/w7-scorecard.png', dpi=150, bbox_inches='tight'); plt.close()
import json, math
if not os.path.isdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'unimodular-fit')):
    print('w8 kept as saved: the fit page is not in the repo yet')
else:
    # w8 the unimodular lead against the sky (numbers read from ../unimodular-fit/)
    UF = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'unimodular-fit')
    R0 = json.load(open(os.path.join(UF, 'fit_results.json'))); RC = json.load(open(os.path.join(UF, 'cmb_results.json')))
    R1 = json.load(open(os.path.join(UF, 'sorkin_results.json'))); R2 = json.load(open(os.path.join(UF, 'sorkin2_results.json')))
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.9), gridspec_kw={'width_ratios': [1, 1.25]})
    ax = axs[0]; ms = ['P', 'CC', 'M', 'W']; nm = ['leak,\npower law', 'leak, const.\ncurvature', 'leak tied\nto matter', 'w0-wa\n(reference)']
    sn = 'DESI+Pantheon+'; x = np.arange(4)
    b0 = [R0[sn][m]['chi2'] - R0[sn]['L0']['chi2'] for m in ms]; b1 = [RC[sn][m]['chi2'] - RC[sn]['L0']['chi2'] for m in ms]
    ax.bar(x - 0.2, b0, 0.38, color=C['observed'], alpha=0.45, label='supernovae + DESI')
    ax.bar(x + 0.2, b1, 0.38, color=C['observed'], label='+ Planck CMB')
    for i in range(4): ax.text(x[i] + 0.2, b1[i] - 0.25, f'{b1[i]:.1f}', ha='center', va='top', fontsize=8)
    ax.axhline(0, color='k', lw=0.8); ax.set(xticks=x, xticklabels=nm, ylabel='Δχ² against plain unimodular gravity', ylim=(-7, 1))
    ax.set_title('One-way leaks of the constant: the CMB erases them', fontsize=10); ax.legend(frameon=False, fontsize=8, loc='lower left'); ax.grid(alpha=0.25, axis='y')
    ax = axs[1]
    k1 = [k for k in R1 if k not in ('P', 'seed', 'z', 'lcdm', 'bayes_factor_vs_lcdm', 'NG_sub')]
    import math
    c1 = [float(k) for k in k1]; f1 = [R1[k]['frac_within_4'] for k in k1]
    c2 = [math.atanh(0.69)/s_['sigma'] for s_ in R2['sets']]; f2 = [s_['frac_within_4'] for s_ in R2['sets']]
    ax.axvspan(0.4, 3, color=C['open'], alpha=0.18)
    ax.text(1.1, 0.55, 'natural:\ntoday within\n3 sigma\n\nno model\nthat fits\nsits here', fontsize=8.5, color='#555555', ha='center')
    ax.plot(c1, f1, 'o', color=C['observed'], ms=7, label="Sorkin Model 1 (random walk), 14 sizes")
    ax.plot(c2, f2, 's', color=C['ours'], ms=7, mfc='none', mew=1.8, label='Sorkin Model 2 (tanh curve), 15 settings')
    ax.set(xscale='log', xlim=(0.4, 5000), ylim=(-0.04, 1.05), xlabel="how far out today's value sits under the model, in sigma",
           ylabel='share of histories that fit as well as ΛCDM')
    ax.set_title("Sorkin's fluctuating constant: it fits only where today is a fluke", fontsize=10); ax.legend(frameon=False, fontsize=8, loc='upper left', bbox_to_anchor=(0.2, 1)); ax.grid(alpha=0.25)
    fig.suptitle('w8. The unimodular lead against the sky: no tested quantum source of a changing constant survives', weight='bold')
    fig.tight_layout(); fig.savefig(f'{D}/w8-lead-vs-sky.png', dpi=150, bbox_inches='tight'); plt.close()
# w9 does quantum need rotation, or i? (numbers read from ../3_1_12__rotation-test/)
RT = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '3_1_12__rotation-test', 'results.json')))
fig, ax = plt.subplots(figsize=(12, 4.6))
labs = ['complex quantum mechanics', 'one quarter turn shared by every system\n(real numbers only)', 'a turn per system, natural strategy',
        'a turn per system, best found by search', 'experiment: Chen et al. 2022']
vals = [RT['T_complex'], RT['T_one_shared_turn'], RT['T_turn_per_system_natural'], RT['T_turn_per_system_best_found'], 8.09]
cols = [C['proved'], C['ours'], C['ours'], C['ours'], C['observed']]; y = np.arange(5)
ax.barh(y, vals, color=cols, alpha=0.85)
for yy, v in zip(y, vals): ax.text(v + 0.04, yy, f'{v:.2f}', va='center', fontsize=9)
for xv, lab in ((6, 'classical limit 6'), (7.66, 'real quantum limit ~7.66\n(Renou et al. 2021)'), (6*math.sqrt(2), 'complex best 6√2')):
    ax.axvline(xv, color='#555555', ls=':', lw=1.2); ax.text(xv + 0.03, -0.75, lab, fontsize=8, color='#555555', va='bottom')
ax.set(yticks=y, yticklabels=labs, xlim=(5, 9.2), ylim=(4.6, -1.2), xlabel='score in the network game (CHSH3)'); ax.grid(alpha=0.25, axis='x')
fig.suptitle('w9. Quantum needs rotation, but one shared rotation, and that is i: a turn per system stays under the real limit the experiment beats', weight='bold', fontsize=10.5)
fig.tight_layout(); fig.savefig(f'{D}/w9-rotation-or-i.png', dpi=150, bbox_inches='tight'); plt.close()
print('wrote', sorted(os.listdir(D)))
