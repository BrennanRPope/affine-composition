"""Pictures for 4.4.29.35. Reads runs_results.json and reruns a few short chains for the snapshots.
python3 figures.py -> figures/*.png"""
import json, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from runs import run_chain, strain_pulse, N, DT

res = json.load(open('runs_results.json'))
plt.rcParams.update({'font.size': 10})

# 1. snapshots
cases = [('Clock row, small bump (A = 0.05)', 0.05, 5.0, 'clock'),
         ('Clock row, middle bump (A = 0.8)', 0.8, 5.0, 'clock'),
         ('Clock row, big bump (A = 1.5)', 1.5, 5.0, 'clock'),
         ('Borrowed: stiffening spring (A = 0.8)', 0.8, 5.0, 'stiff')]
fig, axs = plt.subplots(4, 1, figsize=(9, 9), sharex=True)
n = np.arange(N) + 0.5
for ax, (title, A, w, kind) in zip(axs, cases):
    _, snaps = run_chain(A, w, 1.0, 400.0, kind, snaps=(0.0, 200.0, 400.0))
    for t, c in [(0.0, '#888'), (200.0, '#4a7fc1'), (400.0, '#c1442e')]:
        ax.plot(n, snaps[t] / A, color=c, lw=1.2, label=f't = {t:.0f}')
    ax.set_title(title, loc='left'); ax.set_ylabel('clock step / start height')
    ax.set_xlim(450, 1350)
    lim = 1.6 if kind == 'stiff' else 1.15
    ax.set_ylim(-0.6 if A < 1 else -lim, lim)
    if A == 1.5 and kind == 'clock':
        ax.annotate('one link slipped a whole turn\n(step ≈ 2π, off the scale; the cost cannot see it)', xy=(601, 1.1),
                    xytext=(640, 0.75), fontsize=8.5, arrowprops=dict(arrowstyle='->', lw=0.8))
axs[0].legend(loc='upper right', ncol=3, frameon=False)
axs[-1].set_xlabel('cell along the row')
fig.suptitle('One bump in the clock step, sent along the row at the sound speed', x=0.02, ha='left')
fig.tight_layout(); fig.savefig('figures/1-bump-along-the-row.png', dpi=130); plt.close(fig)

# 2. peak height against time
tr = res['traces']
fig, ax = plt.subplots(figsize=(7.5, 4.8))
style = {'linear_A0.3': ('straight spring (any size)', '#888', '--'),
         'clock_A0.05': ('clock row, A = 0.05', '#9ec5ea', '-'), 'clock_A0.3': ('clock row, A = 0.3', '#4a7fc1', '-'),
         'clock_A0.8': ('clock row, A = 0.8', '#1d3f75', '-'),
         'stiff_A0.3': ('borrowed stiffening spring, A = 0.3', '#e3a23b', '-'),
         'stiff_A0.8': ('borrowed stiffening spring, A = 0.8', '#c1442e', '-')}
for k, (lab, c, ls) in style.items():
    rows = np.array(tr[k]); t = rows[1:, 0]; h = rows[1:, 1] / rows[0, 1]
    ax.loglog(t, h, color=c, ls=ls, lw=1.6, label=lab)
t = np.array([250, 1200.]); ax.loglog(t, 0.44 * (t / 600) ** (-1 / 3), color='k', lw=0.8, ls=':')
ax.text(160, 0.33, 'spreading: height ∝ t^(-1/3)', fontsize=9)
from matplotlib.ticker import ScalarFormatter, NullFormatter
ax.yaxis.set_major_formatter(ScalarFormatter()); ax.yaxis.set_minor_formatter(NullFormatter())
ax.set_yticks([0.3, 0.5, 0.7, 1.0, 1.5, 2.0])
ax.set_xlabel('time (cells travelled)'); ax.set_ylabel('tallest point / start height')
ax.set_title('Does the leading bump keep its height?', loc='left')
ax.legend(frameon=False, fontsize=8.5, loc='lower left'); ax.set_ylim(0.25, 2.5)
fig.tight_layout(); fig.savefig('figures/2-height-over-time.png', dpi=130); plt.close(fig)

# 3. sweep map
sw = res['clock_sweep']
As = sorted({r['A'] for r in sw}); vs = sorted({r['v'] for r in sw})
M = np.zeros((len(As), len(vs))); tore = np.zeros_like(M, dtype=bool)
for r in sw:
    i, j = As.index(r['A']), vs.index(r['v'])
    M[i, j] = r['match']; tore[i, j] = r['keep'] > 1.5
fig, ax = plt.subplots(figsize=(6.2, 4.4))
im = ax.imshow(M, origin='lower', cmap='viridis', vmin=0, vmax=1, aspect='auto')
for i in range(len(As)):
    for j in range(len(vs)):
        ax.text(j, i, 'tore' if tore[i, j] else f'{M[i, j]:.2f}', ha='center', va='center',
                color='w' if M[i, j] < 0.6 else 'k', fontsize=9)
ax.set_xticks(range(len(vs)), [f'{v}' for v in vs]); ax.set_yticks(range(len(As)), [f'{a}' for a in As])
ax.set_xlabel('starting speed (sound speed = 1)'); ax.set_ylabel('bump height A (clock step, radians)')
ax.set_title('Shape kept after 400 cells (1 = unchanged)', loc='left')
fig.colorbar(im, ax=ax, shrink=0.85)
fig.tight_layout(); fig.savefig('figures/3-size-and-speed.png', dpi=130); plt.close(fig)

# 4. why nothing balances: what slows a wave
fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.8))
q = np.linspace(0, np.pi, 200)
axs[0].plot(q, np.cos(q / 2), color='#4a7fc1', lw=2)
axs[0].set_xlabel('how short the wave is (radians per cell)'); axs[0].set_ylabel('speed (sound speed = 1)')
axs[0].set_title('The grain: short waves run slow', loc='left')
r = np.linspace(0, 1.5, 200)
axs[1].plot(r, np.sqrt(np.cos(r)), color='#4a7fc1', lw=2, label='clock row: cost 1 − cos (from the axioms)')
axs[1].plot(r, np.sqrt(1 + 3 * r ** 2), color='#c1442e', lw=2, label='borrowed stiffening spring')
axs[1].axhline(1, color='#888', lw=0.8, ls='--')
axs[1].set_xlabel('clock step (radians)'); axs[1].set_title('Size: big steps run slower on the clock row, faster on a stiff spring', loc='left')
axs[1].legend(frameon=False, fontsize=8.5); axs[1].set_ylim(0, 2.2)
fig.suptitle('A soliton needs the two to pull opposite ways. On the clock row both slow the wave down.', x=0.02, ha='left', fontsize=10)
fig.tight_layout(); fig.savefig('figures/4-why-nothing-balances.png', dpi=130); plt.close(fig)

# 5. shared clock: the kink that lasts, against the same step with own clocks
from runs import sine_gordon_kink
fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.8), sharey=True)
_, _, th0, th1 = sine_gordon_kink(0.5, 0.01, 400.0)
nn = np.arange(N)
axs[0].plot(nn, th0 / (2 * np.pi), color='#888', label='t = 0'); axs[0].plot(nn, th1 / (2 * np.pi), color='#c1442e', label='t = 400')
axs[0].set_title('Shared clock (axiom 2 out): the whole turn travels', loc='left', fontsize=9.5)
# same start, own clocks (h = 0): spreads
th = th0.copy(); g = 1 / np.sqrt(0.75); pv = -0.5 * g * 0.1 * 2 / np.cosh(np.clip(g * 0.1 * (nn - 600.0), -300, 300))
def F(t):
    d = np.diff(t); f = np.zeros_like(t); f[:-1] += np.sin(d); f[1:] -= np.sin(d); return f
for _ in range(int(400 / DT)):
    pv += 0.5 * DT * F(th); th += DT * pv; pv += 0.5 * DT * F(th)
axs[1].plot(nn, th0 / (2 * np.pi), color='#888', label='t = 0'); axs[1].plot(nn, th / (2 * np.pi), color='#4a7fc1', label='t = 400')
axs[1].set_title('Own clocks (the axioms): the turn splits into sound pulses', loc='left', fontsize=9.5)
for ax in axs:
    ax.set_xlim(100, 1300); ax.set_xlabel('cell along the row'); ax.legend(frameon=False, loc='upper left')
axs[0].set_ylabel('clock reading (whole turns)')
fig.tight_layout(); fig.savefig('figures/5-shared-clock-kink.png', dpi=130); plt.close(fig)
print('wrote 5 figures')
