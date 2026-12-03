"""Pictures for page 4.4.29.38 (local k) from runs_results.json (no runs here)."""
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).parent
OUT = HERE / 'figures'
OUT.mkdir(exist_ok=True)
RES = json.loads((HERE / 'runs_results.json').read_text())
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
GREY, BLUE, RED, GREEN, PURPLE = '#9aa0a6', '#1f77b4', '#d62728', '#2ca02c', '#9467bd'


def radius(r):
    live = [q for q in r['rows'] if q[1] > 0]
    t = np.array([q[0] for q in live])
    R = np.array([q[2] for q in live])
    return t, R


# 1. k as a relabelling: a value carried round a loop of dials comes back unchanged
def fig_gauge():
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    th = np.linspace(0, 2 * np.pi, 9)[:-1]
    ks = [0.6, 1.4, 2.5, 0.9, 1.8, 0.4, 1.2, 2.0]
    a0 = 0.5
    vals = [a0]
    for i in range(1, 8):
        vals.append(vals[-1] * ks[i - 1] / ks[i])
    for i, (t, k, a) in enumerate(zip(th, ks, vals)):
        x, y = np.cos(t), np.sin(t)
        ax[0].scatter(x, y, s=500, color=BLUE, alpha=0.25 + 0.1 * k)
        ax[0].text(x, y + 0.02, f'k={k}\na={a:.2f}', ha='center', va='center', fontsize=8)
        ax[0].text(1.5 * x, 1.5 * y, f'm={1 + k * a:.1f}', ha='center', va='center', fontsize=8, color=RED)
    ax[0].plot(np.cos(np.r_[th, th[0]]), np.sin(np.r_[th, th[0]]), color=GREY, lw=1, zorder=0)
    ax[0].set_title('Each cell its own dial: the value changes,\nthe slope m = 1 + k·a does not', fontsize=10)
    ax[0].set_aspect('equal'); ax[0].axis('off'); ax[0].set_xlim(-1.8, 1.8); ax[0].set_ylim(-1.8, 1.8)
    loops = RES['A']['loops']
    ax[1].bar([str(q['loop_length']) for q in loops], [max(q['factor_minus_1'], 1e-17) for q in loops], color=BLUE)
    ax[1].axhline(2.2e-16, color=GREY, ls=':', lw=1)
    ax[1].text(3.4, 2.6e-16, 'rounding', fontsize=8, color=GREY, ha='right')
    ax[1].set_yscale('log'); ax[1].set_ylim(1e-18, 1e-12)
    ax[1].set_xlabel('cells in the loop (random complex dials)')
    ax[1].set_ylabel('|factor − 1| after one trip round')
    ax[1].set_title('Round any loop the value comes back unchanged:\nno turn is held, so no curve', fontsize=10)
    fig.tight_layout(); fig.savefig(OUT / 'fig1_gauge.png', dpi=130); plt.close(fig)


# 2. clock rates fixed by place don't save the ring
def fig_rates():
    fig, ax = plt.subplots(figsize=(7, 4))
    style = {'B1 none R10': (GREY, '-', 'one rate everywhere'),
             'B1 random 0.1 R10': (BLUE, '-', 'random rates, spread 0.1'),
             'B1 random 0.3 R10': (BLUE, '--', 'random rates, spread 0.3'),
             'B1 random 1.0 R10': (BLUE, ':', 'random rates, spread 1.0'),
             'B1 wave 0.05 R10': (RED, '--', 'rate wave along z, 0.05'),
             'B1 wave 0.2 R10': (RED, '-', 'rate wave along z, 0.2')}
    for k, (c, ls, lab) in style.items():
        r = RES['B1'][k]
        rr = [(t, R) for t, R in r['radius'] if dict(r['length'])[t] > 0]
        ax.plot([q[0] for q in rr], [q[1] for q in rr], color=c, ls=ls, label=lab)
        if r['t_gone'] is not None:
            ax.scatter([r['t_gone']], [0], color=c, marker='x')
    ax.set_xlabel('time'); ax.set_ylabel('ring radius (cells)')
    ax.set_title('k = iκ with κ a fixed rate per cell: every ring still dies (× = gone)', fontsize=10)
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout(); fig.savefig(OUT / 'fig2_rates.png', dpi=130); plt.close(fig)


# 3. k as the price of a conserved amount: the ring radius
def fig_price_ring():
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    style = {'C ring none': (GREY, 'no cost per cell'), 'C ring gp': (BLUE, 'borrowed cost (n−1)²'),
             'C ring lift': (RED, "lift's own cost (ln n)², R0 = 8"), 'C ring lift R12': (PURPLE, "lift's own cost, R0 = 12")}
    for k, (c, lab) in style.items():
        r = RES['C_ring'][k]
        t, R = radius(r)
        ax[0].plot(t, R, color=c, label=lab)
        if r['gone']:
            ax[0].scatter([r['rows'][-1][0]], [0], color=c, marker='x')
        s = np.array(r['smallest_amount'])
        ax[1].plot(s[:, 0], s[:, 1], color=c, label=lab)
    ax[0].set_xlabel('time'); ax[0].set_ylabel('ring radius (cells)')
    ax[0].set_title('Ring radius (× = gone)', fontsize=10)
    ax[0].legend(fontsize=8, frameon=False)
    ax[1].set_xlabel('time'); ax[1].set_ylabel('smallest n anywhere')
    ax[1].set_title("Smallest amount n: the lift's cost keeps the core\noff the wall (n = 0), and the ring shrinks", fontsize=10)
    fig.tight_layout(); fig.savefig(OUT / 'fig3_price_ring.png', dpi=130); plt.close(fig)


# 4. slices through the ring: amount n and local dial kappa
def fig_slices():
    keys = ['C ring gp', 'C ring lift']
    fig, ax = plt.subplots(2, 3, figsize=(11, 6.5))
    for i, k in enumerate(keys):
        r = RES['C_ring'][k]
        ts = sorted(r['snaps'], key=float)
        n0 = np.array(r['snaps'][ts[0]]['n'])
        kap0 = np.array(r['snaps'][ts[0]]['kappa'])
        tl = ts[-1] if len(ts) > 1 else ts[0]
        nl = np.array(r['snaps'][tl]['n'])
        kl = np.array(r['snaps'][tl]['kappa'])
        lab = 'borrowed cost' if 'gp' in k else "lift's own cost"
        im = ax[i, 0].imshow(n0.T, origin='lower', cmap='Blues', vmin=0, vmax=1.3)
        ax[i, 0].set_title(f'{lab}: amount n at t = {float(ts[0]):.0f}', fontsize=9)
        im = ax[i, 1].imshow(nl.T, origin='lower', cmap='Blues', vmin=0, vmax=1.3)
        ax[i, 1].set_title(f'amount n at t = {float(tl):.0f}', fontsize=9)
        fig.colorbar(im, ax=ax[i, 1], fraction=0.04)
        v = np.nanpercentile(np.abs(kl), 98)
        im2 = ax[i, 2].imshow(kl.T, origin='lower', cmap='RdBu_r', vmin=-v, vmax=v)
        ax[i, 2].set_title(f'local dial κ at t = {float(tl):.0f}', fontsize=9)
        fig.colorbar(im2, ax=ax[i, 2], fraction=0.04)
        for a in ax[i]:
            a.set_xticks([]); a.set_yticks([])
            a.set_xlabel('x'); a.set_ylabel('z')
    fig.suptitle('A slice through the ring (y fixed at the ring centre). The pale spots (low n) are where the ring cuts the slice.', fontsize=10)
    fig.tight_layout(); fig.savefig(OUT / 'fig4_slices.png', dpi=130); plt.close(fig)


# 5. grey soliton on one row
def fig_row():
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    style = {'C row none': (GREY, 'no cost per cell'), 'C row gp': (BLUE, 'borrowed cost'),
             'C row lift': (RED, "lift's own cost"), 'C row lift fast': (PURPLE, "lift's own cost, fast start")}
    for k, (c, lab) in style.items():
        r = RES['C_row'][k]
        rows = np.array(r['rows'])
        fit = rows[rows[:, 0] <= 250]
        ax[0].plot(fit[:, 0], fit[:, 2], color=c, label=lab)
        ts = sorted(r['profiles'], key=float)
        p = np.array(r['profiles'][ts[1]])
        N = len(p)
        pos = int(round(fit[min(len(fit) - 1, int(200 / 10))][1])) % N
        xs = np.arange(-60, 61)
        ax[1].plot(xs, p[(pos + xs) % N], color=c, label=f'{lab}')
    ax[0].set_xlabel('time'); ax[0].set_ylabel('smallest n in the dip')
    ax[0].set_title('Dip depth over time (lower = deeper)', fontsize=10)
    ax[0].legend(fontsize=8, frameon=False)
    ax[1].set_xlabel('cells from the dip'); ax[1].set_ylabel('amount n')
    ax[1].set_title('Dip shape at t = 200', fontsize=10)
    fig.tight_layout(); fig.savefig(OUT / 'fig5_row.png', dpi=130); plt.close(fig)


if __name__ == '__main__':
    fig_gauge(); fig_rates(); fig_price_ring(); fig_slices(); fig_row()
    print('pictures written to figures/')
