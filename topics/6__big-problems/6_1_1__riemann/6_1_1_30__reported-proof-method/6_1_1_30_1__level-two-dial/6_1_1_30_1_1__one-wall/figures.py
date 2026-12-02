"""Figures for 6.1.1.30.1.1. Run after checks.py (reads data.json). python3 figures.py"""
import json, os
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from fractions import Fraction as Q
here = os.path.dirname(os.path.abspath(__file__)); d = json.load(open(os.path.join(here, 'data.json')))
out = lambda n: os.path.join(here, 'figures', n)
xs = np.linspace(-4, 4, 400)

def frame(a, lim=4):
    xs = np.linspace(-lim, lim, 400)
    a.axhline(0, color='0.85', lw=0.6); a.axvline(0, color='0.85', lw=0.6)
    a.plot(xs, xs, ':', color='0.5', lw=1)
    a.set_xlim(-lim, lim); a.set_ylim(-lim, lim); a.set_aspect('equal')
    a.set_xlabel('x'); a.set_ylabel('y')

# Figure 1: every tilted line pins a point, and closure makes that point the wall
fig, ax = plt.subplots(figsize=(6.4, 6.0))
frame(ax)
k = 1.0
for a in [-3, -2, -0.5, 0.5, 1, 2]:
    ax.plot(xs, (1 + k*a)*xs + a, color='tab:blue', lw=1.6, alpha=0.85)
ax.plot(xs, 0*xs - 1, color='tab:orange', lw=2.4)
ax.plot([-1], [-1], 'o', ms=11, color='tab:red', zorder=5)
ax.annotate('the wall −1/k: the one element\nwith slope 0 (orange line)', (-1, -1), (0.4, -3.4),
            color='tab:red', fontsize=9, arrowprops=dict(arrowstyle='->', color='tab:red'))
ax.text(-3.85, 3.3, 'dotted: y = x, where a line\npins its point', fontsize=9, color='0.35')
ax.set_title('Every tilted line pins one point.\nChaining forces slope 0 there, so with one wall all pin the same point', fontsize=10)
fig.tight_layout(); fig.savefig(out('fig1-pinned-point.png'), dpi=130); plt.close(fig)

# Figure 2: what the two conditions rule out
fig, ax = plt.subplots(1, 2, figsize=(11, 5.2))
frame(ax[0])
ax[0].plot(xs, xs, color='tab:blue', lw=2)
for a in [-3, -1.5, 1, 2.5]:
    ax[0].plot(xs, 0*xs + a, color='tab:orange', lw=1.6)
ax[0].set_title('Many walls (G3): every nonzero element sends\neverything to one point. Closed, not the operation', fontsize=10)
frame(ax[1])
for a in range(-3, 4):
    s = 1 if a % 2 == 0 else -1
    ax[1].plot(xs, s*xs + a, color='tab:blue' if s == 1 else 'tab:purple', lw=1.5, alpha=0.85)
ax[1].plot([0.5], [0.5], 'o', ms=10, mfc='white', mec='tab:red', mew=2, zorder=5)
ax[1].annotate('a = 1 would pin x = 1/2:\nnot a whole number', (0.5, 0.5), (1.0, -3.3), color='tab:red', fontsize=9,
               arrowprops=dict(arrowstyle='->', color='tab:red'))
ax[1].set_title('Whole numbers (G4): slope (−1)^a is closed with no wall.\nIts pinned points fall between the numbers', fontsize=10)
fig.tight_layout(); fig.savefig(out('fig2-what-the-conditions-rule-out.png'), dpi=130); plt.close(fig)

# Figure 3: two dials mixed: the composite pins a third point, and order matters
fig, ax = plt.subplots(figsize=(6.4, 6.0))
frame(ax, 6)
xs5 = np.linspace(-6, 6, 400)
for a in [-2, 1, 2]:
    ax.plot(xs5, (1 + a)*xs5 + a, color='tab:blue', lw=1.3, alpha=0.7)
for b in [-2, 1, 3]:
    ax.plot(xs5, (1 - b/2)*xs5 + b, color='tab:green', lw=1.3, alpha=0.7)
pin = float(Q(d['G5']['pin'])); m = 3 * Q(-1, 2); c = float(Q(d['G5']['icpt']))
ax.plot(xs5, float(m)*xs5 + c, color='tab:red', lw=2.4)
for p, col, lab, off in [(-1, 'tab:blue', 'wall of dial k = 1', (-4.8, -2.4)), (2, 'tab:green', 'wall of dial k = −1/2', (2.4, 0.4)),
                         (pin, 'tab:red', 'the composite pins\na third point', (0.2, 5.0))]:
    ax.plot([p], [p], 'o', ms=10, color=col, zorder=5)
    ax.annotate(lab, (p, p), off, color=col, fontsize=9, arrowprops=dict(arrowstyle='->', color=col))
ax.set_title('Mixing dials: b = 3 on k = −1/2 first, then a = 2 on k = 1.\nThe result (red) is on neither dial, and the other order differs', fontsize=10)
fig.tight_layout(); fig.savefig(out('fig3-two-dials.png'), dpi=130); plt.close(fig)
print('wrote 3 figures')
