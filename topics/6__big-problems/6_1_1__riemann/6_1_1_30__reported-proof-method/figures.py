"""Figures for 6.1.1.30. Run after checks.py (reads data.json). python3 figures.py"""
import json, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
here = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(here, 'data.json')))
ns = d['ns']; out = lambda n: os.path.join(here, 'figures', n)

# Figure 1: the staircase and the smooth ramp
fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
nn = list(range(1, len(d['legendre3']) + 1))
ax[0].step(nn, d['legendre3'], where='post', color='0.5', label='$v_3(n!)$: Legendre\'s staircase (floors)')
ax[0].plot(nn, [n / 2 for n in nn], ':', color='0.5', label='$n/(p-1) = n/2$')
ax[0].plot(ns, d['curves']['3'], 'o', ms=3, color='tab:orange', label='$v_3(A_n)$, lemniscate derivatives')
ax[0].plot(nn, [3 * n / 8 for n in nn], '-', color='tab:orange', lw=1, label='smooth line $np/(p^2-1) = 3n/8$')
ax[0].set_xlim(0, 120); ax[0].set_ylim(0, 62)
ax[0].set_title('1a. p = 3: the factorial jumps; the lemniscate follows a line', fontsize=10)
ax[0].set_xlabel('n'); ax[0].set_ylabel('exponent of 3'); ax[0].legend(fontsize=8)
for q, c in [('3', 'tab:orange'), ('7', 'tab:red'), ('11', 'tab:purple')]:
    p = int(q)
    ax[1].plot(ns, [v - n * p / (p * p - 1) for v, n in zip(d['curves'][q], ns)], '-', color=c, lw=1, label=f'inert p = {q}')
ax[1].axhline(0, color='0.6', lw=0.8)
ax[1].set_title('1b. gap from the smooth line stays bounded (inert primes)', fontsize=10)
ax[1].set_xlabel('n'); ax[1].set_ylabel('$v_p(A_n) - np/(p^2-1)$'); ax[1].legend(fontsize=8)
fig.suptitle('Figure 1. Why the paper swaps n! for curve derivatives: smooth exponents instead of floors', fontsize=11)
fig.tight_layout(); fig.savefig(out('fig1-staircase-vs-ramp.png'), dpi=130); plt.close(fig)

# Figure 2: inert, split, and the operation
fig, ax = plt.subplots(figsize=(8.5, 4.8))
for q, c, st in [('3', 'tab:orange', '-'), ('7', 'tab:red', '-'), ('11', 'tab:purple', '-'), ('5', 'tab:blue', '--'), ('13', 'tab:cyan', '--')]:
    kind = 'inert' if int(q) % 4 == 3 else 'split'
    ax.plot(ns, d['curves'][q], st, color=c, label=f'lemniscate, {kind} p = {q}')
ax.plot(ns, [0] * len(ns), '-', color='tab:green', lw=3, alpha=0.5, label='the operation, k = 6: $v_p(6^{n-1}) = 0$ for every p > 3')
ax.set_xlabel('n'); ax.set_ylabel('$v_p$ of the n-th derivative at 0')
ax.set_title('Figure 2. Derivatives gain primes only at inert primes (height 2).\nThe operation\'s exponential gains none beyond the primes of k (height 1, like split primes)', fontsize=10)
ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(out('fig2-inert-split-operation.png'), dpi=130); plt.close(fig)

# Figure 3: the height ladder
fig, ax = plt.subplots(figsize=(9, 5)); ax.axis('off'); ax.set_xlim(0, 10); ax.set_ylim(0, 10)
rungs = [(8.3, 'height infinite', 'additive: a + b  (the operation at k = 0, or k divisible by p)', '[p](a) = 0 mod p', 'tab:blue'),
         (5.6, 'height 2', 'supersingular elliptic: the lemniscate at inert p (3, 7, 11, ...)', 'lemniscate [3] leads $t^9$, [7] leads $t^{49}$', 'tab:orange'),
         (2.9, 'height 1', 'multiplicative: a + b + k ab with p not dividing k\n(also the lemniscate at split p 5, 13, ...)', '[p](a) leads $a^p$', 'tab:blue')]
for yy, h, desc, lead, c in rungs:
    ax.add_patch(FancyBboxPatch((0.3, yy - 0.9), 9.4, 1.8, boxstyle='round,pad=0.05', fc='white', ec=c, lw=2))
    ax.text(0.6, yy + 0.35, h, fontsize=12, weight='bold', color=c)
    ax.text(0.6, yy - 0.35, desc, fontsize=9, va='center')
    ax.text(9.5, yy + 0.35, lead, fontsize=9, ha='right', color='0.3')
ax.annotate('', xy=(5, 4.6), xytext=(5, 3.85), arrowprops=dict(arrowstyle='->', color='tab:red', lw=2))
ax.text(5.15, 4.15, 'the rung the proof needs; no polynomial operation reaches it', fontsize=8.5, color='tab:red')
ax.text(5, 0.6, 'Figure 3. The ladder of one-variable formal group laws at a prime p. Blue: the operation\'s rungs. Orange: the proof\'s engine.', ha='center', fontsize=9)
fig.savefig(out('fig3-height-ladder.png'), dpi=130, bbox_inches='tight'); plt.close(fig)

# Figure 4: the proof's pipeline, coloured by contact with the operation
steps = [('1. Zeros to primes', 'RH follows from a\none-sided bound on\na smoothed prime-\npower sum G(x)', 'none'),
         ('2. Chebyshev', 'a nonzero integer\nholds its primes:\nsum e_p log p\n<= log|integer|', 'none'),
         ('3. Smooth exponents', 'derivatives of a\nCM curve\'s functions;\nformal group at\ninert p (height 2)', 'touch'),
         ('4. Theta series', 'theta series on\nlattices of linear\nmaps; Gaussian\nsize bound', 'none'),
         ('5. Inequality (M)', 'divisibility\nagainst size;\nquoted from a\nLean development', 'none'),
         ('6. Balance', 'm copies leave\nerrors x/m and m;\nm ~ sqrt x gives\nexponent 1/2', 'none')]
fig, ax = plt.subplots(figsize=(12, 4.2)); ax.axis('off'); ax.set_xlim(0, 12); ax.set_ylim(0, 5)
for i, (h, body, kind) in enumerate(steps):
    x0 = 0.15 + i * 1.98; c = {'none': '0.55', 'touch': 'tab:orange'}[kind]
    ax.add_patch(FancyBboxPatch((x0, 1.3), 1.78, 2.6, boxstyle='round,pad=0.04', fc='white', ec=c, lw=2))
    ax.text(x0 + 0.89, 3.55, h, ha='center', fontsize=8.5, weight='bold', color=c)
    ax.text(x0 + 0.89, 2.45, body, ha='center', va='center', fontsize=8)
    if i < 5: ax.annotate('', xy=(x0 + 1.98, 2.6), xytext=(x0 + 1.8, 2.6), arrowprops=dict(arrowstyle='->', color='0.4'))
ax.text(4.99, 0.9, 'the operation is the height-1 rung below this step', ha='center', fontsize=8, color='tab:orange')
ax.text(6, 0.25, 'Figure 4. The proof\'s steps as the paper\'s Part I gives them. Orange: where the operation touches (as known math). Grey: no contact found.', ha='center', fontsize=9)
fig.savefig(out('fig4-proof-pipeline.png'), dpi=130, bbox_inches='tight'); plt.close(fig)
print('4 figures written')
