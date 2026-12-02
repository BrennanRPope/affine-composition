"""Figures for 6.1.1.30.1. Run after checks.py (reads data.json). python3 figures.py"""
import json, os
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__)); d = json.load(open(os.path.join(here, 'data.json')))
out = lambda n: os.path.join(here, 'figures', n)

# Figure 1: cusp, nodes, smooth curves: the dial k is the node's tangent-slope gap
fig, ax = plt.subplots(1, 4, figsize=(15, 4.2), sharey=True)
xs = np.linspace(-2.2, 2.2, 4000)
def draw(a, c, e, title, color, tang=False):
    f = xs**3 + c*xs**2 + e
    m = f >= 0
    for sgn in (1, -1):
        yy = np.where(m, sgn*np.sqrt(np.where(m, f, 0)), np.nan)
        a.plot(xs, yy, color=color, lw=2)
    if tang and c > 0:
        r = np.sqrt(c); tx = np.linspace(-1.2, 1.2, 10)
        a.plot(tx, r*tx, '--', color='tab:red', lw=1); a.plot(tx, -r*tx, '--', color='tab:red', lw=1)
        a.text(0.25, -2.6, f'tangent slopes ±{r:g}\nk = {2*r:g}', color='tab:red', fontsize=9)
    a.axhline(0, color='0.85', lw=0.6); a.axvline(0, color='0.85', lw=0.6)
    a.set_title(title, fontsize=10); a.set_xlim(-2.2, 2.2); a.set_ylim(-3.2, 3.2)
draw(ax[0], 0, 0, 'cusp  $y^2 = x^3$\nplain addition, k = 0', 'tab:blue')
draw(ax[1], 0.25, 0, 'node  $y^2 = x^2(x + 1/4)$\nthe operation, k = 1', 'tab:blue', True)
draw(ax[2], 1, 0, 'node  $y^2 = x^2(x + 1)$\nthe operation, k = 2', 'tab:blue', True)
draw(ax[3], 1, 0.06, 'smoothed  $y^2 = x^2(x + 1) + 0.06$\nan elliptic curve: level 1 or 2 by prime', 'tab:orange')
fig.suptitle('Figure 1. The dial k is the angle at the pinch: cusp (k = 0) → node (the operation) → smoothed (elliptic curve)', fontsize=11)
fig.tight_layout(); fig.savefig(out('fig1-cusp-node-smooth.png'), dpi=120); plt.close(fig)

# Figure 2: heat map, prime vs knob setting
heat = {int(k): v for k, v in d['heat'].items()}; ps = sorted(heat)
fig, ax = plt.subplots(figsize=(10, 5.2))
for i, p in enumerate(ps):
    ax.scatter([l / p for l in range(p)], [p]*p, s=3, color='0.85')
    ax.scatter([l / p for l in heat[p]], [p]*len(heat[p]), s=18, color='tab:orange')
ax.axvline(0, color='tab:blue', lw=3, alpha=0.5); ax.axvline(1/ps[-1], color='w', lw=0)
ax.text(0.005, ps[-1] + 3, 'λ = 0, the node (the operation): never level 2', color='tab:blue', fontsize=9)
ax.set_xlabel('knob setting λ in the Legendre family $y^2 = x(x-1)(x-λ)$, as λ/p for λ = 0, 1, ..., p − 1')
ax.set_ylabel('prime p'); ax.set_xlim(-0.02, 1.0)
ax.set_title('Figure 2. Level 2 (orange) at each prime: a handful of knob settings, scattered, never at λ = 0 or 1.\nGrey: level 1. Only settings inside the prime field are shown; the rest of the (p − 1)/2 lie in its square.', fontsize=10)
fig.tight_layout(); fig.savefig(out('fig2-level-two-settings.png'), dpi=120); plt.close(fig)

# Figure 3: fixed knob settings across primes
rows = d['rows']
fig, ax = plt.subplots(figsize=(11, 3.6))
labels = [('0', 'λ = 0: the node (the operation)', 'tab:blue', []), ('-1', 'λ = −1: $y^2 = x^3 - x$ (complex multiplication)', 'tab:orange', rows['-1']),
          ('3', 'λ = 3 (no complex multiplication)', 'tab:red', rows['3']), ('5', 'λ = 5 (no complex multiplication)', 'tab:purple', rows['5'])]
for i, (_, lab, col, ps_) in enumerate(labels):
    yy = 3 - i
    ax.scatter(ps_, [yy]*len(ps_), marker='|', s=120, color=col)
    ax.text(3020, yy, f'{lab}: {len(ps_)}', va='center', fontsize=9, color=col)
    if not ps_: ax.text(1500, yy, 'no level-2 primes (always level 1, or plain addition where p divides k)', ha='center', va='center', fontsize=8.5, color=col)
ax.set_yticks([]); ax.set_ylim(-0.6, 3.6); ax.set_xlim(0, 3000); ax.set_xlabel('prime p')
ax.set_title(f'Figure 3. For one knob setting, which primes are level 2 (of {d["nprimes"]} primes below 3000)', fontsize=10)
fig.savefig(out('fig3-primes-per-setting.png'), dpi=120, bbox_inches='tight'); plt.close(fig)

# Figure 4: straight lines vs bent curves
fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
x = np.linspace(-0.95, 0.95, 400)
for a, col in [(0.2, 'tab:blue'), (0.5, 'tab:cyan'), (-0.4, 'tab:green')]:
    ax[0].plot(x, a + x + 1.0*a*x, color=col, label=f'a = {a}')
    ax[1].plot(x, (a*np.sqrt(1 - x**4) + x*np.sqrt(1 - a**4)) / (1 + a**2 * x**2), color=col, label=f'a = {a}')
ax[0].set_title('4a. the operation, k = 1: x ↦ a + x + k·a·x\nevery element is a straight line y = m·x + b', fontsize=10)
ax[1].set_title('4b. the lemniscate\'s addition: x ↦ a ⊕ x\nthe elements bend (level 2 at p = 3 mod 4)', fontsize=10)
for a_ in ax: a_.plot(x, x, ':', color='0.6', lw=0.8); a_.legend(fontsize=8); a_.set_xlabel('x'); a_.axhline(0, color='0.9'); a_.axvline(0, color='0.9')
fig.suptitle('Figure 4. What the bigger rule costs: straight lines force the operation (Lean), so a level-2 rule must bend', fontsize=11)
fig.tight_layout(); fig.savefig(out('fig4-straight-vs-bent.png'), dpi=120); plt.close(fig)
print('4 figures written')
