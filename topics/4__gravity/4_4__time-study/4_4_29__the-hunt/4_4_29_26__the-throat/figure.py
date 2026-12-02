"""Draws figures/th1_throat.png (run checks.py first)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.integrate import cumulative_trapezoid
res = json.load(open('results.json'))
B, O, G, K, L, R, P = '#3d7cc9', '#e08a1e', '#2a9d6f', '#2b3440', '#c3cad3', '#c8553d', '#8a63b8'
def clean(ax):
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
fig, axs = plt.subplots(1, 4, figsize=(22, 5.8))
fig.suptitle("The exponential clock and rulers where general relativity has a black hole: a throat 1.36 times the horizon's size, nothing infinite at any place,\n"
             "but a falling body is torn apart at the far end; shadow 4.6% wider, ringdown about 4% lower, tidal squeeze zero and no echoes (test fields)", fontsize=12.5)
ax = axs[0]; r = np.linspace(0.12, 6, 800)
ax.plot(r, r*np.exp(1/r), color=B, lw=2.4, label='ours: R = r e^(M/r)')
rs = np.linspace(0.5, 6, 400); ax.plot(rs, rs*(1 + 1/(2*rs))**2, color=K, lw=1.6, ls='--', label='Schwarzschild (same r): stops at the horizon')
ax.scatter([1], [np.e], color=B, zorder=5); ax.annotate('throat: R = eM = 2.72M\nclock runs at 1/e', (1, np.e), (1.6, 6.3), fontsize=9.5, color=B, arrowprops=dict(arrowstyle='-', color=B))
ax.scatter([0.5], [2], color=K, zorder=5); ax.annotate('horizon: R = 2M\nclock stops', (0.5, 2), (0.15, 0.5), fontsize=9.5, color=K, arrowprops=dict(arrowstyle='-', color=K))
ax.text(0.15, 8.6, 'the bag: spheres grow\nagain toward the far end', fontsize=9.5, color=K)
ax.set_ylim(0, 10); ax.set_xlim(0, 6); ax.set_xlabel('r (isotropic), units of M'); ax.set_ylabel('size of spheres, R / M')
ax.legend(frameon=False, fontsize=9, loc='lower right'); ax.set_title('1. A throat, not a hole', fontsize=11, loc='left'); clean(ax)
ax = axs[1]; rr = np.logspace(-1.6, 1, 600)
Kex = 4*(7 - 16*rr + 12*rr**2)*np.exp(-4/rr)/rr**8
tide = np.abs((1 - 1/rr)*np.exp(-2/rr)/rr**4 + (np.exp(2/rr) - 1)*(-np.exp(-2/rr)/rr**4))
ax.loglog(rr, Kex, color=G, lw=2.2, label='curvature scalar (Kretschmann)')
ax.loglog(rr, tide, color=R, lw=2.2, label='sideways tide on a falling body')
ax.axvline(1, color=L, lw=1); ax.text(1.05, 1e-6, 'throat', fontsize=9, color=K)
ax.text(0.026, 3e-1, 'far end', fontsize=9, color=K)
ax.set_ylim(1e-8, 1e7); ax.set_xlabel('r, units of M (far end at left)'); ax.set_ylabel('size (units of 1/M²)')
ax.legend(frameon=False, fontsize=9, loc='upper right'); ax.set_title('2. Nothing infinite at any place, except a faller\'s tide', fontsize=11, loc='left'); clean(ax)
ax = axs[2]
rE = np.linspace(0.08, 40, 20000); rsE = cumulative_trapezoid(np.exp(2/rE), rE, initial=0); rsE -= np.interp(2, rE, rsE)
RE = rE*np.exp(1/rE)
dR = np.gradient(RE, rsE); d2R = np.gradient(dR, rsE); VE = np.exp(-2/rE)*6/RE**2 + d2R/RE
Rs_ = np.linspace(2.0005, 60, 20000); f = 1 - 2/Rs_; rsS = Rs_ + 2*np.log(Rs_/2 - 1); rsS -= 3 + 2*np.log(0.5)
VS = f*(6/Rs_**2 + 2/Rs_**3)
ax.plot(rsE, VE, color=B, lw=2.2, label='ours (peak at the photon ring)'); ax.plot(rsS, VS, color=K, lw=1.6, ls='--', label='Schwarzschild')
ax.set_xlim(-25, 25); ax.set_ylim(-0.005, 0.27); ax.set_xlabel('wave position r*, units of M (photon ring at 0)'); ax.set_ylabel('barrier for waves, l = 2')
ax.text(-24, 0.2, 'inward the barrier falls to zero\nand nothing reflects: no echoes', fontsize=9.5, color=K)
ax.text(8, 0.14, f"ringdown (test scalar, l = 2):\nours  Mω = {res['T5']['wE'][0]:.3f} − {abs(res['T5']['wE'][1]):.3f}i\nGR    Mω = {res['T5']['wS'][0]:.3f} − {abs(res['T5']['wS'][1]):.3f}i\n4% lower and 5% slower to die", fontsize=9.5, color=K)
ax.legend(frameon=False, fontsize=9, loc='upper right'); ax.set_title('3. Ringdown: a lower tone, no echoes', fontsize=11, loc='left'); clean(ax)
ax = axs[3]; ax.set_aspect('equal'); th = np.linspace(0, 2*np.pi, 400)
ax.fill(res['T4']['b']*np.cos(th), res['T4']['b']*np.sin(th), color=B, alpha=0.25, lw=0)
ax.plot(res['T4']['b']*np.cos(th), res['T4']['b']*np.sin(th), color=B, lw=2, label=f"ours: shadow radius 2eM = {res['T4']['b']:.2f}M")
ax.plot(res['T4']['b_GR']*np.cos(th), res['T4']['b_GR']*np.sin(th), color=K, lw=1.5, ls='--', label=f"GR: 3√3 M = {res['T4']['b_GR']:.2f}M")
ax.plot(np.e*np.cos(th), np.e*np.sin(th), color=B, lw=1, ls=':'); ax.text(-1.1, -0.3, 'throat', fontsize=9, color=B)
ax.set_xlim(-7.5, 7.5); ax.set_ylim(-7.5, 7.5); ax.axis('off')
ax.legend(frameon=False, fontsize=9, loc='lower center', bbox_to_anchor=(0.5, -0.12))
ax.set_title('4. The shadow: 4.6% wider', fontsize=11, loc='left')
plt.tight_layout(rect=[0, 0, 1, 0.88]); plt.savefig('figures/th1_throat.png', dpi=105); plt.close()
