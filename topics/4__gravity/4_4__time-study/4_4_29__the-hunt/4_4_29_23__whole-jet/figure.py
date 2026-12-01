"""Draws figures/wj1_whole_jet.png and figures/wj2_strings.png from results.json (run checks.py first)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
r = json.load(open('results.json'))
B, O, G, K, L, R = '#3d7cc9', '#e08a1e', '#2a9d6f', '#2b3440', '#c3cad3', '#c8553d'
def clean(ax):
    for sd in ['top', 'right']: ax.spines[sd].set_visible(False)

fig, axs = plt.subplots(1, 4, figsize=(20, 5.2))
fig.suptitle("The whole jet on the gravity clock: the operation composes clock slowdowns into the lift, e^(-U), with every order fixed.\n"
             "It matches general relativity wherever the solar system can see, every rung above it is ruled out by Mercury, "
             "and the lift parts from GR only in strong fields.", fontsize=12.5)
ax = axs[0]; ru = r['J1']['rungs']
ax.bar([d['h'] for d in ru], [d['arcsec'] for d in ru], color=[G] + [R]*3, width=0.6)
ax.axhline(42.98, color=K, lw=1.2, ls='--'); ax.text(1.35, 38.5, "measured 43\"", color=K, fontsize=9.5)
for d in ru: ax.text(d['h'], d['arcsec'] + 1.2, f"{d['arcsec']:.1f}\"", ha='center', fontsize=10)
ax.set_xticks([1, 2, 3, 4]); ax.set_xticklabels(['lift\n(exp)', 'next rung\n(exp of exp)', 'rung 3', 'rung 4'])
ax.set_ylim(0, 72); ax.set_ylabel("Mercury's turn, arcseconds a century")
ax.set_title("1. Each rung above the lift adds 7\": ruled out", fontsize=11, loc='left'); clean(ax)
ax = axs[1]; rows = r['J2']['rows']; n = np.array([d['n'] for d in rows])
ax.bar(n - 0.2, [abs(d['gtt_lift_f']) for d in rows], 0.4, color=G, label='lift: 2^n / n!')
ax.bar(n + 0.2, [abs(d['gtt_gr_f']) for d in rows], 0.4, color=B, label='GR: n / 2^(n-2)')
ax.set_yscale('log'); ax.set_ylim(4e-3, 6); ax.axvspan(-0.5, 2.5, color=L, alpha=0.35, lw=0)
ax.text(1, 3.2, 'agree (solar system)', ha='center', fontsize=9.5, color=K)
ax.text(4.3, 1.1, 'differ from U^3 on: the lift\'s\nterms shrink fast (it never\nblows up); GR\'s series stops\nat the horizon (U = 2)', fontsize=9, color=K)
ax.set_xlabel('order n of the clock\'s jet (term U^n)'); ax.set_ylabel('size of the U^n term in the clock, g_tt')
ax.legend(frameon=False, fontsize=9.5, loc='lower left'); ax.set_title('2. The clock\'s whole jet, order by order', fontsize=11, loc='left'); clean(ax)
ax = axs[2]; sz = r['J4']['sizes']
ax.barh(range(len(sz)), [d['rate_diff'] for d in sz], color=[L]*5 + [O]); ax.set_xscale('log')
ax.set_yticks(range(len(sz))); ax.set_yticklabels([d['body'] for d in sz], fontsize=9.5)
for i, d in enumerate(sz): ax.text(d['rate_diff']*2, i, f"{d['rate_diff']:.0e}", va='center', fontsize=9)
ax.set_xlim(1e-32, 1); ax.set_xlabel('how much the lift\'s clock rate differs from GR\'s')
ax.set_title('3. Too small to see until a neutron star', fontsize=11, loc='left'); clean(ax)
ax = axs[3]; ns = r['J4']['neutron']; C = np.linspace(0.01, 0.36, 200)
zg = 1/np.sqrt(1 - 2*C) - 1
from scipy.optimize import brentq
ze = [np.exp(brentq(lambda x: x*np.exp(-x) - c, 1e-9, 1)) - 1 for c in C]
ax.plot(C, zg, color=B, lw=2, label='GR'); ax.plot(C, ze, color=G, lw=2, label='lift')
ax.axvspan(0.15, 0.25, color=L, alpha=0.35, lw=0); ax.text(0.155, 0.95, 'typical\nneutron stars', fontsize=9, color=K)
ax.set_xlabel('compactness M/R'); ax.set_ylabel('surface redshift z'); ax.set_ylim(0, 1.8)
ax.text(0.012, 1.25, f"black hole shadow: lift 2e M = {r['J4']['shadow_lift']:.2f} M,\nGR 3√3 M = {r['J4']['shadow_gr']:.2f} M (+4.6%);\n"
        f"lift has no horizon (a throat at e M)", fontsize=9, color=K)
ax.legend(frameon=False, fontsize=9.5, loc='upper left'); ax.set_title('4. Strong fields part the two', fontsize=11, loc='left'); clean(ax)
plt.tight_layout(rect=[0, 0, 1, 0.9]); plt.savefig('figures/wj1_whole_jet.png', dpi=110); plt.close()

fig, axs = plt.subplots(1, 4, figsize=(20, 5.2))
fig.suptitle("Strings and the net: frame sync on a chain of clocks has a string's modes (sine shapes with 1, 2, 3, ... humps).\n"
             "It rings 1 : 2 : 3 like a plucked string only if a clock's rate of change carries momentum; "
             "the relaxing sync behind gravity's statics just fades.", fontsize=12.5)
ax = axs[0]; md = np.array(r['J6']['modes']); x = np.arange(md.shape[1])
for i, c in enumerate([B, G, O, R]):
    v = md[i]/np.abs(md[i]).max(); ax.plot(x, v - 2.4*i, color=c, lw=2); ax.axhline(-2.4*i, color=L, lw=0.8)
    ax.text(x[-1] + 2, -2.4*i, f'mode {i+1}', va='center', fontsize=9.5, color=c)
ax.set_yticks([]); ax.set_xlabel('clock along the chain')
ax.set_title('1. The shapes sync only rescales\n(its eigenvectors)', fontsize=11, loc='left'); clean(ax)
ax = axs[1]; nn = np.array(r['J6']['n'])
ax.plot(nn, nn, color=L, lw=6, label='plucked string 1 : 2 : 3')
ax.plot(nn, r['J6']['ring'], 'o-', color=G, lw=2, label='ringing sync')
ax.plot(nn[:6], r['J6']['rotate'][:6], 's--', color=O, lw=1.5, label='rotating sync (n²: a particle in a box)')
ax.set_xlabel('mode n'); ax.set_ylabel('frequency, in units of mode 1'); ax.set_ylim(0, 14)
ax.legend(frameon=False, fontsize=9.5); ax.set_title('2. Ringing sync keeps a string\'s series', fontsize=11, loc='left'); clean(ax)
ax = axs[2]; t = np.arange(len(r['J6']['trace_ring']))*r['J6']['dt']
ax.plot(t, r['J6']['trace_ring'], color=G, lw=1.5, label='ringing: the pluck runs off as a wave, echoes back'); ax.plot(t, r['J6']['trace_relax'], color=B, lw=2, label='relaxing: only fades')
ax.axhline(0, color=L, lw=0.8); ax.set_xlabel('time'); ax.set_ylabel('one plucked clock\'s offset')
ax.legend(frameon=False, fontsize=9.5); ax.set_title('3. Pluck one spot and watch it', fontsize=11, loc='left'); clean(ax)
ax = axs[3]; s = np.linspace(0, 4, 300)
ax.plot(s, np.exp(-0.5*s), color=B, lw=2, label='e^(-s/2): real rate (the lift, gravity\'s clock)')
ax.plot(s, np.cos(3*s), color=G, lw=2, label='Re e^(3is): imaginary rate (a string mode)')
ax.axhline(0, color=L, lw=0.8); ax.set_ylim(-1.3, 1.6); ax.set_xlabel('position or time')
ax.text(0.05, -1.22, 'both are the one shape that change only rescales;\neach has a whole infinite jet fixed by one number', fontsize=9.5, color=K)
ax.legend(frameon=False, fontsize=9.5, loc='upper right'); ax.set_title('4. Jets and modes meet in the exponential', fontsize=11, loc='left'); clean(ax)
plt.tight_layout(rect=[0, 0, 1, 0.9]); plt.savefig('figures/wj2_strings.png', dpi=110); plt.close()
