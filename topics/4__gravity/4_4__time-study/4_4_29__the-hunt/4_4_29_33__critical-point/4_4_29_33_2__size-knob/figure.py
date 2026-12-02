"""Draws figures/sk1_size_knob.png from results.json."""
import json, numpy as np, matplotlib, matplotlib.ticker
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = json.load(open('results.json'))
blue, dark, warm, grey, ink = '#3d7cc9', '#1f3f73', '#e08a1e', '#c3cad3', '#44505c'
def clean(ax):
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
fig, axs = plt.subplots(1, 4, figsize=(21, 5.6))
fig.suptitle("Can the slope's own size |1 + k·a|² set the knob that holds a clock's size? Three readings, and none fixes it:\n"
             "a lasting clock makes the knob infinite, a stretch fair to the operation leaves it free, and the clock's rate (gravity's field) forbids it",
             fontsize=12.5)
ax = axs[0]; n = np.arange(0, 1001)
for m, c, lab in ((1.01, warm, 'size 1.01'), (1.0, dark, 'size 1'), (0.99, blue, 'size 0.99')):
    ax.semilogy(n, m**n, color=c, lw=2, label=lab)
ax.set_xlabel('ticks (the slope multiplies the clock once a tick)'); ax.set_ylabel("the clock's size")
ax.legend(frameon=False); ax.set_title('1. Lasting clock: only size 1 lasts (knob infinite)', loc='left', fontsize=11); clean(ax)
ax = axs[1]; r = np.linspace(0.05, 1.8, 300)
ax.plot(r, (r**2 - 1)**2, color=grey, lw=3, label='borrowed:\n(|m|² − 1)²')
ax.plot(r, np.log(r**2)**2, color=warm, lw=2, label='stretch fair to\nthe operation:\n(ln|m|²)²')
ax.set_ylim(0, 4.5); ax.set_xlabel("slope's size |m|"); ax.set_ylabel('cost of the stretch (knob = 1)')
ax.legend(frameon=False, loc='upper center', fontsize=9); ax.set_title('2. The shape comes out near size 1...', loc='left', fontsize=11); clean(ax)
ax = axs[2]; S = R['S2']; l = np.array(S['lam'])
ax.loglog(l, S['gl'], 'o', color=grey, ms=9, label='borrowed shape')
ax.loglog(l, S['log'], 'o', color=warm, ms=7, label='stretch shape')
x = np.logspace(np.log10(0.008), np.log10(0.13), 30)
ax.loglog(x, S['gl_const'] / np.sqrt(x), color=grey, lw=1); ax.loglog(x, S['log_const'] / np.sqrt(x), color=warm, lw=1)
ax.set_xlabel('knob'); ax.set_ylabel('core radius (cells)'); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax.legend(frameon=False); ax.set_title('3. ...but the knob still sets the width', loc='left', fontsize=11); clean(ax)
ax = axs[3]; T = R['S3']; l = np.array([t['lam'] for t in T])
ax.loglog(l, [t['core'] for t in T], 'o-', color=dark, lw=2, label='particle core radius')
ax.loglog(l, [t['range'] for t in T], 's-', color=warm, lw=2, label="gravity's reach, if size is the clock's rate")
ax.text(0.022, 0.75, f"measured: gravity reaches at least\n{R['S3_needed']:.0e} times a particle's width", fontsize=9.5, color=ink)
ax.set_xlabel('knob'); ax.set_ylabel('cells'); ax.set_ylim(0.5, 30); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax.legend(frameon=False); ax.set_title("4. Clock's rate: a knob would cut gravity short", loc='left', fontsize=11); clean(ax)
plt.tight_layout(rect=[0, 0, 1, 0.88]); plt.savefig('figures/sk1_size_knob.png', dpi=110, facecolor='white')
