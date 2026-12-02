"""3.3.3.2 figure: reads curves.npz (from checks.py) and draws figures/tf1_threads_from_products.png."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

d = np.load('curves.npz')
fig, ax = plt.subplots(2, 2, figsize=(12, 9))

a = ax[0, 0]
a.plot(d['th'] / (np.pi / 2), d['trade'], color='tab:blue', lw=2.5)
a.set_xlabel('how much the meeting swaps (0 = no trade, 1 = full swap)')
a.set_ylabel('thread strength left behind')
a.set_title('1. A meeting ties up-and-down\nevery trade leaves a thread, except none and a full swap', fontsize=11)
a.set_ylim(-0.03, 1.05); a.grid(alpha=0.3)
ins = a.inset_axes([0.33, 0.1, 0.34, 0.36])
ins.hist(d['rnd'], bins=30, color='tab:purple')
ins.axvline(0, color='k', lw=2)
ins.set_title('1000 random meetings', fontsize=8)
ins.set_xlabel('mean thread', fontsize=8); ins.tick_params(labelsize=7)
ins.set_xlim(-0.05, 0.75)
ins.text(0.02, ins.get_ylim()[1] * 0.75, 'local\nturns\nonly', fontsize=7)

a = ax[0, 1]
ticks = np.arange(0, 1200)
tau = d['ts'] / (np.pi / 2)
ab = np.concatenate([np.ones(600), np.interp(np.linspace(0, 1, 300), tau, d['ab']), np.full(300, d['ab'][-1])])
cb = np.concatenate([np.zeros(600), np.interp(np.linspace(0, 1, 300), tau, d['cb']), np.full(300, d['cb'][-1])])
a.plot(ticks, ab, color='tab:blue', lw=2.5, label='A to B')
a.plot(ticks, cb, color='tab:orange', lw=2.5, label='outsider C to B')
a.axvspan(0, 600, color='tab:blue', alpha=0.06)
a.axvspan(600, 900, color='tab:orange', alpha=0.08)
a.text(300, 0.5, "ends move apart:\nonly their own turns,\nthread doesn't change", ha='center', fontsize=9)
a.text(750, 0.08, "A trades\nwith C", ha="center", fontsize=9)
a.set_xlabel('ticks after the meeting'); a.set_ylabel('thread strength')
a.set_title('2. The thread outlives the meeting\nuntil an outside trade takes it over', fontsize=11)
a.legend(loc='lower left'); a.set_ylim(-0.03, 1.08); a.grid(alpha=0.3)

a = ax[1, 0]
a.plot(d['eps'], d['mism'], color='tab:red', lw=2.5)
a.plot([0], [0], 'o', color='tab:green', ms=10)
a.annotate('the projection: the only\nreading that keeps its entry\nand gives the half-turn chances', (0, 0), (0.15, 0.9),
           arrowprops=dict(arrowstyle='->'), fontsize=9)
a.set_xlabel('how far the reading leans off its own line (e)')
a.set_ylabel('worst chance error over 400 records')
a.set_title('3. The reading is forced\nany other way of reading the pair gets the chances wrong', fontsize=11)
a.grid(alpha=0.3)

a = ax[1, 1]
o = np.argsort(d['ths'])
a.scatter(d['ths'], d['beforeB'], s=6, color='tab:gray', alpha=0.5, label='B before A is read')
a.plot(d['ths'][o], np.sqrt(1 - d['ths'][o] ** 2), color='k', lw=1, ls='--', label='sqrt(1 - thread²)')
a.plot([0, 1], [1, 1], color='tab:green', lw=3, label='B after A is read (every record)')
a.set_xlabel('thread strength of the pair'); a.set_ylabel("how settled B is (1 = fully)")
a.set_title("4. Reading one end settles both\nB goes from as unsettled as the thread is strong to fully settled", fontsize=11)
a.legend(loc='lower left', fontsize=9); a.set_ylim(-0.03, 1.08); a.grid(alpha=0.3)

fig.suptitle("Axiom 4's last two parts, from axioms 6 and 7", fontsize=14)
fig.tight_layout()
fig.savefig('figures/tf1_threads_from_products.png', dpi=110)
print('wrote figures/tf1_threads_from_products.png')
