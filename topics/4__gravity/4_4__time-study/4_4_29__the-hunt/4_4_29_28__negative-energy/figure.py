"""Figure for 4.4.29.28 (reads results.json and the .npz files that checks.py saves). python3 figure.py"""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = json.load(open('results.json'))
fig, ax = plt.subplots(2, 3, figsize=(16, 9.5)); ax = ax.ravel()

# 1 the record: deficit vs bits
rows = R['T2']['rows']; cap = R['T2']['distance'][4][1]
bits = [r['bits_about_alice'] for r in rows]
ax[0].plot(bits, [r['deficit'] / cap for r in rows], 'o-', c='tab:blue', label="record used: Bob's cell goes below")
ax[0].plot(bits, [r['blind'] / cap for r in rows], 's--', c='tab:red', label="record erased first: only goes up")
ax[0].axhline(-1, c='gray', lw=.8, ls=':'); ax[0].axhline(0, c='k', lw=.6); ax[0].text(3, -0.93, 'perfect record', fontsize=8, color='gray')
ax[0].set_xlabel("bits the record holds about Alice's cell"); ax[0].set_ylabel("energy at Bob vs the vacuum (-1 = perfect record)")
ax[0].set_title("1. A low needs a record, and the depth saturates\n(chain of sync springs, Bob 6 cells from Alice)")
ax[0].legend(fontsize=8, loc='center right')

# 2 the refill
d = np.load('pictures.npz'); s0 = -d['ev_reg'][0]
ax[1].plot(d['ts'], d['ev_reg'] / s0, c='tab:blue', label="Bob's cells (x deficit)")
ax[1].axhline(0, c='k', lw=.6); ax[1].axvline(5, c='gray', ls=':', lw=.8); ax[1].text(5.2, -0.8, "Alice's write\nenergy arrives", fontsize=8)
ax[1].set_ylim(-4, 4); ax[1].text(3, 3.3, 'then up to %.0fx the low (interest)' % R['T3']['peak_over_deficit'], fontsize=8); ax[1].set_xlim(0, 15)
ax[1].set_xlabel('time (cells of light travel)'); ax[1].set_ylabel('energy at Bob / size of the low')
ax[1].set_title("2. Nothing is erased, yet the low fills\n(the record's write cost arrives and overpays)")
ax[1].legend(fontsize=8)

# 3 how deep for how long
q = np.array(R['T4']['rows']); tt = np.linspace(1, 8, 100)
ax[2].loglog(tt, 1 / (24 * np.pi * tt ** 2), c='gray', label='Flanagan 1997 bound')
ax[2].loglog(q[:, 0], -q[:, 1], 'o', c='tab:blue', label='deepest low the chain allows')
ax[2].set_xlabel('time window t0'); ax[2].set_ylabel('depth below the vacuum')
ax[2].set_title("3. Borrow big only briefly\n(depth x window^2 is capped)"); ax[2].legend(fontsize=8)

# 4 holding time
tab = np.array(R['T6']['table']); GM = 4.93e-6; yr = 3.156e7
ax[3].semilogy(1 / tab[:, 0], np.exp(tab[:, 1]) * GM / yr, 'o-', c='tab:purple', label='Sun-mass well')
ax[3].semilogy(1 / tab[:, 0], np.exp(tab[:, 1]) * GM * 4.3e6 / yr, 's-', c='tab:orange', label='Sgr A*')
ax[3].axhline(R['T6']['Sun']['page_yr'], c='tab:purple', ls=':', lw=1); ax[3].axhline(R['T6']['Sgr A* (4.3e6 Msun)']['page_yr'], c='tab:orange', ls=':', lw=1)
ax[3].axhline(1.4e10, c='gray', ls='--', lw=.8); ax[3].text(2, 3e10, 'age of the universe', fontsize=8)
ax[3].text(2, 3e67, 'Page times (dotted)', fontsize=8)
ax[3].set_xlabel('depth: throat radius / r  (1 = the throat)'); ax[3].set_ylabel('round trip out (years)')
ax[3].set_title("4. How long the slow clock holds a record\n(no horizon: always finite, e^(2M/r))"); ax[3].legend(fontsize=8)

# 5 the outflow's entropy
t = np.load('toylog.npz')
ax[4].plot(t['L'], t['S_empty'], c='tab:green', label='exponential, empty: creeps up forever')
ax[4].plot(t['L'], t['S_core'], c='tab:blue', label='matter stopped at depth M/97: rises, then returns')
Lh = R['T9']['lnt_turn']; ax[4].axvspan(Lh - 0.5, Lh + 4, color='tab:red', alpha=.15)
ax[4].text(Lh - 45, 19, 'negative-energy\npulse here', fontsize=8, color='tab:red')
ax[4].set_xlabel('ln(time / GM/c^3)'); ax[4].set_ylabel("entropy of what has come out (nats)")
ax[4].set_title("5. The payback: a Page-like fall needs a deep wall\nand a pulse of negative energy as it turns")
ax[4].legend(fontsize=7.5, loc='upper left'); ax[4].set_ylim(0, 25)

# 6 the debt threshold
b = np.load('debt.npz')
ax[5].loglog(b['rs'], b['a_exp'], c='tab:blue', label='exponential clock: finite everywhere')
ax[5].loglog(b['rS'], b['a_gr'], c='tab:red', label='GR: infinite at the horizon (r = 2M)')
ax[5].set_xlabel('r (units of GM/c^2)'); ax[5].set_ylabel('force per mass to stay put (c^4/GM)')
ax[5].set_title("6. Insolvency? GR has a point of no return;\nthe exponential clock has none"); ax[5].legend(fontsize=8)
ax[5].set_ylim(1e-3, 1e2)
fig.suptitle('Negative energy as bookkeeping: a low needs a record, is repaid by the cost of writing it, and never runs away', fontsize=13)
fig.tight_layout(); fig.savefig('figures/ne1_negative_energy.png', dpi=110)
