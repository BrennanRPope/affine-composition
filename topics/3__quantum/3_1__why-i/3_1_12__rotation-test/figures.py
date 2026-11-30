"""Figures r1-r3 for the rotation test (DRAFT). Run after rotation_test.py."""
import json, math, os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
D = os.path.dirname(os.path.abspath(__file__)); FD = os.path.join(D, 'figures'); R = json.load(open(f'{D}/results.json'))
BLUE, ORANGE, GREEN, GREY, RED = '#257de0', '#f47230', '#00b894', '#999999', '#d63031'

# r1: polar form. One system: a wave is a length and an angle; the turn J moves the angle. Two systems: angles add only if the turns agree.
fig, axs = plt.subplots(1, 3, figsize=(14, 4.6))
t = np.linspace(0, 2*math.pi, 200)
ax = axs[0]; ax.plot(np.cos(t), np.sin(t), color=GREY, lw=0.8)
for k, th in enumerate((0.3, 1.1, 1.9)):
    ax.annotate('', xy=(0.8*math.cos(th), 0.8*math.sin(th)), xytext=(0, 0), arrowprops=dict(arrowstyle='->', color=BLUE, lw=2, alpha=0.4 + 0.3*k))
ax.annotate('', xy=(0.95*math.cos(1.6), 0.95*math.sin(1.6)), xytext=(0.95*math.cos(0.5), 0.95*math.sin(0.5)),
            arrowprops=dict(arrowstyle='->', color=ORANGE, lw=1.5, connectionstyle='arc3,rad=0.35'))
ax.text(0.55, 0.95, 'turn J (J² = −1)', color=ORANGE, fontsize=10)
ax.text(-1.15, -1.25, 'length² = probability (Born)\nangle = phase', fontsize=9)
ax.set(title='One system: a wave is a length and an angle\n(Madelung\'s polar form)', xlim=(-1.3, 1.3), ylim=(-1.4, 1.3), aspect='equal'); ax.axis('off')
for ax, sign, title, col in ((axs[1], 1, 'Two systems, turns agree\nangles add: 0.9 + 0.4 = 1.3', GREEN), (axs[2], -1, 'Two systems, turns opposite\nangles subtract: 0.9 − 0.4 = 0.5', RED)):
    ax.plot(np.cos(t), np.sin(t), color=GREY, lw=0.8)
    for th, c, lab in ((0.9, BLUE, 'A turns 0.9'), (sign*0.4, ORANGE, f'B turns {sign*0.4:+.1f} in A\'s sense')):
        ax.annotate('', xy=(0.7*math.cos(th), 0.7*math.sin(th)), xytext=(0, 0), arrowprops=dict(arrowstyle='->', color=c, lw=2))
        ax.text(0.78*math.cos(th), 0.78*math.sin(th), lab, color=c, fontsize=9, ha='left' if math.cos(th) > 0.3 else 'center')
    tot = 0.9 + sign*0.4; ax.annotate('', xy=(math.cos(tot), math.sin(tot)), xytext=(0, 0), arrowprops=dict(arrowstyle='->', color=col, lw=3))
    ax.text(1.08*math.cos(tot) + 0.02, 1.08*math.sin(tot) - 0.12, 'pair', color=col, fontsize=10, weight='bold')
    ax.set(title=title, xlim=(-1.3, 1.3), ylim=(-1.4, 1.3), aspect='equal'); ax.axis('off')
fig.suptitle('r1. Rotation in place of i (literature: Stueckelberg, Madelung). Checked numerically in R1 and R3 (errors ≈ 1e-15)', weight='bold', fontsize=11)
fig.tight_layout(); fig.savefig(f'{FD}/r1-polar-turns.png', dpi=150, bbox_inches='tight'); plt.close()

# r2: the network: two independent sources, Bob in the middle; where the turns live
fig, ax = plt.subplots(figsize=(13, 4.8)); ax.axis('off'); ax.set(xlim=(0, 13), ylim=(0, 5))
for x, name in ((1.2, 'Alice\n3 settings'), (6.5, 'Bob\nBell measurement'), (11.8, 'Charlie\n6 settings')):
    ax.add_patch(plt.Rectangle((x - 0.9, 2.6), 1.8, 1.2, color='#eef4fc', ec=BLUE)); ax.text(x, 3.2, name, ha='center', va='center', fontsize=10)
for x, name in ((3.85, 'source 1'), (9.15, 'source 2')):
    ax.add_patch(plt.Circle((x, 1.2), 0.45, color='#fff1e8', ec=ORANGE)); ax.text(x, 1.2, name, ha='center', va='center', fontsize=9)
for (x0, x1) in ((3.85, 1.2), (3.85, 6.2), (9.15, 6.8), (9.15, 11.8)): ax.plot([x0, x1], [1.65, 2.6], color=ORANGE, lw=1.5)
ax.text(6.5, 4.5, 'One shared turn (= i): every arrow turns the same way. Score 6√2 ≈ 8.49, the complex value.', ha='center', color=GREEN, fontsize=10, weight='bold')
ax.text(6.5, 0.25, 'A turn per system: each source sets only its own pair\'s turns, and the sources know nothing of each other.\n'
        'Then nothing ties Alice\'s turn to Charlie\'s. That theory is real quantum theory, capped at about 7.66 (Renou et al.).', ha='center', color=RED, fontsize=10)
fig.suptitle('r2. The network game of Renou et al. (2021): where a "turn per system" and "one shared turn" part ways', weight='bold', fontsize=11)
fig.savefig(f'{FD}/r2-network.png', dpi=150, bbox_inches='tight'); plt.close()

# r3: scorecard
labs = ['complex quantum theory\n(R4a)', 'one turn shared by all\n(R4b, real numbers only)', 'a turn per system,\nnatural strategy (R4c)', 'a turn per system,\nbest found by search (R4d)']
vals = [R['T_complex'], R['T_one_shared_turn'], R['T_turn_per_system_natural'], R['T_turn_per_system_best_found']]
fig, ax = plt.subplots(figsize=(12, 5)); y = np.arange(4)
ax.barh(y, vals, color=[BLUE, GREEN, RED, RED], alpha=0.85)
for yy, v in zip(y, vals): ax.text(v + 0.05, yy, f'{v:.3f}', va='center', fontsize=10)
for xv, lab, c in ((6, 'classical limit 6', GREY), (7.66, 'real-QM limit ≈ 7.66\n(Renou et al.)', RED), (6*math.sqrt(2), 'complex best 6√2', BLUE)):
    ax.axvline(xv, color=c, ls=':', lw=1.4); ax.text(xv + 0.03, 3.6, lab, color=c, fontsize=8.5, va='bottom')
# experiment in the same units: Chen et al. (2022), score 8.09(1). Li et al. (2022) used a different score W (single Bob setting), so it is noted, not plotted.
ax.errorbar([8.09], [-0.75], xerr=[[0.01]], fmt='D', color='k', capsize=3); ax.text(8.09 - 0.06, -0.75, 'Chen et al. 2022: 8.09 ± 0.01, above 7.66 by 43σ', va='center', ha='right', fontsize=9)
ax.text(5.05, -1.35, 'Li et al. 2022 (optics) used their own score W: measured 0.851 ± 0.022, real limit 0.749, complex 0.897 (4.7σ above the real limit)', va='center', fontsize=8.5, color='#444444')
ax.set(yticks=list(y) + [-0.75, -1.35], yticklabels=labs + ['experiment', ''], xlim=(5, 9.4), ylim=(-1.8, 4.3), xlabel='network score T (CHSH3)')
ax.invert_yaxis(); ax.grid(alpha=0.25, axis='x')
fig.suptitle('r3. The verdict: one shared turn reaches the complex score; a turn per system stays under the real limit, which experiments beat', weight='bold', fontsize=11)
fig.tight_layout(); fig.savefig(f'{FD}/r3-scorecard.png', dpi=150, bbox_inches='tight'); plt.close()
print('figures written')
