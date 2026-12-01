"""Draws figures/wh1_whirl.png from figure_data.json and results.json (run checks.py first)."""
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d = json.load(open('figure_data.json')); r = json.load(open('results.json'))
B, O, G, K = '#3d7cc9', '#e08a1e', '#2a9d6f', '#44505c'
fig = plt.figure(figsize=(14, 10.5))
# (a) the whirled ring with its ribbon
ax = fig.add_subplot(2, 2, 1, projection='3d')
s = np.linspace(0, 2*np.pi, 600); A, m = 0.2, 6
er = np.stack([np.cos(s), np.sin(s), 0*s], 1)
rr = (1 + A*np.cos(m*s))[:, None]*er + (A*np.sin(m*s))[:, None]*np.array([0, 0, 1.0])
ax.plot(*rr.T, color=B, lw=2.2)
ax.plot(*er.T, color=K, lw=1, ls=':')
ax.set_box_aspect((1, 1, 0.35)); ax.view_init(elev=28, azim=-60); ax.set_axis_off()
ax.set_title('a. A whirl on a closed rope: the rope circles its own centre line\n(6 turns of whirl around a ring; dotted: the rope at rest)', fontsize=11)
# (b) twist trades with writhe, the linking count stays
ax = fig.add_subplot(2, 2, 2)
w = d['W1']; a = [x['A'] for x in w]
ax.plot(a, [abs(x['Wr']) for x in w], 'o-', color=O, lw=2, ms=8, label='writhe (coiling of the centre line)')
ax.plot(a, [-x['Tw'] for x in w], 's-', color=B, lw=2, ms=8, label='twist (turning about the centre line)')
ax.plot(a, [abs(x['Lk']) for x in w], 'D-', color=G, lw=2, ms=8, label='linking count = twist + writhe')
ax.axhline(0, color='#c5ccd3', lw=1)
ax.set_xlabel('whirl size (fraction of the ring radius)'); ax.set_ylabel('turns')
ax.set_title('b. The whirl moves turns from twist into writhe;\nthe linking count stays at 2. So charge must be the linking count', fontsize=11)
ax.legend(frameon=False, fontsize=9.5, loc='lower left')
for sp in ['top', 'right']: ax.spines[sp].set_visible(False)
# (c) L*omega/E for the two hands and a flat wave
ax = fig.add_subplot(2, 2, 3)
names = ['left whirl', 'right whirl', 'flat wave']; vals = [abs(r['W2'][n]['L_omega_over_E']) for n in names]
bars = ax.bar(names, vals, color=[B, B, '#c5ccd3'], width=0.55)
for b_, v in zip(bars, vals): ax.text(b_.get_x()+b_.get_width()/2, v+0.03, f'{v:.4f}', ha='center', fontsize=10, color=K)
ax.axhline(0.5, color=O, ls='--', lw=1.5); ax.text(2.35, 0.53, 'a half spin would sit here', ha='right', color=O, fontsize=9.5)
ax.set_ylim(0, 1.25); ax.set_ylabel('turning × frequency / energy')
ax.set_title('c. One whirl quantum carries a whole spin (ω·L = E), either hand;\na flat wave carries none. The whirl gives no half spin', fontsize=11)
for sp in ['top', 'right']: ax.spines[sp].set_visible(False)
# (d) the lift of a 2pi and a 4pi turn on the quaternions
ax = fig.add_subplot(2, 2, 4)
th = np.linspace(0, 2*np.pi, 300); ax.plot(np.cos(th), np.sin(th), color='#e3e7eb', lw=6)
l2 = np.array(d['W3']['lift2']); l4 = np.array(d['W3']['lift4'])
ax.plot(l2[:, 0], l2[:, 3], color=O, lw=3, label='lift of one full turn (2π): ends at −1')
ax.plot(l4[:, 0]*0.82, l4[:, 3]*0.82, color=G, lw=2.5, label='lift of two full turns (4π): back to +1')
ax.plot([1], [0], 'o', color=K, ms=9); ax.text(1.06, 0.04, '+1\n(start)', fontsize=10, color=K)
ax.plot([-1], [0], 'o', color=O, ms=9); ax.text(-1.32, 0.06, '−1', fontsize=11, color=O)
ax.set_aspect('equal'); ax.set_xlim(-1.5, 1.6); ax.set_ylim(-1.3, 1.3); ax.axis('off')
ax.legend(frameon=False, fontsize=9.5, loc='lower center', bbox_to_anchor=(0.5, -0.12))
ax.set_title('d. On the law\'s quaternion level a full turn moves no vector\nbut lifts to −1, and no wiggle undoes it; two full turns come home', fontsize=11)
fig.suptitle('4.4.29.19 The skipping-rope whirl: spin changes, charge stays; the half spin comes from the knot, not the whirl', fontsize=13.5, weight='bold')
plt.tight_layout(rect=(0, 0, 1, 0.96)); plt.savefig('figures/wh1_whirl.png', dpi=110, facecolor='white')
