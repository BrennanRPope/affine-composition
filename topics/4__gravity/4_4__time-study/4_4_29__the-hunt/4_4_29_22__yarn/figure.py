"""Draws figures/yn1_yarn.png from results.json (run checks.py first)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
r = json.load(open('results.json'))
B, O, G, K, L = '#3d7cc9', '#e08a1e', '#2a9d6f', '#2b3440', '#c3cad3'
fig = plt.figure(figsize=(16, 5.6))
fig.suptitle("Twist and writhe: a rope whose frames sync charges bending and twist alike, so a closed rope holds one turn flat\n"
             "and must coil once it holds two. The linking count (the charge) never changes; twist and writhe trade.", fontsize=12.5)
# 1. threshold
ax = fig.add_subplot(1, 3, 1)
sw = r['Y2_sweep']; x = [d['Lk'] for d in sw]; y = [d['softest'] for d in sw]
ax.plot(x, y, color=B, lw=2); ax.axhline(0, color=L, lw=1)
ax.axvline(np.sqrt(3), color=K, ls=':', lw=1); ax.text(np.sqrt(3) + 0.05, 9, "√3 (Michell, 1889)", color=K, fontsize=9.5)
for n, c, lab in [(1, G, 'held turn 1:\nstays flat'), (2, O, 'held turn 2:\nmust coil')]:
    v = np.interp(n, x, y); ax.plot([n], [v], 'o', color=c, ms=9, zorder=5)
    ax.annotate(lab, (n, v), (n - 0.45 if n == 1 else n + 0.15, v - 4.5 if n == 1 else v + 3), color=c, fontsize=10)
ax.set_xlabel('held turn (linking count) Lk'); ax.set_ylabel("flat ring's stiffness against its softest bend")
ax.set_title('1. The flat ring gives way at Lk = √3', fontsize=11, loc='left')
for sd in ['top', 'right']: ax.spines[sd].set_visible(False)
# 2. shapes
t = np.linspace(0, 2*np.pi, 400)
for i, Lk in enumerate(['1', '2', '3']):
    ax = fig.add_subplot(2, 6, 3 + i + (0 if i < 2 else 0), projection='3d') if False else fig.add_subplot(1, 9, 4 + i, projection='3d')
    d = r['Y3'][Lk]; a, b = d['a'], d['b']
    c = np.stack([(1 + b*np.cos(2*t))*np.cos(t), (1 + b*np.cos(2*t))*np.sin(t), a*np.sin(2*t)], 1)
    ax.plot(c[:, 0], c[:, 1], c[:, 2], color=[G, O, O][i], lw=3)
    ax.set_xlim(-1.3, 1.3); ax.set_ylim(-1.3, 1.3); ax.set_zlim(-1.3, 1.3); ax.set_axis_off(); ax.view_init(22, 35)
    ax.set_title(f'Lk = {Lk}\n' + ('flat' if a == 0 and b == 0 else 'coiled'), fontsize=10.5, color=K)
fig.text(0.385, 0.74, '2. The cheapest shape (within Michell\'s first mode)', fontsize=11, color=K)
# 3. twist + writhe
ax = fig.add_subplot(1, 3, 3)
ks = ['1', '2', '3']; tw = [r['Y3'][k]['Tw'] for k in ks]; wr = [r['Y3'][k]['Wr'] for k in ks]
ax.bar(ks, tw, color=B, width=0.55, label='twist (frames turning about the rope)')
ax.bar(ks, wr, bottom=tw, color=O, width=0.55, label='writhe (the rope coiling)')
for i, k in enumerate(ks):
    ax.text(i, tw[i] + wr[i] + 0.06, f"{tw[i]:.2f} + {wr[i]:.2f} = {tw[i] + wr[i]:.0f}", ha='center', fontsize=9.5, color=K)
ax.set_xlabel('held turn Lk'); ax.set_ylabel('turns'); ax.set_ylim(0, 3.6)
ax.legend(frameon=False, fontsize=9, loc='upper left')
ax.set_title('3. Twist + writhe = the held turn, every time', fontsize=11, loc='left')
for sd in ['top', 'right']: ax.spines[sd].set_visible(False)
fig.subplots_adjust(top=0.80)
plt.savefig('figures/yn1_yarn.png', dpi=120, bbox_inches='tight', facecolor='white')
