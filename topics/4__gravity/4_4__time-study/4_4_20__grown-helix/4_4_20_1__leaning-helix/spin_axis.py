"""Draws figures/la1_spin_axis.png: the path of a point on a spinning particle that moves, for three tilts of the spin
axis (finding 6 of README.md) and, bottom row, for a writer set off the centre by different amounts (finding 7), and
writes spin_axis_output.txt.

A point circles at radius R and rate w in the particle's own frame, around an axis tilted by theta from the direction
of motion. The particle moves at speed v (units with light = 1); the event at own time tau and own position x' is seen
at x = gamma*(x' + v*tau) (the hyperbolic lean); sideways positions are unchanged. Plain numbers, nothing tuned."""
import math, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
R, w = 1.0, 0.8           # rim speed R*w = 0.8 in the particle's own frame

def path(theta, v, n=2000, turns=4, R=R):
    g = 1 / math.sqrt(1 - v * v)
    xs, ys, zs = [], [], []
    for i in range(n):
        tau = turns * 2 * math.pi / w * i / (n - 1)
        xp = -R * math.sin(theta) * math.cos(w * tau)      # share of the orbit along the motion
        xs.append(g * (xp + v * tau)); ys.append(R * math.cos(theta) * math.cos(w * tau)); zs.append(R * math.sin(w * tau))
    return xs, ys, zs

def loops(theta, v, n=4000, R=R):
    g = 1 / math.sqrt(1 - v * v)
    # x moves backward somewhere iff dx/dtau = g*(v + R*w*sin(theta)*sin(w*tau)) dips below 0
    return min(g * (v + R * w * math.sin(theta) * math.sin(2 * math.pi * i / n)) for i in range(n)) < -1e-12

lines = []
fig = plt.figure(figsize=(13, 8.5))
tilts = [(0, 'propeller: axis along the motion'), (math.pi / 4, 'tilted 45°'), (math.pi / 2, 'wheel: axis across')]
for j, (th, name) in enumerate(tilts):
    ax = fig.add_subplot(2, 3, j + 1, projection='3d')
    x, y, z = path(th, 0.5)
    ax.plot(x, y, z, color='#2a6fb0', lw=1.4)
    ax.set_title(f'A. {name}', fontsize=11); ax.set_xlabel('direction of motion'); ax.set_yticks([]); ax.set_zticks([])
    ax.view_init(elev=18, azim=-62)
    lines.append(f'tilt {math.degrees(th):4.0f} deg, v = 0.5: loops = {loops(th, 0.5)}; '
                 f'threshold R*w*sin(tilt) = {R * w * math.sin(th):.3f}')
V = 0.6                   # travel speed for the bottom row; rolling radius V/w = 0.75
for j, Rj in enumerate([0.0, 0.4, 0.75, 1.1]):
    ax = fig.add_subplot(2, 4, 5 + j)
    x, y, z = path(math.pi / 2, V, R=Rj)
    ax.plot(x, z, color='#c0582b', lw=1.4); ax.set_ylim(-1.3, 1.3); ax.set_yticks([])
    kind = ['writer at the centre: straight', 'inside the rolling radius: waves', 'at the rolling radius: cusps',
            'outside it: loops'][j]
    ax.set_title(f'B. offset {Rj}: {kind}', fontsize=10); ax.set_xlabel('direction of motion')
    lines.append(f'wheel (tilt 90 deg), v = {V}, offset R = {Rj} (rolling radius {V / w:.2f}): '
                 f'loops = {loops(math.pi / 2, V, R=Rj)}')
fig.suptitle('A point on a spinning, moving particle. Top: the spin axis decides the shape. '
             'Bottom: a writer off the centre, crosswise axis, speed 0.6', fontsize=12)
plt.subplots_adjust(left=0.03, right=0.98, top=0.9, bottom=0.07, wspace=0.25, hspace=0.3)
plt.savefig(os.path.join(HERE, 'figures', 'la1_spin_axis.png'), dpi=100, facecolor='white')
open(os.path.join(HERE, 'spin_axis_output.txt'), 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
