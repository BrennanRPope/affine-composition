"""Draws figures/ds1_deriving_six_and_seven.png (run checks.py first)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
res = json.load(open('results.json'))
G, B, O, K, L, R, P = '#2a9d6f', '#3d7cc9', '#e08a1e', '#2b3440', '#c3cad3', '#c8553d', '#7b5ea7'
def clean(ax):
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
fig, axs = plt.subplots(2, 3, figsize=(20, 12.5))
fig.suptitle("Deriving axioms 6 and 7: each narrows to one reading, and neither comes off yet\n"
             "6: a cell changes only by the operation's own steps (then a line can't turn, so values must turn: complex).  "
             "7: a pair's record adds slopes and its clocks share no turning direction (then the record is C⊗C over ℝ)", fontsize=13)

# 1. clocks made of steps
ax = axs[0, 0]; ax.set_aspect('equal'); clean(ax)
th = np.linspace(0, 2*np.pi, 300); ax.plot(np.cos(th), np.sin(th), color=L, lw=1)
ax.axhline(0, color=L, lw=0.8); ax.axvline(0, color=L, lw=0.8)
for t, z in enumerate([1j**t for t in range(5)]):
    ax.plot(z.real, z.imag, 'o', color=G, ms=11, zorder=3)
for t in range(4):
    a, b = 1j**t, 1j**(t + 1)
    ax.annotate('', xy=(b.real*0.93, b.imag*0.93), xytext=(a.real*0.93, a.imag*0.93),
                arrowprops=dict(arrowstyle='->', color=G, lw=2, connectionstyle='arc3,rad=0.35'))
u6 = np.exp(2j*np.pi/6)
for t in range(6):
    z = 0.62*u6**t; ax.plot(z.real, z.imag, 'o', color=B, ms=7)
for t, m in enumerate(0.8**np.arange(8)):
    ax.plot(m, -0.06, 'v', color=O, ms=6)
ax.plot([1, -1], [0.07, 0.07], '^', color=R, ms=9)
ax.annotate('', xy=(-1, 0.16), xytext=(1, 0.16), arrowprops=dict(arrowstyle='<->', color=R, lw=1.5))
ax.text(0, 1.22, 'slope i: four ticks come home (the quarter turn)', color=G, ha='center', fontsize=10)
ax.text(0, 0.36, 'e^(2πi/6): six ticks', color=B, ha='center', fontsize=9.5)
ax.text(0.15, -0.3, 'real 0.8: shrinks along the line', color=O, fontsize=9.5)
ax.text(0, 0.24, 'real −1: only flips', color=R, ha='center', fontsize=9.5)
ax.set_xlim(-1.45, 1.45); ax.set_ylim(-1.35, 1.4)
ax.set_title("1. A clock built from one repeated step:\non the line it stretches or flips, in the plane it turns (D2, D3; Lean 2a to 2c)", fontsize=11.5, loc='left')

# 2. split rung: a turn laid on top is no step
ax = axs[0, 1]; ax.set_aspect('equal'); clean(ax)
sq = np.array([[0, 0.25, 0.25, 0.7, 0.7, 0.25, 0.25, 0.9, 0.9, 0, 0], [0, 0, 0.45, 0.45, 0.65, 0.65, 0.8, 0.8, 1, 1, 0]], float) - 0.5
J = np.array([[0, -1], [1, 0]])
ax.fill(*sq, color=L, alpha=0.9)
ax.fill(*(J @ (sq*1.0) + np.array([[2.2], [0]])), color=G, alpha=0.8)
ax.text(2.2, 0.75, 'J turns the patch a quarter', color=G, ha='center', fontsize=9.5)
ax.annotate('', xy=(1.55, 0), xytext=(0.65, 0), arrowprops=dict(arrowstyle='->', color=K, lw=1.5))
ax.text(1.1, 0.12, 'J', ha='center', fontsize=11)
ax.text(2.2, -1.05, f"no split value does that: the best\nmultiplier diag(p, q) misses by {res['D4']['relative_miss']:.2f} of its size (D4; Lean 2d)", ha='center', fontsize=9.5, color=R)
ax.text(-0.5, 0.85, "split pairs keep every law of the operation\n(grouping, order-free, the lift)", fontsize=9.5)
ax.set_xlim(-1, 3.4); ax.set_ylim(-1.4, 1.3); ax.axis('off')
ax.set_title("2. The no-go: the operation's laws can't tell a step from a turn laid on top,\nso axiom 6 needs a reading: nothing changes a cell but the operation", fontsize=11.5, loc='left')

# 3. side by side vs product
ax = axs[0, 2]; ax.set_aspect('equal'); ax.axis('off')
a, b = 1.6, 1.1
ax.annotate('', xy=(a, 0), xytext=(0, 0), arrowprops=dict(arrowstyle='->', color=B, lw=3))
ax.annotate('', xy=(0, -b), xytext=(0, 0), arrowprops=dict(arrowstyle='->', color=O, lw=3))
ax.text(a/2, 0.12, 'a at A', color=B, ha='center'); ax.text(-0.12, -b/2, 'b at B', color=O, ha='right', va='center')
ax.text(0.6, -2.0, "side by side:\n(a, 0) ∘ (0, b) = (a, b)\nno rectangle, the dial\ndrops out (D6; Lean 4a)", ha='center', fontsize=9.5, color=R)
x0 = 3.4
ax.add_patch(plt.Rectangle((x0, -b), a, b, fc=P, alpha=0.25, ec=P, lw=2))
ax.annotate('', xy=(x0 + a, 0), xytext=(x0, 0), arrowprops=dict(arrowstyle='->', color=B, lw=3))
ax.annotate('', xy=(x0, -b), xytext=(x0, 0), arrowprops=dict(arrowstyle='->', color=O, lw=3))
ax.text(x0 + a/2, -b/2, 'k·ab', color=P, ha='center', va='center', fontsize=14, weight='bold')
ax.text(x0 + a/2, -2.0, "product: the record holds\nthe rectangle a⊗b, where\nthe meeting's curved part\nlives (D7; Lean 4b)", ha='center', fontsize=9.5, color=G)
ax.set_xlim(-0.9, 5.4); ax.set_ylim(-2.6, 0.6)
ax.set_title("3. Two cells meet through k·ab, the rectangle's area times the dial;\nside by side has no rectangle", fontsize=11.5, loc='left')

# 4. ranks
ax = axs[1, 0]; clean(ax)
labels = ["straight line in\nthe side-by-side\nrecord", "x·y alone\n(C⊗C over ℂ)", "x·y and x·ȳ\n(C⊗C over ℝ)", "after sync:\nx·y alone"]
vals = [0, res['D8']['one_meeting_rank'], res['D8']['both_meetings_rank'], res['D8']['one_meeting_rank']]
cols = [R, O, G, B]
ax.bar(range(4), vals, color=cols); ax.set_xticks(range(4)); ax.set_xticklabels(labels, fontsize=9.5)
ax.set_ylabel('how many of the four products xᵢ·yⱼ the record reads'); ax.set_ylim(0, 4.8)
notes = ["can't read the\nmeeting at all", "loses x·ȳ:\npresumes the clocks\nturn the same way", "every meeting,\nno shared direction\nneeded", "sync agreed the\ndirection (W3)"]
for i, (v, n) in enumerate(zip(vals, notes)):
    ax.text(i, v + 0.12, n, ha='center', fontsize=9, color=cols[i])
ax.set_title("4. What a linear record of a meeting must keep (D7, D8; Lean 4b to 4f):\nunsynced clocks need all four products, the real tensor product", fontsize=11.5, loc='left')

# 5. log view vs slope view
ax = axs[1, 1]; clean(ax)
k = 1.0; aa = np.linspace(-0.6, 1.5, 200)
ax.plot(aa, np.log(1 + k*aa), color=B, lw=2.5, label='log view: ln(1 + ka) adds, a plain sum (side by side is enough)')
ax.plot(aa, 1 + k*aa, color=P, lw=2.5, label='slope view: 1 + ka multiplies (the pair needs the product)')
ax.axvline(-1/k, color=L, ls='--'); ax.axhline(0, color=L, lw=0.8)
ax.set_xlabel('value a (dial k = 1)'); ax.legend(fontsize=9, loc='upper left', frameon=False)
ax.text(0.25, -0.75, "the lift's exp(x + y) = exp(x)·exp(y) turns a sum into a product\n"
        "(the exponential law): which of the two adds across alternatives\n(logs or slopes) decides direct sum or tensor (D9)", fontsize=9.3)
ax.set_title("5. Where axiom 7 now leans: records add slopes\n(as Feynman's sum adds path weights), not logs", fontsize=11.5, loc='left')

# 6. verdict
ax = axs[1, 2]; ax.axis('off')
rows = [("Axiom 6", "= the closure reading: a cell changes only by the\noperation's own steps (Lean 1a, 1b). Not a consequence\nof the laws (split no-go). Under it reals have no turn.", O, "one reading left"),
        ("Axiom 7", "= meet at k ≠ 0 (axiom 1) + no shared turning direction\n(axiom 2) + records add slopes (borrowed). Then C⊗C over ℝ\nis the smallest record (Lean, one complex value per cell).", O, "one borrowed reading"),
        ("Flags", "both stay on. Axiom 6 could come off if 'built on one\noperation' means 'nothing else changes a cell':\nthat is Brennan's call, not a derivation.", R, "his call")]
for i, (a, b, c, v) in enumerate(rows):
    y = 0.84 - i*0.31
    ax.add_patch(plt.Rectangle((0.0, y - 0.13), 1.0, 0.27, transform=ax.transAxes, fc='white', ec=c, lw=2))
    ax.text(0.03, y + 0.08, a, fontsize=12, weight='bold', color=K, transform=ax.transAxes, va='center')
    ax.text(0.97, y + 0.08, v, fontsize=10.5, color=c, transform=ax.transAxes, va='center', ha='right', weight='bold')
    ax.text(0.03, y - 0.05, b, fontsize=9.6, color='#44505c', transform=ax.transAxes, va='center')
ax.set_title("6. Where each flag stands now", fontsize=11.5, loc='left')
plt.tight_layout(rect=[0, 0, 1, 0.93])
plt.savefig('figures/ds1_deriving_six_and_seven.png', dpi=110)
print('wrote figures/ds1_deriving_six_and_seven.png')

# ---------- second figure: the commutator route ----------
fig, axs = plt.subplots(1, 3, figsize=(20, 7))
fig.suptitle("The commutator route: where does order matter, and what is the gap?\n"
             "On one dial, never. Across dials on a line, a shift. Between two stretches, a turn, but its direction belongs to a frame",
             fontsize=13)
# A. line maps
ax = axs[0]; clean(ax)
xs = np.linspace(-3, 2, 50); k, j, a, b = 1.0, 0.3, 0.6, 0.8
lm = lambda k_, a_, x: (1 + k_*a_)*x + a_
ax.plot(xs, lm(k, a, lm(k, b, xs)), color=G, lw=3, label='same dial, a then b')
ax.plot(xs, lm(k, b, lm(k, a, xs)), color=K, lw=1.2, ls='--', label='same dial, b then a (identical)')
ax.plot(xs, lm(k, a, lm(j, b, xs)), color=B, lw=2, label='dial k after dial j')
ax.plot(xs, lm(j, b, lm(k, a, xs)), color=O, lw=2, label='dial j after dial k')
x0 = 1.5; y1, y2 = lm(k, a, lm(j, b, x0)), lm(j, b, lm(k, a, x0))
ax.annotate('', xy=(x0, y1), xytext=(x0, y2), arrowprops=dict(arrowstyle='<->', color=R, lw=2))
ax.annotate(f'gap: a shift (k − j)·a·b = {(k - j)*a*b:.2f},\nthe same at every x', xy=(x0, (y1 + y2)/2), xytext=(0.2, 1.2), color=R, fontsize=10,
            arrowprops=dict(arrowstyle='->', color=R, lw=1))
ax.plot(-1/k, -1/k, 'o', color=G, ms=10); ax.text(-1/k + 0.1, -1/k - 0.5, 'every dial-k map fixes −1/k', color=G, fontsize=10)
ax.legend(fontsize=9, loc='upper left', frameon=False); ax.set_xlabel('x'); ax.set_ylabel('image')
ax.set_title("A. Line maps x → (1 + k·a)x + a: one dial never feels order;\ntwo dials differ by a pure shift, which never turns (D11; Lean 5b to 5d)", fontsize=11.5, loc='left')
# B. two stretches hide a turn
ax = axs[1]; ax.set_aspect('equal'); clean(ax)
F = np.array([[0, 0.25, 0.25, 0.7, 0.7, 0.25, 0.25, 0.9, 0.9, 0, 0], [0, 0, 0.45, 0.45, 0.65, 0.65, 0.8, 0.8, 1, 1, 0]], float) - 0.5
def stretch(s, ang):
    c_, s_ = np.cos(ang), np.sin(ang); Rm = np.array([[c_, -s_], [s_, c_]])
    return Rm @ np.diag([s, 1/s]) @ Rm.T
S1, S2 = stretch(1.5, 0.0), stretch(1.5, np.pi/4)
U_, _, V_ = np.linalg.svd(S2 @ S1); th = np.degrees(np.arctan2((U_ @ V_)[1, 0], (U_ @ V_)[0, 0]))
ax.fill(*F, color=L, alpha=0.7, label='start')
A1 = S2 @ S1 @ F; A2 = S1 @ S2 @ F
ax.plot(*A1, color=B, lw=2.5, label='stretch ×1.5 along 0°, then along 45°')
ax.plot(*A2, color=O, lw=2.5, label='stretch ×1.5 along 45°, then along 0°')
ax.text(0, -1.45, f"each result is a stretch followed by a turn of {abs(th):.1f}°,\nopposite ways for the two orders", ha='center', fontsize=10, color=K)
ax.set_xlim(-1.6, 1.6); ax.set_ylim(-1.6, 1.6); ax.legend(fontsize=9, loc='upper left', frameon=False)
ax.set_title("B. Two stretches in a row hide a turn: the gap between the orders\nis c·J with J·J = −1 (D12; Lean 5e to 5g). Boosts do the same", fontsize=11.5, loc='left')
# C. verdict
ax = axs[2]; ax.axis('off')
rows = [("Operation", "a ∘ b − b ∘ a = k·(ab − ba): the order gap is the values'\nown commutator times the dial (Lean 5a, D10).", K, "adds only k"),
        ("Stretches", "their gap is a quarter turn's multiple, c·J, and only\na + b·J commute with J: the complex numbers (Lean 5j).", G, "an i appears"),
        ("But", "c changes from pair to pair, a mirror turns J into −J\n(Lean 5k), and a gap is never c·1 (trace 0, Lean 5i):\none shared i needs more than the core axioms.", R, "no flag comes off")]
for i, (a_, b_, c_, v) in enumerate(rows):
    y = 0.84 - i*0.31
    ax.add_patch(plt.Rectangle((0.0, y - 0.13), 1.0, 0.27, transform=ax.transAxes, fc='white', ec=c_, lw=2))
    ax.text(0.03, y + 0.08, a_, fontsize=12, weight='bold', color=K, transform=ax.transAxes, va='center')
    ax.text(0.97, y + 0.08, v, fontsize=10.5, color=c_, transform=ax.transAxes, va='center', ha='right', weight='bold')
    ax.text(0.03, y - 0.05, b_, fontsize=9.6, color='#44505c', transform=ax.transAxes, va='center')
ax.set_title("C. What the commutator gives toward axiom 6", fontsize=11.5, loc='left')
plt.tight_layout(rect=[0, 0, 1, 0.88])
plt.savefig('figures/ds2_commutator.png', dpi=110)
print('wrote figures/ds2_commutator.png')
