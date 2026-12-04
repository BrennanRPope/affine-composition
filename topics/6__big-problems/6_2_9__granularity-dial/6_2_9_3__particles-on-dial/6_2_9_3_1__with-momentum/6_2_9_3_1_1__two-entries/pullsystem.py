"""Round 4 of 6.2.9.3.1.1: what the operation forces about axiom 5, and what it leaves open.

A. On the operation itself (dial 1, slopes multiply), with no pull:
   - the two-entry Verlet step y ∘ (y ⊖ y') keeps every start steady;
   - the three-entry rule y ∘ (y ⊖ y') ∘ ((y ⊖ y') ⊖ (y' ⊖ y'')), built by the operation alone, also keeps steady
     runs steady, has no time direction, and runs a frame that speeds up.
B. The two-entry step with a linear pull w: its moving part squares to w(w − 4), so the pull picks the number system
   (dual at w = 0 and w = 4, complex in between, split outside).
Writes pullsystem_output.txt and figures/pullsystem.png. Lean: TwoEntries.FromOperation, TwoEntries.PullSystem.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
K = 1.0  # the dial used in part A


def op(a, b, k=K):
    return a + b + k * a * b


def undo(a, k=K):
    return -a / (1 + k * a)


def step(a, b):  # b ⊖ a
    return op(b, undo(a))


def verlet(y, y1):
    return op(y, step(y1, y))


def speedup(y, y1, y2):
    return op(op(y, step(y1, y)), step(step(y2, y1), step(y1, y)))


lines = []
say = lines.append

# A1. Verlet keeps any start steady (the step never changes).
y1, y = 0.0, 0.05
steps = []
for _ in range(20):
    y1, y = y, verlet(y, y1)
    steps.append(step(y1, y))
say(f"A1 Verlet on dial 1, start 0, 0.05: largest change of step over 20 ticks = {max(abs(s - steps[0]) for s in steps):.2e}")

# A2. The three-entry rule keeps a steady run steady.
p, r = 0.0, 0.05
run = [p, op(p, r), op(op(p, r), r)]
for _ in range(20):
    run.append(speedup(run[-1], run[-2], run[-3]))
st = [step(a, b) for a, b in zip(run, run[1:])]
say(f"A2 three-entry rule from a steady start (step 0.05): largest change of step = {max(abs(s - r) for s in st):.2e}")

# A3. ... and has no time direction: read backwards it rebuilds the start.
back = list(reversed(run))
rebuilt = back[:3]
for _ in range(len(run) - 3):
    rebuilt.append(speedup(rebuilt[-1], rebuilt[-2], rebuilt[-3]))
say(f"A3 three-entry rule read backwards: largest miss returning to the start = {max(abs(a - b) for a, b in zip(rebuilt, back)):.2e}")

# A4. ... and with no pull it also runs a frame that speeds up (steps r, r∘d, r∘d∘d, ...).
d = 0.01
fast = [p, op(p, r), op(op(p, r), op(r, d))]
for _ in range(20):
    fast.append(speedup(fast[-1], fast[-2], fast[-3]))
fs = [step(a, b) for a, b in zip(fast, fast[1:])]
ratios = [step(a, b) for a, b in zip(fs, fs[1:])]
say(f"A4 three-entry rule from a speeding start (d = 0.01): change of step each tick = {min(ratios):.6f} to {max(ratios):.6f}")

# A5. On the plain dial (k = 0) the free run 0, 1, 4 goes on 9, 16, 25: the squares.
sq = [0, 1, 4]
for _ in range(3):
    y, y1, y2 = sq[-1], sq[-2], sq[-3]
    sq.append(y + (y - y1) + ((y - y1) - (y1 - y2)))
say(f"A5 plain dial, free run from 0, 1, 4: {sq}")

# B. The pull picks the number system.
def tick(w, v):
    return np.array([(2 - w) * v[0] - v[1], v[0]])


say("B  pull w, moving part squared (w(w-4)), system, |reading| after 60 ticks from (1, 1):")
for w in [-0.3, 0.0, 1.0, 3.0, 4.0, 4.3]:
    v = np.array([1.0, 1.0]) if w != 4.0 else np.array([1.0, -1.0])
    if w == 0.0:
        v = np.array([1.0, 0.95])
    for _ in range(60):
        v = tick(w, v)
    sqr = w * (w - 4) + 0.0
    system = "dual" if abs(sqr) < 1e-12 else ("complex" if sqr < 0 else "split")
    say(f"   w = {w:4}: {sqr + 0.0:6.2f}  {system:8} |reading| = {abs(v[0]):.3g}")

out = "\n".join(lines) + "\n"
print(out, end="")
open(os.path.join(HERE, "pullsystem_output.txt"), "w").write(out)

# ---- figure ----
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.8))

n = np.arange(0, 9)
for rate in [0.5, 1.0, 1.5]:
    ax1.plot(n, rate * n, "-o", color="#4a7ab5", ms=4, lw=1.5, alpha=0.85)
ax1.plot(n, n * n / 4, "-o", color="#d9822b", ms=4, lw=2)
ax1.plot(n, n * n / 2, "-o", color="#d9822b", ms=4, lw=2, alpha=0.6)
ax1.text(8.15, 12.0, "steady\n(two entries:\nevery run)", color="#4a7ab5", fontsize=9, va="center")
ax1.text(6.2, 27, "speeding up\n(three entries:\nno pull set it)", color="#d9822b", fontsize=9)
ax1.set_xlim(0, 10.3)
ax1.set_ylim(0, 33)
ax1.set_xlabel("tick")
ax1.set_ylabel("clock reading (plain dial)")
ax1.set_title("A. With no pull: what the operation allows", fontsize=11)
for s in ["top", "right"]:
    ax1.spines[s].set_visible(False)

w = np.linspace(-1, 5, 400)
ax2.axhline(0, color="0.6", lw=0.8)
ax2.axvspan(-1, 0, color="#e8b4b4", alpha=0.45)
ax2.axvspan(4, 5, color="#e8b4b4", alpha=0.45)
ax2.axvspan(0, 4, color="#b4cde8", alpha=0.45)
ax2.plot(w, w * (w - 4), color="k", lw=2)
ax2.plot([0, 4], [0, 0], "o", color="#2e8b57", ms=9, zorder=5)
ax2.text(-0.95, -3.9, "split:\nruns away", fontsize=9, color="#8b2e2e")
ax2.text(4.05, -4.2, "split:\nflips and\nruns away", fontsize=9, color="#8b2e2e")
ax2.text(1.15, -2.4, "complex: rings", fontsize=10, color="#2e5a8b")
ax2.annotate("dual: no pull,\na steady clock", xy=(0, 0), xytext=(0.35, 1.9), fontsize=9, color="#2e8b57",
             arrowprops=dict(arrowstyle="->", color="#2e8b57"))
ax2.annotate("dual: the grain's edge", xy=(4, 0), xytext=(2.3, 1.2), fontsize=9, color="#2e8b57",
             arrowprops=dict(arrowstyle="->", color="#2e8b57"))
ax2.set_xlim(-1, 5)
ax2.set_ylim(-4.6, 5.2)
ax2.set_xlabel("pull per tick², w")
ax2.set_ylabel("square of the step's moving part, w(w − 4)")
ax2.set_title("B. With a pull: the pull picks the number system", fontsize=11)
for s in ["top", "right"]:
    ax2.spines[s].set_visible(False)

fig.tight_layout()
fig.savefig(os.path.join(HERE, "figures", "pullsystem.png"), dpi=130)
