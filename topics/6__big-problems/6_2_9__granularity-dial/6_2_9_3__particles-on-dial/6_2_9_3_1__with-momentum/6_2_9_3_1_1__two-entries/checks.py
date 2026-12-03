"""6.2.9.3.1.1 checks: does "no time direction" pick the number of entries a frame reads, and the memory dial?
Pure numpy, under a second, fixed seed. Lean (Lean_6_2_9_3_1_1__TwoEntries.lean) proves the algebra; these run a ring
of 20 frames with a linear sync pull toward the neighbours' average:
  A. one entry: the relaxing rule, run forward then read backwards, does not obey itself;
  B. two entries, μ = 1 (Verlet): run 500 steps, swap the last two entries, run 500 more, and the start comes back;
     μ = 0.95 does not;
  C. with μ = 1 the frames keep ringing: the spread of the angles does not settle (the cost of no time direction)."""
import numpy as np

rng = np.random.default_rng(20261203)
ok_all = True

def check(name, ok, detail):
    global ok_all
    ok_all &= bool(ok)
    print(f"  {'PASS' if ok else 'FAIL'}: {name}")
    print(f"        {detail}")

N, c = 20, 0.3
pull = lambda th: c * (0.5 * (np.roll(th, 1) + np.roll(th, -1)) - th)   # sync pull toward neighbours

print("A. One entry: a relaxing pull has a time direction")
th0 = rng.normal(size=N)
th1 = th0 + pull(th0)
back = th1 + pull(th1)
check("reading backwards breaks the rule (th0 != th1 + pull(th1))", np.abs(back - th0).max() > 1e-3,
      f"miss {np.abs(back - th0).max():.3f}")

def run(mu, prev, cur, n):
    for _ in range(n):
        prev, cur = cur, cur + mu * (cur - prev) + pull(cur)
    return prev, cur

print("B. Two entries: the Verlet step undoes itself, a lossy one doesn't")
a0, b0 = rng.normal(size=N), rng.normal(size=N)
for mu, want in ((1.0, True), (0.95, False)):
    p, q = run(mu, a0, b0, 500)
    p2, q2 = run(mu, q, p, 500)
    miss = max(np.abs(q2 - a0).max(), np.abs(p2 - b0).max())
    check(f"mu = {mu}: run back returns to the start: {want}", (miss < 1e-8) == want, f"miss {miss:.1e}")

print("C. No loss means no settling")
p, q = a0, b0
spread = []
for _ in range(4000):
    p, q = run(1.0, p, q, 1)
    spread.append(np.std(q - q.mean()))
early, late = np.mean(spread[:500]), np.mean(spread[-500:])
check("the spread of angles keeps its size (late / early within 0.5 to 2)", 0.5 < late / early < 2,
      f"early {early:.3f}, late {late:.3f}")

print("D. Round 2: three entries with no time direction carry a motion no pull sets")
w = 0.5
b = 1.0 - w                                      # a three-entry rule with c = 1, a = -b
seq = [1.0, 1.0, 1.0]
for _ in range(200):
    seq.append(-b * seq[-1] + b * seq[-2] + 1.0 * seq[-3])
check("with c = 1, a value that starts still stays still whatever the pull", np.allclose(seq, 1.0), f"pull b = {b}")
fwd = [0.3, -0.2, 0.7]
for _ in range(50):
    fwd.append(-b * fwd[-1] + b * fwd[-2] + fwd[-3])
back = fwd[::-1][:3]
for _ in range(50):
    back.append(-b * back[-1] + b * back[-2] + back[-3])
check("and it has no time direction (read backwards, it obeys itself)", np.allclose(back[::-1], fwd), "50 steps")
th = [1.0, 1.0]
for _ in range(10):
    th.append(2 * th[-1] - th[-2] - w * th[-1])
check("the two-entry rule with the same pull doesn't keep a still value", not np.allclose(th, 1.0), f"w = {w}")

print("ALL PASS" if ok_all else "SOME FAILED")
