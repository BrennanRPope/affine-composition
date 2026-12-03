"""4.4.29.36.1 checks: does a knotted loop of kept turn (a trefoil) last on the 3D clock net?
Reads runs_results.json (runs.py); runs nothing new.
K1 the start is one closed loop of turn, 254 faces long at size 8 and 324 at size 10.
K2 with momentum (flagged axiom 5) both knots are gone by t = 50, the bigger one later; energy kept to 1e-3.
K3 with plain sync both knots are gone too, the time growing about as the size squared (within 5 %).
K4 with momentum the knot breaks into four or more separate loops before it goes.
K5 with plain sync at size 10 the line stays one loop until it is gone, so it came undone by passing through
   itself (a trefoil can't shrink to nothing without a crossing), not by splitting.
K6 borrowed fluid net: the line is still there at t = 120 and longer than at the start, but it has split into
   two or more loops on the way, so even there the knot doesn't keep its shape."""
import json
R = json.load(open('runs_results.json'))
out, npass = [], 0
def check(name, ok, text):
    global npass
    npass += bool(ok); s = f"{name} {text}  {'PASS' if ok else 'FAIL'}"; print(s); out.append(s)
rows = {k: R[k]['rows'] for k in R if k != 'L'}
gone = lambda k: rows[k][-1][0] if rows[k][-1][1] == 0 else None
check('K1', [rows['x2_s8'][0][1:3], rows['x2_s10'][0][1:3]] == [[254, 1], [324, 1]],
      f"start: size 8 {rows['x2_s8'][0][1]} faces in {rows['x2_s8'][0][2]} loop, size 10 {rows['x2_s10'][0][1]} faces in {rows['x2_s10'][0][2]} loop")
g8, g10 = gone('x2_s8'), gone('x2_s10')
drift = max(abs(r[3] - rows[k][0][3]) / rows[k][0][3] for k in ['x2_s8', 'x2_s10'] for r in rows[k])
check('K2', g8 and g10 and g8 < g10 <= 50 and drift < 1e-3, f"momentum: gone at t = {g8} (size 8) and {g10} (size 10); energy drift {drift:.1e}")
h8, h10 = gone('x1_s8'), gone('x1_s10')
check('K3', h8 and h10 and abs((h10 / h8) / (10 / 8) ** 2 - 1) < 0.05,
      f"plain sync: gone at t = {h8} and {h10}; ratio {h10 / h8:.2f} against size squared {(10 / 8) ** 2:.2f}")
k8, k10 = max(r[2] for r in rows['x2_s8']), max(r[2] for r in rows['x2_s10'])
check('K4', min(k8, k10) >= 4, f"momentum: most separate loops at once {k8} (size 8), {k10} (size 10)")
check('K5', all(r[2] == 1 for r in rows['x1_s10'] if r[1] > 0), "plain sync, size 10: one loop at every sample until gone")
gp = rows['gp_s10']
check('K6', gp[-1][1] > gp[0][1] and max(r[2] for r in gp) >= 2,
      f"fluid net: length {gp[0][1]} -> {gp[-1][1]} at t = {gp[-1][0]}; most loops at once {max(r[2] for r in gp)}")
print(f"{npass} of {len(out)} pass")
open('checks_output.txt', 'w').write('\n'.join(out) + f"\n{npass} of {len(out)} pass\n")
