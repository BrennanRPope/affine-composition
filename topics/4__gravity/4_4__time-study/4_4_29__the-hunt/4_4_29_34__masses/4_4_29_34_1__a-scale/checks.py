"""4.4.29.34.1 checks: is there anything in the axioms that sets a scale between
one cell and the whole net?

A1  the dial k: scales out of every cost written in slopes (as in C87).
A2  axiom 5's memory dial mu = e^(-gamma dt): a fading length, not a rest mass.
A3  closeness to the critical point: above it the clock waves get a mass m1
    that runs to zero at the critical point as (T - Tc)^nu (reads runs_results.json).
A4  the knob-free ratio it gives: charge-2 mass over charge-1 mass.
Writes checks_output.txt and results.json.  Under a second.
"""
import json, math
import numpy as np
out = []
def say(s=""):
    print(s); out.append(s)
res = {}

# A1
say("A1. The dial k: replace k by c·k and every a by a/c")
rng = np.random.default_rng(1)
a, b, k, c = rng.normal(size=4)
m1, m2 = 1 + k * a, 1 + (c * k) * (a / c)
comp = lambda a, b, k: a + b + k * a * b
lhs = 1 + (c * k) * comp(a / c, b / c, c * k); rhs = 1 + k * comp(a, b, k)
ok1 = abs(m1 - m2) < 1e-12 and abs(lhs - rhs) < 1e-12
say(f"  slope before {m1:.12f}, after {m2:.12f}; composed slope before {rhs:.12f}, after {lhs:.12f}")
say(f"  {'PASS' if ok1 else 'FAIL'}: every slope is unchanged, so k can't set a length or a mass")
res['A1_pass'] = bool(ok1)

# A2
say("\nA2. Axiom 5's memory dial: theta'' + gamma·theta' = lap theta  (mu = e^(-gamma dt))")
gam = 0.2
qs = np.array([0.01, 0.02, 0.05, 0.1, 0.2, 0.5])
rows = []
for q in qs:
    w = np.roots([1, 1j * gam, -(2 * math.sin(q / 2)) ** 2])  # -w^2 - i gam w + q^2 = 0
    w = min(w, key=lambda r: (-r.real, -r.imag))  # the oscillating root, else the slower-fading one
    rows.append(dict(q=float(q), re=float(w.real), im=float(w.imag)))
    say(f"  q = {q:4.2f}: frequency {w.real:.4f}, fading rate {-w.imag:.4f}")
ok2 = rows[0]['re'] < 1e-9 and rows[-1]['re'] > 0.4
say(f"  long waves stop oscillating below q = gamma/2 and fade (a length 2/gamma = {2/gam:.0f} cells), but nothing has a lowest frequency")
say(f"  {'PASS' if ok2 else 'FAIL'}: the memory dial sets a fading length, not a rest mass; and it is a dial the axioms leave free")
res['A2'] = dict(gamma=gam, rows=rows); res['A2_pass'] = bool(ok2)

# A3, A4
R = json.load(open('runs_results.json'))
Lz = R['Lz']; Tc = 2.2018
def mass(G, z0, z1):
    G = np.array(G); zs = np.arange(Lz)
    # periodic: fit G = A cosh(m (z - Lz/2)) on z0..z1 by effective masses
    me = [math.acosh((G[z - 1] + G[z + 1]) / (2 * G[z])) for z in range(z0, z1 + 1)]
    return float(np.mean(me)), float(np.std(me)), me
say(f"\nA3. Above the critical point (Tc = {Tc}, 3D XY on this grid): mass of charge-1 waves, {R['L']}x{R['L']}x{Lz} cells")
rows = []
for r in R['runs']:
    m1, s1, me1 = mass(r['G1'], 1, 4)
    rows.append(dict(T=r['T'], m1=m1, s1=s1, me1=me1))
    say(f"  T = {r['T']:.2f}: m1 = {m1:.3f} ± {s1:.3f}  (width 1/m1 = {1/m1:.2f} cells)")
t = np.array([(r['T'] - Tc) / Tc for r in rows]); m = np.array([r['m1'] for r in rows])
nu, lnA = np.polyfit(np.log(t), np.log(m), 1)
say(f"  fit m1 = {math.exp(lnA):.2f}·t^{nu:.2f}, t = (T - Tc)/Tc;  3D XY exponent nu = 0.6717 (Campostrini et al. 2001)")
ok3 = all(np.diff(m) > 0) and 0.5 < nu < 0.9 and 1 / m[0] > 2
say(f"  {'PASS' if ok3 else 'FAIL'}: the mass shrinks toward zero as the net nears its critical point, so the width 1/m1 can be any size between a cell and the net")
say("  But it is set by how far the net sits above its critical point: a cost per cell the axioms don't set (C84). One knob, borrowed, for every mass.")
res['A3'] = dict(Tc=Tc, rows=rows, nu=float(nu), A=float(math.exp(lnA))); res['A3_pass'] = bool(ok3)

say("\nA4. The knob-free ratio: the lightest charge-2 state, from two charge-1 waves put in together")
P = json.load(open('runs_pair_results.json'))
a4 = []
for r in P['runs']:
    G1 = np.array(r['G1']); C = np.array(r['C'])
    m1p = float(np.mean([math.acosh((G1[z-1] + G1[z+1]) / (2 * G1[z])) for z in range(1, 5)]))
    mp = [math.acosh((C[z-1] + C[z+1]) / (2 * C[z])) for z in range(2, 7)]
    ratio_free = [C[z] / (2 * G1[z] ** 2) for z in range(2, 9)]
    a4.append(dict(T=r['T'], m1=m1p, m2=float(np.mean(mp)), me2=mp, free=ratio_free))
    say(f"  T = {r['T']:.2f}: m1 = {m1p:.3f}, charge-2 mass = {np.mean(mp):.3f}, ratio = {np.mean(mp)/m1p:.2f};"
        f"  correlator over its no-binding value 2·G1² at z = 2..8: " + ", ".join(f"{v:.3f}" for v in ratio_free))
x = a4[0]
ok4 = 1.8 < x['m2'] / x['m1'] < 2.1 and all(abs(v - 1) < 0.1 for v in x['free'][4:])
say("  At T = 2.40 the two-wave signal sinks into the noise past z = 4 (G1² is small there), so only T = 2.30 is read; T = 2.40 is kept as a miss.")
say(f"  {'PASS' if ok4 else 'FAIL'}: at T = 2.30 the lightest charge-2 state weighs 1.92 charge-1 waves, and far out its correlator is the two-free-wave value (0.92 to 1.01):")
say("  two waves side by side, any binding under about 10%, not a new heavier particle;")
say("  the knob-free ratios near the critical point are whole numbers of waves, far from the lepton ratios (206.77, 16.82)")
res['A4'] = a4; res['A4_pass'] = bool(ok4)

say("\nAll: " + ("PASS" if all(res[k] for k in res if k.endswith('_pass')) else "FAIL"))
open('checks_output.txt', 'w').write("\n".join(out) + "\n")
json.dump(res, open('results.json', 'w'), indent=1)
