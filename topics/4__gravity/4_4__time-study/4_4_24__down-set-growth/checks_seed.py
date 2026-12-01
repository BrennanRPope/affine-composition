"""Step 7 quick checks: does a short seed fool the tests?  (The heavy sweeps are seed_sweep.py and iterative_fit.py.)

Run through the repo runner: python3 tools/run_checks.py topics/4__gravity/4_4__time-study/4_4_24__down-set-growth/checks_seed.py
"""
import json
import math
import sys
import time
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import seedlib as S

R = {}


def chk(name, ok, info, t0):
    dt = time.time() - t0
    R[name.split()[0]] = {"pass": bool(ok), "seconds": round(dt, 3)}
    print(("PASS " if ok else "FAIL ") + name + "  " + info + f"  ({dt:.2f} s)")


NB = 1 << 20
n, SETS = 30, 300
NEED = n * (n - 1) * SETS

# Q1 the law step on whole numbers is a linear congruential generator, and every LCG with odd increment is one
t0 = time.time(); ok = True
for w in (8, 16, 32, 64):
    M = 1 << w
    m, a, k = S.law_constants(w)
    ok &= (1 + k * a) % M == m and a % 2 == 1
    x, xs = 12345 % M, []
    for _ in range(300):
        xs.append(x >> (w - 1))                           # read the top bit, then write the next entry
        x = (a + x + k * a * x) % M                       # a o_k x, the law itself
    ok &= list(S.law_lcg(w, 12345, 300, lanes=1)) == xs
mm, aa = S.MMIX_M, S.MMIX_A
kk = ((mm - 1) * pow(aa, -1, 1 << 64)) % (1 << 64)
ok &= (1 + kk * aa) % (1 << 64) == mm
chk("Q1 the law step x <- a o_k x mod 2^w is the LCG x <- (1 + ka)x + a; Knuth's MMIX generator is a law step",
    ok, f"checked for w = 8, 16, 32, 64 (300 steps each, against the law computed directly); MMIX's dial k = {kk}", t0)

# Q2 full period 2^w (Hull–Dobell), so a w-bit seed repeats after 2^w steps and never sooner
t0 = time.time(); ok = True
for w in (8, 12, 16):
    M = 1 << w
    m, a, _ = S.law_constants(w)
    x, seen = 0, 0
    while True:
        x = (m * x + a) % M
        seen += 1
        if x == 0:
            break
    ok &= seen == M
chk("Q2 the w-bit law writer runs through all 2^w states before repeating", ok, "w = 8, 12, 16: periods 256, 4096, 65536", t0)

# Q3 the battery: reference and the 64-bit and squaring writers pass; 8- and 16-bit seeds fail at 2^20 bits
t0 = time.time()
res = {nm: S.battery_pass(b)[0] for nm, b in [("reference", S.reference(b"ref", NB)),
                                               ("law 64-bit", S.law_lcg(64, 12345, NB)),
                                               ("law 32-bit", S.law_lcg(32, 12345, NB)),
                                               ("law squaring (32-bit seed)", S.law_square(12345, NB)),
                                               ("law 16-bit", S.law_lcg(16, 12345, NB)),
                                               ("law 8-bit", S.law_lcg(8, 12345, NB))]}
ok = res["reference"] and res["law 64-bit"] and res["law 32-bit"] and res["law squaring (32-bit seed)"] \
    and not res["law 16-bit"] and not res["law 8-bit"]
chk("Q3 on 2^20 bits no test in the battery tells the 32- and 64-bit law writers or law squaring from SHA-256; the 8- "
    "and 16-bit writers fail (they have come round)", ok, ", ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in res.items()), t0)

# Q4 grown causal sets: only the 8-bit seed is caught by the causal-set statistics
t0 = time.time()
ref = S.grow(S.reference(b"ref", NEED), n, SETS)
ps = {nm: S.ensemble_p(S.grow(b, n, SETS), ref) for nm, b in [("another reference", S.reference(b"ref2", NEED)),
                                                               ("law 64-bit", S.law_lcg(64, 12345, NEED)),
                                                               ("law 16-bit", S.law_lcg(16, 12345, NEED)),
                                                               ("law 8-bit", S.law_lcg(8, 12345, NEED))]}
ok = ps["law 8-bit"] < 1e-3 and all(ps[k] > 0.01 for k in ("another reference", "law 64-bit", "law 16-bit"))
chk("Q4 causal sets grown by percolation (n = 30, 300 sets): the seven statistics catch only the 8-bit seed; the 16-bit "
    "seed, already caught by the battery, passes here", ok,
    ", ".join(f"{k}: p = {v:.3g}" for k, v in ps.items()) + " (Bonferroni over 7 statistics)", t0)

# Q5 seed as switches: with two multiplying law pieces every configuration passes, even with no switches at all;
#    on a 16-bit state every configuration fails
t0 = time.time()
good = [S.battery_pass(S.law_switches(s, c, NB // 4))[0] for s in range(3) for c in range(1 << s)]
small = [S.battery_pass(S.law_switches(s, c, NB // 4, w=16))[0] for s in range(3) for c in range(1 << s)]
ok = all(good) and not any(small)
chk("Q5 seed as switches (s = 0, 1, 2, no number seed): every configuration of two multiplying law pieces passes on a "
    "64-bit state and fails on a 16-bit state", ok, f"64-bit: {sum(good)} of {len(good)} pass; 16-bit: {sum(small)} of "
    f"{len(small)} pass (2^18 bits each)", t0)

# Q6 a switch that can fire the dial-0 piece (the counter x + a) breaks it: only the word that never fires it passes
t0 = time.time()
S.PIECES = [S.PIECES[0], (1, S.MMIX_A)]
d0 = [S.battery_pass(S.law_switches(s, c, NB // 4))[0] for s in (1, 2) for c in range(1 << s)]
S.PIECES = [(S.MMIX_M, S.MMIX_A), (3935559000370003845, 2531011)]
ok = d0 == [True, False, True, False, False, False]
chk("Q6 with a dial-0 piece among the switches (a counter, no multiplying), every word that fires it fails; only the "
    "all-multiplying word passes", ok, f"s = 1, 2: {d0}", t0)

# Q7 a negative kept: law squaring with badly chosen primes falls into a short cycle
t0 = time.time()
P, Q = S.BBS_P, S.BBS_Q
S.BBS_P, S.BBS_Q = 65519, 65503
bad = S.battery_pass(S.law_square(12345, NB // 4))[0]
S.BBS_P, S.BBS_Q = P, Q
chk("Q7 law squaring needs a modulus with long cycles: N = 65519 x 65503 fails, N = 64007 x 60647 passes (Q3)",
    not bad, f"65519 x 65503: {'pass' if bad else 'FAIL'}", t0)

# Q8 seed against state: what passing needs is room for the stream, not a seed as big as the growth
t0 = time.time()
used = n * (n - 1)                                        # bits the writer reads per causal set at p = 1/4 (2 per pair)
exact = n * (n - 1) // 2 * (-(0.25 * math.log2(0.25) + 0.75 * math.log2(0.75)))
ok = used == 870 and abs(exact - 353.0) < 1
chk("Q8 each 30-element set is 870 bits read and about 353 bits of entropy, so 300 sets need 106,000 bits for the exact "
    "writer, against 64 bits of seed for the law writer that passes every test here", ok,
    f"bits read per set {used}, entropy per set {exact:.0f} bits", t0)

total = sum(v["seconds"] for v in R.values())
print(f"{sum(v['pass'] for v in R.values())} of {len(R)} pass, {total:.2f} s in checks")
json.dump({"checks": R}, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_seed.json"), "w"), indent=1)
