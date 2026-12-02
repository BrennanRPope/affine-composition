"""4.4.29.35 checks: does one bump hold its shape travelling along a row of the clock net?
Reads runs_results.json (runs.py); one exact live computation (T9, by Fourier, under a second).
T1 with axiom 5 off (x = 1) the bump doesn't travel: it sits and sags.
T2 with momentum (axiom 5, x = 2) every bump up to 0.8 radians loses height over 400 cells, and at every speed a bigger
   bump loses more.
T3 bumps of 1.5 radians sent at the sound speed or faster, and every 2.5-radian bump, tear: a link slips past a half turn.
T4 the lasting test: on the clock row the leading bump is still shrinking between t = 600 and 1200 (A = 0.05, 0.3, 0.8).
T5 a small bump on the clock row behaves like a straight spring (heights within 1 %): its spreading is the grain's.
T6 borrowed: on a stiffening spring the A = 0.3 bump settles into a soliton whose height holds to 1 % from t = 600 to 1200.
T7 borrowed: with a shared clock (axiom 2 out) a whole-turn kink holds its height within 6 % and its speed within 3 %.
T8 k drops out: clocks on dial k, written through the lift, match the k = 0 row to 1e-8 for k = -1, 0.5, 1, 2.
T9 a miss kept: a wide gentle bump (20 cells, A = 0.05) keeps 99 % of its height over 400 cells, which looks like a
   soliton, but on the same row it is down to under 75 % by t = 100000 (the grain spreads a w-wide bump on a time ~ w^3).
T10 energy is kept to 1e-3 in every traced run (the stepper isn't leaking)."""
import json, numpy as np
R = json.load(open('runs_results.json'))
out, npass = [], 0
def check(name, ok, text):
    global npass
    npass += bool(ok); s = f"{name} {text}  {'PASS' if ok else 'FAIL'}"; print(s); out.append(s)

x1 = R['x1']
check('T1', x1['shift'] == 0 and x1['keep'] < 0.5, f"x = 1: moved {x1['shift']} cells, height kept {x1['keep']:.2f} after t = 100")
sw = R['clock_sweep']; small = [r for r in sw if r['A'] <= 0.8]
mono = all(sorted([r for r in sw if r['v'] == v and r['A'] <= 0.8], key=lambda r: r['A'])[i]['keep'] >
           sorted([r for r in sw if r['v'] == v and r['A'] <= 0.8], key=lambda r: r['A'])[i + 1]['keep']
           for v in {r['v'] for r in sw} for i in range(2))
check('T2', all(r['keep'] < 0.95 for r in small) and mono,
      f"x = 2, A <= 0.8: height kept {min(r['keep'] for r in small):.2f} to {max(r['keep'] for r in small):.2f}; bigger loses more at every speed: {mono}")
tore = [r for r in sw if (r['A'] == 1.5 and r['v'] >= 1.0) or r['A'] == 2.5]
check('T3', all(r['keep'] > 1.5 for r in tore) and all(r['keep'] < 1 for r in sw if r['A'] == 1.5 and r['v'] < 1),
      f"{len(tore)} runs tore (tallest step {min(r['keep'] for r in tore)*1:.1f}x to {max(r['keep'] for r in tore):.0f}x the start); A = 1.5 below the sound speed did not")
tr = R['traces']
def mid_end(k):
    rows = tr[k]; return rows[len(rows) // 2][1], rows[-1][1]
falls = {k: mid_end(k)[1] / mid_end(k)[0] for k in ['clock_A0.05', 'clock_A0.3', 'clock_A0.8']}
check('T4', all(f < 0.95 for f in falls.values()), "height t=1200 / t=600: " + ', '.join(f"{k[6:]} {f:.3f}" for k, f in falls.items()))
c, l = R['clock_sweep'][[i for i, r in enumerate(sw) if r['A'] == 0.05 and r['v'] == 1.0][0]]['keep'], R['linear'][0]['keep']
check('T5', abs(c / l - 1) < 0.01, f"A = 0.05 at the sound speed: clock row kept {c:.3f}, straight spring {l:.3f}")
s0, s1 = mid_end('stiff_A0.3')
check('T6', abs(s1 / s0 - 1) < 0.01, f"stiffening spring, A = 0.3: soliton height {s0:.3f} at t = 600, {s1:.3f} at t = 1200")
sg = R['shared_clock_kink']
check('T7', all(abs(r['keep'] - 1) < 0.06 and abs(r['moved'] / r['expected'] - 1) < 0.03 for r in sg),
      "shared clock: " + ', '.join(f"h={r['h']} v={r['v']}: height {r['keep']:.3f}, moved {r['moved']:.0f}/{r['expected']:.0f}" for r in sg))
kd = R['k_drops_out']
check('T8', all(r['max_u_diff'] < 1e-8 for r in kd), "largest difference " + f"{max(r['max_u_diff'] for r in kd):.1e} over k = " + ', '.join(str(r['k']) for r in kd))
# T9: exact linear row by Fourier (a small bump on the clock row is the straight spring, T5)
N = 1 << 16; n = np.arange(N) + 0.5; w = 20.0
r0 = 0.05 / np.cosh(np.clip((n - 600) / w, -300, 300)) ** 2
p0 = -0.5 * (r0 + np.roll(r0, 1)); rd0 = np.roll(p0, -1) - p0
q = 2 * np.pi * np.fft.rfftfreq(N); om = 2 * np.abs(np.sin(q / 2)); om[0] = 1.0
R0, Rd0 = np.fft.rfft(r0), np.fft.rfft(rd0)
peak = lambda t: np.fft.irfft(R0 * np.cos(om * t) + Rd0 * np.sin(om * t) / om, N).max() / r0.max()
h400, h20k = peak(400.0), peak(100000.0)
check('T9', h400 > 0.99 and h20k < 0.75, f"wide gentle bump: height {h400:.3f} after 400 cells, {h20k:.3f} after 100000")
drift = max(max(x[4] for x in rows) for rows in tr.values())
check('T10', drift < 1e-3, f"largest relative energy drift {drift:.1e}")
print(f"{npass} of {len(out)} pass")
open('checks_output.txt', 'w').write('\n'.join(out) + f"\n{npass} of {len(out)} pass\n")
