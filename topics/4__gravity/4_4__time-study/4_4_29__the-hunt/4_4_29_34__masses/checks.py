"""4.4.29.34 masses: does the clock net give anything a definite mass?

M1  a lone kept turn: its cost against box size (2D slice of a straight kept turn).
M2  a kept turn and its opposite: cost against their distance.
M3  wave masses: lowest frequency of turn waves and of size waves (the latter
    only with the borrowed size-holding cost of 4.4.29.33.1).
M4  the only knob-free numbers: squared turn counts, against measured ratios.
Writes checks_output.txt and results.json.  About half a minute on one core.
"""
import json, math
import numpy as np
from scipy.optimize import minimize

out = []
def say(s=""):
    print(s); out.append(s)
res = {}

# ---------- relaxed unit-clock net on a 2D slice, fixed edge ----------
def relax(theta0, fixed):
    """minimise sum over links of 1 - cos(dtheta) with edge cells held."""
    free = ~fixed
    th = theta0.copy()
    def f(x):
        th[free] = x
        dx = th[1:, :] - th[:-1, :]; dy = th[:, 1:] - th[:, :-1]
        e = (1 - np.cos(dx)).sum() + (1 - np.cos(dy)).sum()
        g = np.zeros_like(th)
        sx = np.sin(dx); sy = np.sin(dy)
        g[1:, :] += sx; g[:-1, :] -= sx
        g[:, 1:] += sy; g[:, :-1] -= sy
        return e, g[free]
    r = minimize(f, th[free], jac=True, method='L-BFGS-B',
                 options={'maxiter': 200000, 'maxfun': 400000, 'gtol': 1e-11, 'ftol': 1e-16, 'maxcor': 30})
    th[free] = r.x
    return r.fun

def grid(L):
    c = (L - 1) / 2.0
    y, x = np.mgrid[0:L, 0:L].astype(float)
    fixed = np.zeros((L, L), bool)
    fixed[0, :] = fixed[-1, :] = fixed[:, 0] = fixed[:, -1] = True
    return x - c, y - c, fixed

# M1
say("M1. A lone kept turn: cost against box size (edge held at the turn's own pattern)")
Ls = [16, 32, 64, 128, 256]
E1 = []
for L in Ls:
    x, y, fixed = grid(L)
    E1.append(relax(np.arctan2(y, x), fixed))
    say(f"  L = {L:4d}: cost = {E1[-1]:8.4f}")
s, c = np.polyfit(np.log(Ls), E1, 1)
inc = [E1[i + 1] - E1[i] for i in range(len(Ls) - 1)]
say(f"  fit cost = {s:.4f}·ln L + {c:.3f};  slope / pi = {s / math.pi:.4f}")
say(f"  cost added per doubling of the box: " + ", ".join(f"{d:.3f}" for d in inc)
    + f"  (pi·ln 2 = {math.pi * math.log(2):.3f})")
m1 = abs(s / math.pi - 1) < 0.02 and all(abs(d / (math.pi * math.log(2)) - 1) < 0.03 for d in inc[1:])
say(f"  {'PASS' if m1 else 'FAIL'}: the cost grows as pi·ln(box) without limit, so a lone turn has no mass of its own")
res['M1'] = dict(L=Ls, E=E1, slope=s, const=c); res['M1_pass'] = bool(m1)

# M2
say("\nM2. A kept turn and its opposite, distance d apart, in a 128-cell box (the four cells round each core held)")
L = 128
x, y, fixed0 = grid(L)
ds = [2, 4, 8, 16, 32]
E2 = []
for d in ds:
    th = np.arctan2(y, x - d / 2.0) - np.arctan2(y, x + d / 2.0)
    fixed = fixed0.copy()
    for cx in (d / 2.0, -d / 2.0):
        fixed |= (np.abs(x - cx) < 0.6) & (np.abs(y) < 0.6)
    E2.append(relax(th, fixed))
    say(f"  d = {d:3d}: cost = {E2[-1]:8.4f}")
s2, c2 = np.polyfit(np.log(ds), E2, 1)
say(f"  fit cost = {s2:.4f}·ln d + {c2:.3f};  slope / (2 pi) = {s2 / (2 * math.pi):.4f}")
m2 = abs(s2 / (2 * math.pi) - 1) < 0.05 and all(np.diff(E2) > 0)
say(f"  {'PASS' if m2 else 'FAIL'}: the pair's cost is finite but runs smoothly with d: a continuum, no preferred mass")
res['M2'] = dict(d=ds, E=E2, slope=s2, const=c2); res['M2_pass'] = bool(m2)

# M3: lowest frequencies from the lossless dynamics psi'' = lap psi - lam(|psi|^2-1) psi
say("\nM3. Wave masses: lowest frequency of small waves on a 1D ring of 256 cells")
N = 256
def freq(lam, kind, q_index, T=400.0, dt=0.02, amp=1e-4):
    j = np.arange(N); q = 2 * math.pi * q_index / N
    if kind == 'turn':
        psi = np.exp(1j * amp * np.cos(q * j))
    else:
        psi = (1 + amp * np.cos(q * j)).astype(complex)
    v = np.zeros(N, complex)
    def acc(p):
        return np.roll(p, 1) + np.roll(p, -1) - 2 * p - lam * (np.abs(p) ** 2 - 1) * p
    sig = []
    a = acc(psi)
    for n in range(int(T / dt)):
        v += 0.5 * dt * a; psi += dt * v; a = acc(psi); v += 0.5 * dt * a
        mode = np.angle(psi) if kind == 'turn' else np.abs(psi) - 1
        sig.append((mode * np.cos(q * j)).sum())
    sig = np.array(sig); sig -= sig.mean()
    # frequency from zero crossings
    zc = np.where(np.diff(np.sign(sig)) != 0)[0]
    return math.pi * (len(zc) - 1) / ((zc[-1] - zc[0]) * dt) if len(zc) > 2 else 0.0
rows = []
for lam in [0.0, 0.1, 0.5]:
    for kind in ['turn', 'size']:
        if kind == 'size' and lam == 0.0:
            continue
        w = [freq(lam, kind, qi) for qi in (1, 2, 4)]
        qs = [2 * math.pi * qi / N for qi in (1, 2, 4)]
        # extrapolate omega^2 to q = 0 (lattice: omega^2 = gap^2 + 4 sin^2(q/2))
        w2 = [wi ** 2 - 4 * math.sin(qq / 2) ** 2 for wi, qq in zip(w, qs)]
        gap = math.sqrt(max(np.mean(w2), 0.0))
        rows.append(dict(lam=lam, kind=kind, w=w, gap=gap))
        pred = math.sqrt(2 * lam) if kind == 'size' else 0.0
        say(f"  knob {lam:3.1f}, {kind} waves: omega at the three longest waves = "
            + ", ".join(f"{wi:.4f}" for wi in w) + f";  gap = {gap:.4f} (expected {pred:.4f})")
m3 = all(abs(r['gap'] - (math.sqrt(2 * r['lam']) if r['kind'] == 'size' else 0)) < 0.01 for r in rows)
say(f"  {'PASS' if m3 else 'FAIL'}: turn waves have no lowest frequency (massless) at every knob; size waves get one, sqrt(2·knob), only from the borrowed knob")
say("  If the size is the clock's rate (4.4.29.33.2, S3) the knob must be 0, and then nothing has a gap.")
res['M3'] = rows; res['M3_pass'] = bool(m3)

# M4: knob-free numbers
say("\nM4. The only knob-free numbers: squared turn counts n^2 (far-field cost of n turns is n^2 times one turn's)")
# check n^2 scaling of the box-dominated part on the lattice
L = 128; x, y, fixed = grid(L)
En = [relax(n * np.arctan2(y, x), fixed) for n in (1, 2, 3)]
Lb = 256; xb, yb, fb = grid(Lb)
Enb = [relax(n * np.arctan2(yb, xb), fb) for n in (1, 2, 3)]
grow = [(b - a) for a, b in zip(En, Enb)]
say("  cost added from box 128 to 256 for n = 1, 2, 3: " + ", ".join(f"{g:.3f}" for g in grow)
    + "  ratios " + ", ".join(f"{g / grow[0]:.3f}" for g in grow))
meas = {'muon/electron (CODATA 2018; via muonium, QED: borrowed)': 206.7682830,
        'tau/muon (PDG 2022 tau mass from threshold scans, raw kinematics; muon borrowed as above)': 1776.86 / 105.6583755}
hits = {}
for k, v in meas.items():
    n = round(math.sqrt(v)); lo, hi = math.floor(math.sqrt(v)), math.ceil(math.sqrt(v))
    near = min((lo, hi), key=lambda m: abs(m * m - v))
    off = (near * near - v) / v
    hits[k] = dict(value=v, nearest_square=near * near, n=near, off=off)
    say(f"  {k}: {v:.4f}; nearest square {near}^2 = {near*near} ({100*off:+.2f}%)")
m4 = abs(grow[1] / grow[0] - 4) < 0.1 and abs(grow[2] / grow[0] - 9) < 0.2 and all(abs(h['off']) > 0.02 for h in hits.values())
say(f"  {'PASS' if m4 else 'FAIL'}: far-field costs go as n^2; neither lepton ratio is a square (both miss by about 5%), so squared counts don't give the masses")
res['M4'] = dict(box_growth=grow, measured=hits); res['M4_pass'] = bool(m4)

say("\nAll: " + ("PASS" if all(res[k] for k in res if k.endswith('_pass')) else "FAIL"))
open('checks_output.txt', 'w').write("\n".join(out) + "\n")
json.dump(res, open('results.json', 'w'), indent=1)
