"""4.4.29.33.3.1: does a warm, lossless 3D clock net carry kept turns past the old 12-cell floor?

Kept turns wound once around the box: two straight lines along z, charges +1 and -1, a distance d apart in x.
A line that wraps the periodic box can't shrink away (a loop can); it can only move, or meet its opposite.
Net as on 4.4.29.33: unit clocks on a periodic cubic grid of 96 x 96 x 8 cells (wide in x and y so the cold floor
of C75 holds, as a first try in a 36^3 box showed it doesn't there; 8 deep in z, the lines' direction), cost 1 - cos per link, unit inertia, lossless
x = 2 (Verlet, dt = 0.05). The pair field is built from image sums, then settled with heavy loss (gamma = 10, 300 time units: plain sync in effect) so the
lines sit at rest in their dips, as the cold nets of C75 did. Then rates are drawn at random (mean square 2*heat0,
which settles to about heat0) and the net runs with no loss.
Tracked every 10 time units, slice by slice in z: the winding of the loop along y through each column x. It is 1
between the two lines and 0 outside, so the width of that band is the lines' distance, and its middle is where the
pair sits. Small thermal loops don't change it on average. Writes runs_results.json."""
import json, math, sys, time
import numpy as np
dt, L, LZ = 0.05, 96, 8
Y0 = L / 2
def force(th):
    f = np.zeros_like(th)
    for ax in range(3):
        f += np.sin(np.roll(th, -1, ax) - th) + np.sin(np.roll(th, 1, ax) - th)
    return f
def wrap(a): return (a + math.pi) % (2 * math.pi) - math.pi
def pair_field(x0, x1):
    x, y = np.meshgrid(np.arange(L) + 0.5, np.arange(L) + 0.5, indexing='ij')
    th = np.zeros((L, L))
    for i in range(-3, 4):
        for j in range(-3, 4):
            th += np.arctan2(y - Y0 + j * L, x - x0 + i * L) - np.arctan2(y - Y0 + j * L, x - x1 + i * L)
    return th[:, :, None]
def band(th):
    """winding along y for every (x, z) column -> per slice: band width and band middle (circular mean over x)."""
    w = np.rint(wrap(np.roll(th, -1, 1) - th).sum(axis=1) / (2 * math.pi))   # shape (L, L): x, z
    on = np.abs(w) > 0.5
    width = on.sum(axis=0)                                                   # per z slice
    ang = 2 * math.pi * (np.arange(L) + 0.5) / L
    mid = np.array([math.atan2(np.sin(ang[on[:, z]]).sum(), np.cos(ang[on[:, z]]).sum()) * L / (2 * math.pi) % L
                    if on[:, z].any() else np.nan for z in range(th.shape[2])])
    return width, mid
def settle(th, steps=6000, gamma=10.0):
    v = np.zeros_like(th); f = force(th); fac = math.exp(-gamma * dt / 2)
    for _ in range(steps):
        v = fac * (v + 0.5 * dt * f); th = th + dt * v; f = force(th); v = fac * v + 0.5 * dt * f
    return th
SETTLED = {}
def settled(d):
    if d not in SETTLED:
        x0 = (L - d) / 2; SETTLED[d] = settle(pair_field(x0, x0 + d), steps=80000)   # 4000 time units, in 2D
    return np.repeat(SETTLED[d], LZ, axis=2)
def run(d, heat0, t_end, seed, every=10):
    th = settled(d)
    w0, m0 = band(th)
    rng = np.random.default_rng(seed); v = rng.normal(0, math.sqrt(2 * heat0), th.shape) if heat0 > 0 else np.zeros_like(th)
    f = force(th); rows = []; nev = round(every / dt)
    for n in range(round(t_end / dt) + 1):
        if n % nev == 0:
            w, m = band(th)
            rows.append(dict(t=n * dt, heat=float((v ** 2).mean()), width=float(np.median(w)), wmean=float(w.mean()),
                             paired=float((w > 0).mean()), mid=float(np.nanmedian(m)) if np.isfinite(m).any() else None))
        v += 0.5 * dt * f; th += dt * v; f = force(th); v += 0.5 * dt * f
    return dict(d=d, heat0=heat0, seed=seed, settled_width=float(np.median(w0)), rows=rows)
if __name__ == '__main__':
    plan = [(16, 0.0, 600, 1), (16, 0.5, 1000, 2), (16, 1.0, 1000, 3), (16, 1.5, 1000, 4), (48, 1.0, 1500, 5)]
    if len(sys.argv) > 1: plan = plan[:int(sys.argv[1])]
    out = {'L': L, 'LZ': LZ, 'dt': dt, 'runs': []}
    for d, h, te, s in plan:
        t0 = time.time(); r = run(d, h, te, s); out['runs'].append(r)
        last = r['rows'][-1]
        meet = next((x['t'] for x in r['rows'] if x['paired'] < 0.5), None)
        print(f"d={d} heat0={h}: settled width {r['settled_width']}, final heat {last['heat']:.2f}, width {last['width']}, "
              f"paired {last['paired']:.2f}, mid {last['mid']}, met at {meet}  ({time.time()-t0:.0f}s)", flush=True)
        json.dump(out, open('runs_results.json', 'w'), indent=0)
