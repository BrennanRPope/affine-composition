"""4.4.29.35: does a travelling bump hold its shape on one row of the clock net?

One row of cells, each with its own clock theta_n (axiom 2), syncing toward its two neighbours at the
cost 1 - cos(theta_{n+1} - theta_n) (axiom 3, the net of C75 and 0.8). We work in the clock differences
r_n = theta_{n+1} - theta_n ("strain") and the clock rates p_n, which only see differences (C69).

Motion:
  x = 1 (axiom 5 off): each step reads only the last state -> overdamped sync, dtheta/dt = force.
  x = 2 (axiom 5, flagged, mu = 1): momentum -> d2theta/dt2 = force (lossless Verlet).
Comparisons (borrowed, not from the axioms):
  'stiff'  : cost r^2/2 + r^4/4 (a stiffening spring, FPU-beta), to show what a soliton needs.
  'shared' : axiom 2 swapped for a pull h(1 - cos theta) toward one shared zero (0.8's knock-out):
             sine-Gordon, whose 2 pi kink is the classic 1D soliton.
  'kdial'  : clocks as real elements a on dial k, cost and kinetic term written through the lift
             u = ln(1 + k a)/k (C02); checks that k drops out.
Run: python3 runs.py  -> runs_results.json, runs_output.txt
"""
import json, numpy as np

N, DT = 4096, 0.05

def Vp(r, kind):
    if kind == 'clock': return np.sin(r)
    if kind == 'stiff': return r + r**3
    if kind == 'linear': return r
    raise ValueError(kind)

def strain_pulse(A, w, x0=600.0):
    n = np.arange(N) + 0.5
    return A / np.cosh(np.clip((n - x0) / w, -300, 300)) ** 2

def run_chain(A, w, v, T, kind='clock', x=2, snaps=()):
    """Strain form: dr_n/dt = p_{n+1} - p_n, dp_n/dt = V'(r_n) - V'(r_{n-1}). Periodic."""
    r = strain_pulse(A, w)
    p = -v * 0.5 * (r + np.roll(r, 1))          # right-moving start at speed v (sound speed is 1)
    out = {}
    steps = int(round(T / DT))
    snapset = {int(round(s / DT)): s for s in snaps}
    if x == 1:                                    # overdamped: dtheta/dt = force, so dr/dt = F_{n+1} - F_n
        for i in range(steps + 1):
            if i in snapset: out[snapset[i]] = r.copy()
            F = Vp(r, kind) - np.roll(Vp(r, kind), 1)
            r = r + DT * (np.roll(F, -1) - F)
        return r, out
    pv = p.copy()
    for i in range(steps + 1):                    # velocity Verlet
        if i in snapset: out[snapset[i]] = r.copy()
        pv = pv + 0.5 * DT * (Vp(r, kind) - np.roll(Vp(r, kind), 1))
        r = r + DT * (np.roll(pv, -1) - pv)
        pv = pv + 0.5 * DT * (Vp(r, kind) - np.roll(Vp(r, kind), 1))
    return r, out

def trace(A, w, v, T, kind='clock', every=10.0):
    """Leading pulse over time: tallest strain, its half-height width, energy drift, bonds slipped past a half turn."""
    r = strain_pulse(A, w); pv = -v * 0.5 * (r + np.roll(r, 1))
    V = (lambda r: 1 - np.cos(r)) if kind == 'clock' else (lambda r: r**2/2 + r**4/4) if kind == 'stiff' else (lambda r: r**2/2)
    E = lambda r, p: float(np.sum(V(r) + 0.5 * p * p))
    E0 = E(r, pv); rows = []
    stride = int(round(every / DT))
    for i in range(int(round(T / DT)) + 1):
        if i % stride == 0:
            j = int(np.argmax(r)); h = r[j]
            above = r > h / 2
            lo = j
            while lo > 0 and above[lo - 1]: lo -= 1
            hi = j
            while hi < N - 1 and above[hi + 1]: hi += 1
            rows.append([round(i * DT, 6), float(h), int(hi - lo + 1), int(np.sum(np.abs(r) > np.pi)), abs(E(r, pv) - E0) / E0])
        pv = pv + 0.5 * DT * (Vp(r, kind) - np.roll(Vp(r, kind), 1))
        r = r + DT * (np.roll(pv, -1) - pv)
        pv = pv + 0.5 * DT * (Vp(r, kind) - np.roll(Vp(r, kind), 1))
    return rows

def shape_scores(r0, r1):
    """keep: tallest |r| now over tallest at start. match: best normalised overlap of the start shape
    with the end profile at any shift (1 = same shape somewhere on the row)."""
    keep = np.abs(r1).max() / np.abs(r0).max()
    f0, f1 = np.fft.rfft(r0), np.fft.rfft(r1)
    c = np.fft.irfft(f1 * np.conj(f0), N)
    match = c.max() / (np.linalg.norm(r0) * np.linalg.norm(r1))
    shift = int(np.argmax(c)); shift = shift if shift < N // 2 else shift - N
    return float(keep), float(match), shift

def sine_gordon_kink(v, h, T, x0=600.0):
    """theta form with a pull to one shared zero: theta_tt = sin(dtheta right) - sin(dtheta left) - h sin theta."""
    n = np.arange(N, dtype=float)
    g = 1 / np.sqrt(1 - v * v); m = np.sqrt(h)
    z = np.clip(g * m * (n - x0), -300, 300)
    th = 4 * np.arctan(np.exp(z))
    pv = -v * g * m * 2 / np.cosh(z)
    th0 = th.copy()
    def F(t):
        d = np.diff(t)
        f = np.zeros_like(t); f[:-1] += np.sin(d); f[1:] -= np.sin(d)
        return f - h * np.sin(t)
    for _ in range(int(round(T / DT))):
        pv = pv + 0.5 * DT * F(th); th = th + DT * pv; pv = pv + 0.5 * DT * F(th)
    # compare profile shape (slope of theta) with the starting kink moved by v*T
    s0, s1 = np.diff(th0), np.diff(th)
    keep = s1.max() / s0.max()
    pos0 = np.argmax(s0); pos1 = np.argmax(s1)
    return float(keep), float(pos1 - pos0), th0, th

def kdial_check(k, A=0.3, w=5.0, T=100.0):
    """Element a on dial k, theta-form chain, cost (u_{n+1}-u_n)^2/2 with u = ln(1+k a)/k, kinetic u_t^2/2.
    Integrate in a directly: a_tt = (1+k a)*Lap(u) + k a_t^2/(1+k a). Compare with the linear chain in u."""
    n = np.arange(512, dtype=float)
    u0 = A * np.exp(-((n - 200) / w) ** 2)
    ut0 = -np.gradient(u0)
    lap = lambda u: np.roll(u, 1) - 2 * u + np.roll(u, -1)
    # linear reference in u (RK4)
    def rk4(f, y, dt, steps):
        for _ in range(steps):
            k1 = f(y); k2 = f(y + 0.5 * dt * k1); k3 = f(y + 0.5 * dt * k2); k4 = f(y + dt * k3)
            y = y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        return y
    M = len(n); dt = 0.02; steps = int(T / dt)
    fu = lambda y: np.concatenate([y[M:], lap(y[:M])])
    yu = rk4(fu, np.concatenate([u0, ut0]), dt, steps)
    if k == 0:
        a0, at0 = u0, ut0
        tou = lambda a: a
    else:
        a0 = (np.exp(k * u0) - 1) / k; at0 = ut0 * (1 + k * a0)
        tou = lambda a: np.log1p(k * a) / k
    def fa(y):
        a, at = y[:M], y[M:]
        return np.concatenate([at, (1 + k * a) * lap(tou(a)) + k * at ** 2 / (1 + k * a)])
    ya = rk4(fa, np.concatenate([a0, at0]), dt, steps)
    return float(np.abs(tou(ya[:M]) - yu[:M]).max()), float(np.abs(ya[:M]).max()), float(np.abs(a0).max())

if __name__ == '__main__':
    res = {'N': N, 'dt': DT}
    T, W = 400.0, 5.0
    lines = []
    # 1. x = 1: no travel
    r0 = strain_pulse(0.5, W)
    r1, _ = run_chain(0.5, W, 1.0, 100.0, 'clock', x=1)
    kp, mt, sh = shape_scores(r0, r1)
    res['x1'] = {'A': 0.5, 'T': 100.0, 'keep': kp, 'match': mt, 'shift': sh}
    lines.append(f"x=1 (no momentum), A=0.5, t=100: keep {kp:.3f}, match {mt:.3f}, moved {sh} cells")
    # 2. x = 2 clock chain: sweep size and speed
    sweep = []
    for A in [0.05, 0.3, 0.8, 1.5, 2.5]:
        for v in [0.6, 0.9, 1.0, 1.1]:
            r1, _ = run_chain(A, W, v, T, 'clock')
            kp, mt, sh = shape_scores(strain_pulse(A, W), r1)
            sweep.append({'A': A, 'v': v, 'keep': kp, 'match': mt, 'shift': sh})
            lines.append(f"clock x=2  A={A:<4} v={v:<3}: keep {kp:.3f} match {mt:.3f} moved {sh}")
    res['clock_sweep'] = sweep
    # width sweep at the sound speed, small and large bump
    wsw = []
    for w in [2.0, 5.0, 10.0, 20.0]:
        for A in [0.05, 1.5]:
            r1, _ = run_chain(A, w, 1.0, T, 'clock')
            kp, mt, sh = shape_scores(strain_pulse(A, w), r1)
            wsw.append({'w': w, 'A': A, 'keep': kp, 'match': mt, 'shift': sh})
            lines.append(f"clock x=2  w={w:<4} A={A:<4} v=1.0: keep {kp:.3f} match {mt:.3f} moved {sh}")
    res['clock_width'] = wsw
    # 3. borrowed: stiffening spring, and the linear chain
    for kind in ['linear', 'stiff']:
        rows = []
        for A in [0.05, 0.3, 0.8, 1.5]:
            r1, _ = run_chain(A, W, 1.0, T, kind)
            kp, mt, sh = shape_scores(strain_pulse(A, W), r1)
            rows.append({'A': A, 'keep': kp, 'match': mt, 'shift': sh})
            lines.append(f"{kind:6} x=2  A={A:<4} v=1.0: keep {kp:.3f} match {mt:.3f} moved {sh}")
        res[kind] = rows
    # 4. borrowed: shared clock (axiom 2 out) -> sine-Gordon kink
    sg = []
    for h in [0.01, 0.04]:
        for v in [0.3, 0.6]:
            kp, mv, _, _ = sine_gordon_kink(v, h, 400.0)
            sg.append({'h': h, 'v': v, 'keep': kp, 'moved': mv, 'expected': v * 400.0})
            lines.append(f"shared clock h={h} v={v}: kink keep {kp:.3f}, moved {mv:.0f} (expected {v*400:.0f})")
    res['shared_clock_kink'] = sg
    # 5. k drops out
    kd = []
    for k in [0.0, 0.5, 1.0, 2.0, -1.0]:
        err, amax, a0 = kdial_check(k)
        kd.append({'k': k, 'max_u_diff': err, 'a_peak_start': a0})
        lines.append(f"dial k={k:<4}: reading through the lift matches the k=0 chain to {err:.1e}")
    res['k_drops_out'] = kd
    # 6. the leading pulse over time (for the pictures and the lasting test)
    tr = {}
    for name, A, w, kind, T2 in [('linear_A0.3', 0.3, 5.0, 'linear', 1200.0), ('clock_A0.05', 0.05, 5.0, 'clock', 1200.0),
                                  ('clock_A0.3', 0.3, 5.0, 'clock', 1200.0), ('clock_A0.8', 0.8, 5.0, 'clock', 1200.0),
                                  ('clock_A1.5', 1.5, 5.0, 'clock', 400.0), ('clock_w20_A1.5', 1.5, 20.0, 'clock', 400.0),
                                  ('stiff_A0.3', 0.3, 5.0, 'stiff', 1200.0), ('stiff_A0.8', 0.8, 5.0, 'stiff', 1200.0)]:
        rows = trace(A, w, 1.0, T2, kind)
        tr[name] = rows
        a, b = rows[len(rows) // 2], rows[-1]
        lines.append(f"trace {name:15}: peak {rows[0][1]:.3f} -> {a[1]:.3f} (t={a[0]:.0f}) -> {b[1]:.3f} (t={b[0]:.0f}); "
                     f"width {rows[0][2]} -> {a[2]} -> {b[2]}; bonds past a half turn at end {b[3]}; max energy drift {max(x[4] for x in rows):.1e}")
    res['traces'] = tr
    json.dump(res, open('runs_results.json', 'w'), indent=1)
    open('runs_output.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
