"""6.2.9 runs: the granularity dial between Navier-Stokes and the graphics fluid. About two minutes on four cores.
Writes runs_results.json and snapshots.npz (the pictures read both)."""
import json, time
import numpy as np
from multiprocessing import Pool
from grain import *

NU = 5e-4          # the true viscosity of the 2D runs
T2 = 12.0          # 2D run length
GRIDS = [32, 48, 64, 96, 128, 192, 256]
SNAPS = [4.0, 8.0, 12.0]


def burgers_case(args):
    n, cfl, nu, trace = args
    f = np.sin
    h = TWO_PI / n
    u = stam_burgers(f(np.arange(n) * h), nu, 1.5, cfl * h, trace=trace)
    ne, e = fit_nu(u, f, 1.5, max(nu * 0.5, 1e-4), 1.0, iters=36)
    return dict(n=n, cfl=cfl, nu=nu, trace=trace, nu_eff=ne, err=e, h=h)


def init(s):
    u, v = shear_layer(s.X, s.Y)
    return s.projected(u, v)


def stam_case(args):
    n, eps = args
    s = Stam2D(n, NU)
    u, v = init(s)
    dt = 0.5 * s.h
    steps = int(round(T2 / dt))
    E, Z, NC, ts, snaps = [], [], [], [], {}
    for i in range(steps + 1):
        t = i * dt
        if i:
            if eps:
                fu, fv = confinement(s, u, v, eps)
                u, v = s.projected(u + dt * fu, v + dt * fv)
            u, v = s.step(u, v, dt)
        w = s.vorticity(u, v)
        E.append(energy(u, v, s.h)); Z.append(enstrophy(w, s.h)); ts.append(t)
        if i % max(1, int(round(0.25 / dt))) == 0:
            NC.append((t, len(charts(w, turn_share(*velocity_gradient(s, u, v)), s.h))))
        for ts_ in SNAPS:
            if abs(t - ts_) < dt / 2:
                snaps[ts_] = w
    E, Z = np.array(E), np.array(Z)
    nu_eff = -np.gradient(E, dt) / Z
    div = float(np.abs(s.divergence(u, v)).max())
    return dict(n=n, eps=eps, t=ts, E=E.tolist(), Z=Z.tolist(), nu_eff=nu_eff.tolist(), charts=NC, maxdiv=div,
                snaps={str(k): v for k, v in snaps.items()})


def spectral_case(args):
    nu, n = args
    b = spectral_vorticity_box(n, nu)
    s = Stam2D(n, 0)
    u, v = init(s)
    k = np.fft.fftfreq(n, 1.0 / n)
    KX, KY = np.meshgrid(k, k)
    w0 = np.real(np.fft.ifft2(1j * KX * np.fft.fft2(v) - 1j * KY * np.fft.fft2(u)))
    dt = 0.01 * 256 / n
    ts, ws = b.run(w0, T2, dt, int(round(0.25 / dt)))
    h = TWO_PI / n
    out = dict(nu=nu, n=n, t=ts.tolist(), Z=[enstrophy(w, h) for w in ws], charts=[], snaps={})
    for t, w in zip(ts, ws):
        wh = np.fft.rfft2(w)
        uu, vv = b.velocity(wh)
        ux = np.fft.irfft2(1j * b.KX * np.fft.rfft2(uu), s=(n, n)); uy = np.fft.irfft2(1j * b.KY * np.fft.rfft2(uu), s=(n, n))
        vx = np.fft.irfft2(1j * b.KX * np.fft.rfft2(vv), s=(n, n)); vy = np.fft.irfft2(1j * b.KY * np.fft.rfft2(vv), s=(n, n))
        out["charts"].append((float(t), len(charts(w, turn_share(ux, uy, vx, vy), h))))
        out.setdefault("E", []).append(energy(uu, vv, h))
        for ts_ in SNAPS:
            if abs(t - ts_) < 1e-6:
                out["snaps"][str(ts_)] = w
    return out


def reversal_case(args):
    """Run with no viscosity to t = 4, turn every velocity around, run 4 more: the exact equations come back to
    the start; whatever does not come back was lost to the grain."""
    kind, n = args
    T = 4.0
    if kind == "stam":
        s = Stam2D(n, 0.0)
        u, v = init(s)
        w0 = s.vorticity(u, v)
        dt = 0.5 * s.h
        for _ in range(int(round(T / dt))):
            u, v = s.step(u, v, dt)
        u, v = -u, -v
        for _ in range(int(round(T / dt))):
            u, v = s.step(u, v, dt)
        w1 = s.vorticity(-u, -v)
    else:
        b = spectral_vorticity_box(n, 0.0)
        s = Stam2D(n, 0)
        u, v = init(s)
        k = np.fft.fftfreq(n, 1.0 / n)
        KX, KY = np.meshgrid(k, k)
        w0 = np.real(np.fft.ifft2(1j * KX * np.fft.fft2(v) - 1j * KY * np.fft.fft2(u)))
        dt = 0.01 * 256 / n
        _, ws = b.run(w0, T, dt, int(round(T / dt)))
        _, ws2 = b.run(-ws[-1], T, dt, int(round(T / dt)))
        w0 = np.fft.irfft2(np.fft.rfft2(w0) * b.mask, s=(n, n))
        w1 = -ws2[-1]
    return dict(kind=kind, n=n, back=float(np.sqrt(np.sum((w1 - w0) ** 2) / np.sum(w0 ** 2))))


if __name__ == "__main__":
    t0 = time.time()
    with Pool(4) as pool:
        burg = pool.map(burgers_case, [(n, 0.5, nu, 1) for n in (32, 64, 128, 256, 512) for nu in (0.05, 0.02, 0.0)]
                        + [(128, c, 0.05, tr) for c in (0.25, 0.5, 0.75, 0.9, 1.25, 1.5, 2.0) for tr in (1, 8)])
        print("burgers", round(time.time() - t0, 1)); t1 = time.time()
        stam = pool.map(stam_case, [(n, 0.0) for n in reversed(GRIDS)] + [(64, 2.0), (64, 6.0)])
        print("stam", round(time.time() - t1, 1)); t1 = time.time()
        nus = [NU, 0.002, 0.004, 0.008, 0.012, 0.016, 0.024]
        spec = pool.map(spectral_case, [(nu, 256) for nu in nus])
        print("spectral", round(time.time() - t1, 1)); t1 = time.time()
        rev = pool.map(reversal_case, [("stam", n) for n in (32, 64, 128, 256)] + [("spectral", 128), ("spectral", 256)])
        print("reversal", round(time.time() - t1, 1))
    snaps = {}
    for r in stam:
        for k, v in r.pop("snaps").items():
            snaps[f"stam_{r['n']}_{r['eps']}_{k}"] = v
    for r in spec:
        for k, v in r.pop("snaps").items():
            snaps[f"spec_{r['nu']}_{k}"] = v
    match = []
    for tt in ("8.0", "12.0"):
        for n in GRIDS:
            w = snaps[f"stam_{n}_0.0_{tt}"]
            errs = []
            for nu in nus:
                ref = coarse_grain(snaps[f"spec_{nu}_{tt}"], n)
                errs.append(float(np.sqrt(np.sum((w - ref) ** 2) / np.sum(ref ** 2))))
            match.append(dict(t=float(tt), n=n, nus=nus, errs=errs))
    keep = ([f"spec_{NU}_{t}" for t in ("4.0", "8.0", "12.0")] + ["spec_0.008_12.0"]
            + [f"stam_{n}_0.0_{t}" for n in (32, 64, 128, 256) for t in ("4.0", "8.0", "12.0")] + ["stam_64_6.0_12.0"])
    np.savez_compressed("snapshots.npz", **{k: snaps[k].astype(np.float32) for k in keep})
    json.dump(dict(burgers=burg, stam=stam, match=match, spectral=spec, reversal=rev, NU=NU, T2=T2),
              open("runs_results.json", "w"))
    print("total", round(time.time() - t0, 1))
