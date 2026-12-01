"""6.2.9 runs, part 2: the dial as wavelet scale (Farge and Schneider's coherent vortex extraction, credited),
reworked in the law's terms. Reads snapshots.npz from runs.py; writes runs2_results.json. About a minute."""
import json, time
import numpy as np
from grain import *

LEVELS = 6
S = np.load("snapshots.npz")


def upsample(w, m):
    """Spectral zero-pad of an n x n field to m x m."""
    n = w.shape[0]
    wh = np.fft.fft2(w) * (m / n) ** 2
    k = np.fft.fftfreq(n, 1.0 / n).astype(int)
    out = np.zeros((m, m), complex)
    out[np.ix_(k % m, k % m)] = wh
    return np.real(np.fft.ifft2(out))


def rel(a, b):
    return float(np.sqrt(np.sum((a - b) ** 2) / np.sum(b ** 2)))


def dial_table(w):
    """At grain N (grid N x N, so the wavelet levels coarser than 256/N cells are 'on the grid'), three fields:
    plain cut (only what the grid holds), the coherent dial (grid content plus the coherent coefficients below
    the grid), and Stam's run on that grid."""
    c = wavedec2(w, LEVELS)
    eps, hist = farge_threshold(c)
    n = w.shape[0]
    rows = []
    for N in (32, 64, 128, 256):
        J = int(np.log2(N)) - (int(np.log2(n)) - LEVELS)       # number of detail levels the grid holds whole
        cut = [c[0]] + [lev if j < J else tuple(0 * x for x in lev) for j, lev in enumerate(c[1:])]
        coh = split(c, eps, keep_from=J)
        kept = c[0].size + sum(int(np.count_nonzero(x)) for lev in coh[1:] for x in lev)
        rows.append(dict(N=N, J=J, cut=rel(waverec2(cut), w), coherent=rel(waverec2(coh), w),
                         coherent_coeffs=kept, grid_coeffs=N * N,
                         subgrid_coherent_enstrophy=float(sum(np.sum(x ** 2) for lev in coh[1 + J:] for x in lev) / np.sum(w ** 2))))
    return eps, hist, rows


def cvs_reversal(n=128, T=4.0, every=0.25):
    """A coherent-vortex run (after Farge and Schneider 2001): the exact solver, but every 'every' time units the
    incoherent part is dropped. Run to T with no viscosity, turn round, run back; also report what was dropped."""
    b = spectral_vorticity_box(n, 0.0)
    s = Stam2D(n, 0)
    u, v = shear_layer(s.X, s.Y)
    u, v = s.projected(u, v)
    k = np.fft.fftfreq(n, 1.0 / n)
    KX, KY = np.meshgrid(k, k)
    w = np.real(np.fft.ifft2(1j * KX * np.fft.fft2(v) - 1j * KY * np.fft.fft2(u)))
    w = np.fft.irfft2(np.fft.rfft2(w) * b.mask, s=(n, n))
    w0 = w.copy()
    dt = 0.01 * 256 / n
    m = int(round(every / dt))
    dropped = []
    for sign in (+1, -1):
        if sign < 0:
            w = -w
        for _ in range(int(round(T / every))):
            _, ws = b.run(w, every, dt, m)
            w = ws[-1]
            c = wavedec2(w, LEVELS)
            eps, _ = farge_threshold(c)
            wc = waverec2(split(c, eps))
            dropped.append(float(np.sum((w - wc) ** 2) / np.sum(w ** 2)))
            w = wc
    return dict(back=rel(-w, w0), dropped_each=dropped, dropped_total=float(np.sum(dropped)))


def threshold_in_time(T=12.0, every=0.5):
    """The self-set threshold along the reference run: a nonzero fixed point exists only once the flow has an
    incoherent part to set it."""
    b = spectral_vorticity_box(256, 5e-4)
    s = Stam2D(256, 0)
    u, v = shear_layer(s.X, s.Y)
    u, v = s.projected(u, v)
    k = np.fft.fftfreq(256, 1.0 / 256)
    KX, KY = np.meshgrid(k, k)
    w0 = np.real(np.fft.ifft2(1j * KX * np.fft.fft2(v) - 1j * KY * np.fft.fft2(u)))
    ts, ws = b.run(w0, T, 0.01, int(round(every / 0.01)))
    out = []
    for t, w in zip(ts, ws):
        c = wavedec2(w, LEVELS)
        eps, hist = farge_threshold(c, iters=200)
        d = np.concatenate([x.ravel() for lev in c[1:] for x in lev])
        out.append(dict(t=float(t), eps=float(eps), iters=len(hist), eps0=float(hist[0]),
                        kept=float((np.abs(d) >= eps).mean())))
    return out


if __name__ == "__main__":
    t0 = time.time()
    out = {}
    for tt in ("4.0", "8.0", "12.0"):
        w = S[f"spec_0.0005_{tt}"]
        eps, hist, rows = dial_table(w)
        for r in rows:
            r["stam"] = rel(upsample(S[f"stam_{r['N']}_0.0_{tt}"], w.shape[0]), w) if f"stam_{r['N']}_0.0_{tt}" in S else None
        c = wavedec2(w, LEVELS)
        wc = waverec2(split(c, eps))
        wi = w - wc
        kurt = lambda f: float(np.mean((f - f.mean()) ** 4) / np.var(f) ** 2)
        out[tt] = dict(eps=float(eps), hist=[float(x) for x in hist], rows=rows,
                       kept_share=float((c[0].size + sum(int((np.abs(x) >= eps).sum()) for lev in c[1:] for x in lev)) / w.size),
                       enstrophy_kept=float(np.sum(wc ** 2) / np.sum(w ** 2)),
                       kurtosis_total=kurt(w), kurtosis_incoherent=kurt(wi))
        print(tt, round(time.time() - t0, 1))
    out["cvs_reversal"] = cvs_reversal()
    out["threshold_in_time"] = threshold_in_time()
    print("cvs", round(time.time() - t0, 1))
    json.dump(out, open("runs2_results.json", "w"), indent=1)
