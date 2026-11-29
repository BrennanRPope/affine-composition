"""DRAFT. Analysis of the wall runs (wall.py: w_*.json; wall_dial.py: d_*.json) in runs/wall."""
import glob, json, re, numpy as np
from scipy.optimize import curve_fit

T_LUO_HOU = 0.0035056      # Luo and Hou (2014), their estimate of the blow-up time for this start


def load(kind='d', d='runs/wall'):
    out = {}
    for f in glob.glob(f'{d}/{kind}_m*_n*_th*.json'):
        r = json.load(open(f)); out[(r['M'], float(r['theta']))] = r
    return out


def width(q):
    """The tighter of the two directions, in units of the usable spectrum: min(delta_z * kmax_z, beta_r * nmax_r)."""
    return min(q['zk'], q['rk'])


def t_trust(r, c=2.0, t_min=5e-4):
    """Last time the run is resolved to at least c (interpolated in log width); nan if never under-resolved."""
    rows = [q for q in r['rows'] if q['t'] > t_min]
    t = np.array([q['t'] for q in rows]); v = np.array([width(q) for q in rows])
    i = np.nonzero(v < c)[0]
    if not len(i):
        return np.nan
    i = i[0]
    if i == 0 or not np.isfinite(v[i - 1]):
        return float(t[i])
    a, b = np.log(v[i - 1]), np.log(v[i])
    return float(t[i - 1] + (t[i] - t[i - 1])*(a - np.log(c))/(a - b))


def grid_close(R, theta, grids=(64, 128, 256), c=2.0):
    t = [t_trust(R[(g, theta)], c) for g in grids]
    a, b = t[1] - t[0], t[2] - t[1]; ratio = b/a
    T = t[2] + b*ratio/(1 - ratio) if ratio < 1 else np.inf
    return dict(t=t, ratio=ratio, T=T)


def fit_width(r, t_lo, c_min=2.0):
    """Fit the tighter strip width w(t) on the resolved part after t_lo, two ways:
    power law A (T - t)^alpha (blow-up at T) and exponential A e^(-s t) (no blow-up). Returns both misfits (rms in log)."""
    rows = [q for q in r['rows'] if q['t'] > t_lo and np.isfinite(width(q)) and width(q) > c_min]
    t = np.array([q['t'] for q in rows]); w = np.array([width(q) for q in rows])
    f = lambda t, A, T, a: np.log(A) + a*np.log(np.clip(T - t, 1e-12, None))
    p, _ = curve_fit(f, t, np.log(w), p0=[1e3, t[-1]*1.15, 1.5], bounds=([1e-6, t[-1]*1.0001, 0.05], [1e12, 10*t[-1], 20]), maxfev=50000)
    mp = float(np.std(np.log(w) - f(t, *p)))
    pe = np.polyfit(t, np.log(w), 1); me = float(np.std(np.log(w) - np.polyval(pe, t)))
    return dict(T=float(p[1]), alpha=float(p[2]), misfit_power=mp, rate=float(-pe[0]), misfit_exp=me, n=len(t), t_end=float(t[-1]))
