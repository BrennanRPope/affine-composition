"""DRAFT. Round 7 analysis: viscosity and wall stickiness (runs/visc/v_*.json from wall_visc.py)."""
import json, glob, re, numpy as np

ELLS = [0.0, 0.001, 0.01, 0.1, np.inf]


def load():
    R = {}
    for f in glob.glob('runs/visc/v_m*_nu*_ell*.json'):
        d = json.load(open(f))
        R[(d['M'], float(d['nu']), float(d['ell']))] = d
    return R


def curve(d):
    t = np.array([q['t'] for q in d['rows']]); w = np.array([q['wmax'] for q in d['rows']])
    return t, w


def agree(d1, d2, tol=0.01):
    """Last time up to which two grids agree on the peak spin within tol (relative)."""
    t1, w1 = curve(d1); t2, w2 = curve(d2)
    tt = t2[t2 <= t1[-1]]
    g = np.abs(np.interp(tt, t1, w1)/np.interp(tt, t2, w2) - 1)
    bad = np.nonzero(g > tol)[0]
    return float(tt[bad[0]]) if len(bad) else float(tt[-1])


def summary(R, nu, ell, M):
    d = R[(M, nu, ell)]; t, w = curve(d)
    i0 = np.searchsorted(t, 2e-4)
    return dict(w_start=float(w[i0]), w_end=float(w[-1]), w_peak=float(w.max()), t_peak=float(t[w.argmax()]),
                t_end=float(t[-1]), gain=float(w.max()/w[i0]))
