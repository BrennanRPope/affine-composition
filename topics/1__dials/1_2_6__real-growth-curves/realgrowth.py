"""Real growth curves on the growth dial (tree 1.2.6): data loaders, the curve families and the fits.

The growth dial (1.2.5): dN/dt = r N^(1 - k). Write rho = d ln N / dt for the growth rate per head and
E = 1/rho for the e-folding time (the time to grow by a factor e). On the dial

    dE/dt = k,

so a fixed k is a straight line in the (time, E) plane: flat at k = 0 (exponential growth), falling to the
wall E = 0 at k < 0 (finite-time blow-up), rising at k > 0 (growth that slows, a power law in time).
A turning dial lets k move with time: k(t) = k0 + k1 (t - t0), so E is a parabola.

Every fit is least squares on u = ln N.
"""
import csv
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")


# ----------------------------------------------------------------------------------------------------------
# Data
# ----------------------------------------------------------------------------------------------------------

def population(annual=False):
    """World population. Before 1960: the UN (2015) rounded estimates for 1750, 1800, 1850, 1900 and 1950.
    From 1960: the World Bank's yearly series SP.POP.TOTL. With annual=False the yearly series is thinned to
    every fifth year, so the last 65 years don't outweigh the two centuries before them."""
    ys, ns = [], []
    with open(os.path.join(DATA, "population.csv")) as f:
        for r in csv.DictReader(f):
            y = int(r["year"])
            if r["source"] == "UN2015":
                if annual:
                    continue
            elif not annual and y % 5:
                continue
            ys.append(y)
            ns.append(float(r["people"]))
    return np.array(ys, float), np.array(ns)


def chips(series):
    """Karl Rupp's microprocessor trend data (CC BY 4.0): 'transistors' (count per chip) or 'frequency'
    (clock, MHz). Several chips a year, some of them small: keep the record so far (the best chip yet) at
    every year that has data, so a plateau shows as the same value repeated."""
    best = {}
    with open(os.path.join(DATA, f"{series}.csv")) as f:
        for r in csv.DictReader(f):
            y = int(float(r["year"]))
            v = float(r["value"])
            best[y] = max(best.get(y, 0.0), v)
    ys = sorted(best)
    rec, out = 0.0, []
    for y in ys:
        rec = max(rec, best[y])
        out.append(rec)
    return np.array(ys, float), np.array(out)


# ----------------------------------------------------------------------------------------------------------
# Curve families, as u = ln N against t (t0 is a fixed reference year)
# ----------------------------------------------------------------------------------------------------------

def fixed_dial(p, t, t0):
    """The growth dial at one k: E(t) = E0 + k (t - t0), so N = N0 (1 + k rho0 (t - t0))^(1/k).
    p = (ln N0, ln rho0, k). Past the wall (1 + k rho0 tau <= 0) the curve does not exist: nan."""
    u0, lr, k = p
    r = math.exp(lr)
    tau = np.asarray(t, float) - t0
    if abs(k) < 1e-12:
        return u0 + r * tau
    base = 1 + k * r * tau
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(base > 0, u0 + np.log(np.where(base > 0, base, 1.0)) / k, np.nan)


def turning_E(p, tau):
    """E-folding time of the turning dial: E = E0 + k0 tau + k1 tau^2 / 2, so k(t) = dE/dt = k0 + k1 tau."""
    return math.exp(-p[1]) + p[2] * tau + 0.5 * p[3] * tau ** 2


def turning_dial(p, t, t0):
    """The dial with k turning in time, k(t) = k0 + k1 (t - t0). p = (ln N0, ln rho0, k0, k1).
    u(t) = u0 + integral of 1/E from t0 to t, in closed form. Where E reaches 0 between t0 and t the
    curve has hit its wall: nan."""
    u0, lr, k0, k1 = p
    E0 = math.exp(-lr)
    tau = np.atleast_1d(np.asarray(t, float) - t0)
    out = np.full(tau.shape, np.nan)
    a, b, c = 0.5 * k1, k0, E0  # E(tau) = a tau^2 + b tau + c
    for i, x in enumerate(tau):
        lo, hi = min(0.0, x), max(0.0, x)
        # E must stay positive on [lo, hi]
        cand = [lo, hi]
        if abs(a) > 1e-15:
            v = -b / (2 * a)
            if lo < v < hi:
                cand.append(v)
        if min(a * s * s + b * s + c for s in cand) <= 0:
            continue
        out[i] = u0 + _int_inv_quad(a, b, c, x)
    return out


def _int_inv_quad(a, b, c, x):
    """Integral from 0 to x of ds / (a s^2 + b s + c), where the quadratic stays positive between 0 and x."""
    if abs(a) < 1e-12 * max(1.0, abs(b), abs(c)):
        if abs(b) < 1e-15:
            return x / c
        return math.log((b * x + c) / c) / b
    D = 4 * a * c - b * b
    if D > 0:
        s = math.sqrt(D)
        return 2 / s * (math.atan((2 * a * x + b) / s) - math.atan(b / s))
    if D < 0:
        s = math.sqrt(-D)
        f = lambda y: math.log(abs((2 * a * y + b - s) / (2 * a * y + b + s)))
        return (f(x) - f(0.0)) / s
    return -2 / (2 * a * x + b) + 2 / b


def exponential(p, t, t0):
    """Moore's law as first stated: a constant doubling time. p = (ln N0, rho)."""
    return p[0] + p[1] * (np.asarray(t, float) - t0)


def slowing_exponential(p, t, t0):
    """Exponential growth whose rate drifts linearly in time (ln N quadratic in t), the usual way to say
    'Moore's law is slowing'. p = (ln N0, rho0, drift)."""
    tau = np.asarray(t, float) - t0
    return p[0] + p[1] * tau + p[2] * tau ** 2


def logistic(p, t, t0):
    """Verhulst's logistic: N = K / (1 + exp(-r (t - tm))). p = (ln K, ln r, tm)."""
    lK, lr, tm = p
    return lK - np.log1p(np.exp(-math.exp(lr) * (np.asarray(t, float) - tm)))


def kapitza(p, t, t0):
    """Kapitza's demographic model (1996): dN/dt = C / (tau^2 + (T - t)^2), so
    N = (C / tau) arccot((T - t) / tau): hyperbolic growth C / (T - t) long before T, levelling at
    pi C / tau long after. p = (ln C, ln tau, T)."""
    lC, ltau, T = p
    tau = math.exp(ltau)
    ac = math.pi / 2 - np.arctan((T - np.asarray(t, float)) / tau)
    return lC - ltau + np.log(ac)


MODELS = {
    "fixed dial": (fixed_dial, 3),
    "turning dial": (turning_dial, 4),
    "exponential": (exponential, 2),
    "slowing exponential": (slowing_exponential, 3),
    "logistic": (logistic, 3),
    "Kapitza": (kapitza, 3),
}


def starts(name, t, u, t0):
    """A few starting points for each family, read off the data."""
    i0 = int(np.argmin(abs(t - t0)))
    u0 = float(u[i0])
    slope = float(np.polyfit(t, u, 1)[0])
    lr = math.log(max(slope, 1e-4))
    lK = float(u.max()) + 0.5
    if name == "fixed dial":
        return [[u0, lr, k] for k in (-1.0, -0.3, 0.0, 0.3, 1.0)]
    if name == "turning dial":
        return [[u0, lr, k0, k1] for k0 in (-0.5, 0.0, 0.5) for k1 in (0.0, 0.02)]
    if name == "exponential":
        return [[u0, slope]]
    if name == "slowing exponential":
        return [[u0, slope, 0.0]]
    if name == "logistic":
        return [[lK + d, math.log(max(2 * slope, 1e-3)), float(t.max()) + s] for d in (0.0, 1.0, 3.0)
                for s in (-10.0, 10.0)]
    if name == "Kapitza":
        return [[math.log(2e11), math.log(40.0), 2010.0], [math.log(1e11), math.log(20.0), 1990.0]]
    raise KeyError(name)


def fit(name, t, u, t0):
    """Least squares on ln N. Returns (parameters, rms error in ln N)."""
    from scipy.optimize import least_squares  # imported here so the symbolic checks don't load scipy
    model, _ = MODELS[name]
    best = None
    for s in starts(name, t, u, t0):
        def res(p):
            r = model(p, t, t0) - u
            return np.where(np.isfinite(r), r, 10.0)
        try:
            sol = least_squares(res, s, method="lm", max_nfev=3000)
        except (ValueError, OverflowError, ZeroDivisionError):
            continue
        if best is None or sol.cost < best.cost:
            best = sol
    return best.x, math.sqrt(2 * best.cost / len(t))


def aic(rms, n, p):
    """Akaike's criterion for least squares with Gaussian errors: lower is better, 2 per extra number."""
    return n * math.log(rms ** 2) + 2 * p


def holdout(name, t, u, t0, cut):
    """Fit on t <= cut, then the rms error in ln N on every later point (inf if the curve has hit its
    wall before the end)."""
    tr = t <= cut
    p, rms_in = fit(name, t[tr], u[tr], t0)
    pred = MODELS[name][0](p, t[~tr], t0)
    if not np.all(np.isfinite(pred)):
        return p, rms_in, float("inf")
    return p, rms_in, float(np.sqrt(np.mean((pred - u[~tr]) ** 2)))


def local_dial(t, u, span):
    """The dial read off the data: rho over windows of `span` years, E = 1/rho, k = dE/dt between
    neighbouring windows. Returns (years, E, k_years, k)."""
    ts, es = [], []
    for i in range(len(t)):
        j = np.searchsorted(t, t[i] + span - 1e-9)
        if j >= len(t):
            break
        rho = (u[j] - u[i]) / (t[j] - t[i])
        ts.append(0.5 * (t[i] + t[j]))
        es.append(1 / rho if rho > 0 else np.nan)
    ts, es = np.array(ts), np.array(es)
    kt, kv = [], []
    for i in range(len(ts)):
        j = np.searchsorted(ts, ts[i] + span - 1e-9)
        if j >= len(ts):
            break
        kt.append(0.5 * (ts[i] + ts[j]))
        kv.append((es[j] - es[i]) / (ts[j] - ts[i]))
    return ts, es, np.array(kt), np.array(kv)


def leaves_curve(name, t, u, t0, fit_to, band):
    """Fit `name` on t <= fit_to and return the first later year where the data sit more than `band`
    (in ln N) off the curve, with the miss there. None if the data never leave."""
    tr = t <= fit_to
    p, _ = fit(name, t[tr], u[tr], t0)
    pred = MODELS[name][0](p, t, t0)
    for ti, ui, pi in zip(t, u, pred):
        if ti > fit_to and (not np.isfinite(pi) or abs(ui - pi) > band):
            return ti, (ui - pi) if np.isfinite(pi) else float("inf"), p
    return None, 0.0, p
