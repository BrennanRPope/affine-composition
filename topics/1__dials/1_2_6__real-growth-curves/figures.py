"""Pictures for 1.2.6, real growth curves on the growth dial. Run: python3 figures.py (writes figures/)."""
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from realgrowth import (population, chips, fit, holdout, local_dial, MODELS, turning_E, fixed_dial,
                        turning_dial, kapitza, exponential, logistic)

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
C = {"data": "#222222", "fixed": "#1f6fb4", "turn": "#d1495b", "kap": "#2a9d8f", "log": "#8a6db1",
     "exp": "#e09f3e", "slow": "#7a7a7a"}


def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, name), dpi=140)
    plt.close(fig)


def kapitza_E(p, t):
    lC, ltau, T = p
    tau = math.exp(ltau)
    x = (T - t) / tau
    return tau * (1 + x ** 2) * (math.pi / 2 - np.arctan(x))


def kapitza_k(p, t):
    _, ltau, T = p
    x = (T - t) / math.exp(ltau)
    return 1 - 2 * x * (math.pi / 2 - np.arctan(x))


# ------------------------------------------------------------------------------- Figure 1: reading k
def fig1():
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    t = np.linspace(0, 10, 200)
    a = ax[0]
    for k, lab, col in [(0.5, "k = 1/2: slowing (a parabola in time)", C["fixed"]),
                        (0.0, "k = 0: exponential (Moore's law)", C["exp"]),
                        (-0.4, "k < 0: blow-up (doomsday)", C["turn"])]:
        E = 4 + k * t
        m = E > 0
        a.plot(t[m], E[m], color=col, lw=2.2, label=lab)
    a.plot([10], [0], "o", color=C["turn"])
    a.annotate("the wall: E = 0,\nsize infinite", (10, 0), (6.6, 1.0), arrowprops=dict(arrowstyle="->"))
    E = 4 - 0.6 * t + 0.09 * t ** 2
    a.plot(t, E, color=C["kap"], lw=2.2, ls="--", label="k turning: the slope itself changes")
    a.set_ylim(0, 10)
    a.set_xlabel("time")
    a.set_ylabel("e-folding time E = 1 / (growth per head)")
    a.set_title("A. On the dial, E is a line and k is its slope")
    a.legend(fontsize=8, loc="upper left")
    b = ax[1]
    for k, col in [(0.5, C["fixed"]), (0.0, C["exp"]), (-0.4, C["turn"])]:
        N = np.exp(t / 4) if k == 0 else np.where(1 + k * t / 4 > 0, np.abs(1 + k * t / 4) ** (1 / k), np.nan)
        b.plot(t, N, color=col, lw=2.2)
    E = 4 - 0.6 * t + 0.09 * t ** 2
    u = np.concatenate([[0], np.cumsum(0.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(t))])
    b.plot(t, np.exp(u), color=C["kap"], lw=2.2, ls="--")
    b.set_yscale("log")
    b.set_ylim(0.8, 60)
    b.set_xlabel("time")
    b.set_ylabel("size N (log scale)")
    b.set_title("B. The same four curves as size")
    save(fig, "1-reading-k-off-a-curve.png")


# ------------------------------------------------------------------------------- Figure 2: population
def fig2():
    t, N = population()
    u = np.log(N)
    ta, Na = population(annual=True)
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.plot(ta, Na / 1e9, ".", color=C["data"], ms=3, label="World Bank, yearly")
    ax.plot(t[t < 1960], N[t < 1960] / 1e9, "o", color=C["data"], label="UN rounded estimates")
    tt = np.linspace(1750, 2060, 600)
    early = t <= 1960
    p, _ = fit("fixed dial", t[early], u[early], 1960.0)
    wall = 1960 - math.exp(-p[1]) / p[2]
    ax.plot(tt, np.exp(fixed_dial(p, tt, 1960.0)) / 1e9, color=C["fixed"], lw=2,
            label=f"one fixed k fitted to 1750-1960: k = {p[2]:.2f}, wall {wall:.0f}")
    for name, col, ls in [("turning dial", C["turn"], "-"), ("Kapitza", C["kap"], "--")]:
        q, _ = fit(name, t, u, 1960.0)
        ax.plot(tt, np.exp(MODELS[name][0](q, tt, 1960.0)) / 1e9, color=col, lw=1.8, ls=ls,
                label=f"{name}, fitted to the whole record")
    ax.axvline(1965, color="#bbbbbb", lw=0.8)
    ax.text(1967, 14.5, "data leave the fixed-k curve\n(5% off by 1965)", fontsize=8)
    ax.set_ylim(0, 16)
    ax.set_xlim(1750, 2060)
    ax.set_ylabel("world population (billions)")
    ax.set_title("World population: on the blow-up side for two centuries, then off it")
    ax.legend(fontsize=8, loc="upper left")
    save(fig, "2-population-leaves-its-curve.png")


# ------------------------------------------------------------------------------- Figure 3: E plane
def fig3():
    t, N = population()
    u = np.log(N)
    ta, Na = population(annual=True)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.6))
    a = ax[0]
    early = t[t <= 1960]
    eu = u[t <= 1960]
    mids = 0.5 * (early[1:] + early[:-1])
    Es = np.diff(early) / np.diff(eu)
    ts, es, kt, kv = local_dial(ta, np.log(Na), 10)
    a.plot(mids, Es, "o", color=C["data"], label="from the UN points (50-year steps)")
    a.plot(ts, es, ".", color=C["data"], ms=4, label="from the World Bank (10-year windows)")
    tt = np.linspace(1750, 2030, 400)
    p, _ = fit("fixed dial", t[t <= 1960], u[t <= 1960], 1960.0)
    a.plot(tt, math.exp(-p[1]) + p[2] * (tt - 1960), color=C["fixed"], lw=2, label=f"fixed k = {p[2]:.2f} (1750-1960)")
    q, _ = fit("turning dial", t, u, 1960.0)
    a.plot(tt, turning_E(q, tt - 1960), color=C["turn"], lw=1.8, label="turning dial (k linear in time)")
    r, _ = fit("Kapitza", t, u, 1960.0)
    a.plot(tt, kapitza_E(r, tt), color=C["kap"], lw=1.8, ls="--", label="Kapitza 1996")
    a.set_ylim(0, 260)
    a.set_xlabel("year")
    a.set_ylabel("e-folding time E (years)")
    a.set_title("A. Population in the e-folding plane")
    a.legend(fontsize=8)
    b = ax[1]
    kmid = 0.5 * (mids[1:] + mids[:-1])
    b.plot(kmid, np.diff(Es) / np.diff(mids), "o", color=C["data"], label="read off the UN points")
    b.plot(kt, kv, ".", color=C["data"], ms=4, label="read off the World Bank series")
    b.plot(tt, q[2] + q[3] * (tt - 1960), color=C["turn"], lw=1.8, label="turning dial")
    b.plot(tt, kapitza_k(r, tt), color=C["kap"], lw=1.8, ls="--", label="Kapitza: k = 1 - 2x arccot x")
    b.axhline(0, color="#999999", lw=0.8)
    b.axhline(-1, color=C["fixed"], lw=0.8, ls=":")
    b.text(1755, -0.85, "von Foerster's k = -1", fontsize=8, color=C["fixed"])
    i = int(np.nanargmin(es))
    b.axvline(ts[i], color="#bbbbbb", lw=0.8)
    b.text(ts[i] - 60, 2.5, f"data: k crosses 0\nnear {ts[i]:.0f}", fontsize=8)
    b.set_ylim(-3, 3.5)
    b.set_xlabel("year")
    b.set_ylabel("dial k = dE/dt")
    b.set_title("B. The dial read off the data")
    b.legend(fontsize=8, loc="lower right")
    save(fig, "3-population-e-folding-plane.png")


# ------------------------------------------------------------------------------- Figure 4: hold-out
def fig4():
    t, N = population()
    u = np.log(N)
    names = [("fixed dial", C["fixed"]), ("turning dial", C["turn"]), ("logistic", C["log"]), ("Kapitza", C["kap"])]
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.2))
    tt = np.linspace(1950, 2025, 300)
    for a, cut in zip(ax[:2], (1980, 2000)):
        a.plot(t[t >= 1950], N[t >= 1950] / 1e9, "o", color=C["data"], ms=4)
        for name, col in names:
            p, _ = fit(name, t[t <= cut], u[t <= cut], 1960.0)
            a.plot(tt, np.exp(MODELS[name][0](p, tt, 1960.0)) / 1e9, color=col, lw=1.8, label=name)
        a.axvspan(cut, 2025, color="#f2f2f2")
        a.set_ylim(2, 16)
        a.set_title(f"{'AB'[cut == 2000]}. Fitted up to {cut}, then guessing")
        a.set_ylabel("billions")
    ax[0].legend(fontsize=8, loc="upper left")
    c = ax[2]
    cuts = [1970, 1980, 1990, 2000, 2005]
    w = 0.2
    for j, (name, col) in enumerate(names):
        errs = [holdout(name, t, u, 1960.0, cut)[2] for cut in cuts]
        xs = np.arange(len(cuts)) + (j - 1.5) * w
        c.bar(xs, [min(e, 1.0) * 100 for e in errs], w, color=col, label=name)
        for x, e in zip(xs, errs):
            if not math.isfinite(e):
                c.text(x, 101, "wall", rotation=90, fontsize=7, ha="center", va="bottom")
    c.set_xticks(range(len(cuts)))
    c.set_xticklabels([f"to {cut}" for cut in cuts])
    c.set_ylim(0, 125)
    c.set_ylabel("error on the later years (% in ln N, capped at 100)")
    c.set_title("C. Hold-out error, every cut")
    save(fig, "4-population-held-out.png")


# ------------------------------------------------------------------------------- Figure 5: chips
def fig5():
    fig, ax = plt.subplots(2, 2, figsize=(11, 7.5))
    for row, (series, label) in enumerate([("transistors", "transistors per chip"), ("frequency", "clock speed (MHz)")]):
        t, N = chips(series)
        u = np.log(N)
        a = ax[row][0]
        a.plot(t, N, "o", color=C["data"], ms=3.5, label="best chip so far (Rupp)")
        tt = np.linspace(1971, 2025, 300)
        p, _ = fit("exponential", t[t <= 2003], u[t <= 2003], 1995.0)
        a.plot(tt, np.exp(exponential(p, tt, 1995.0)), color=C["exp"], lw=2,
               label=f"k = 0 fitted to 1971-2003: doubling every {math.log(2) / p[1]:.1f} years")
        for name, col, ls in [("turning dial", C["turn"], "-"), ("logistic", C["log"], "--")]:
            q, _ = fit(name, t, u, 1995.0)
            a.plot(tt, np.exp(MODELS[name][0](q, tt, 1995.0)), color=col, lw=1.6, ls=ls, label=f"{name}, whole record")
        a.set_yscale("log")
        a.set_ylabel(label)
        a.axvline(2003, color="#bbbbbb", lw=0.8)
        a.legend(fontsize=7.5, loc="upper left")
        a.set_title(f"{'AC'[row]}. {label[0].upper() + label[1:]}")
        b = ax[row][1]
        ts, es, kt, kv = local_dial(t, u, 6)
        b.plot(ts, es, "o", color=C["data"], ms=4, label="read off the data (6-year windows)")
        q, _ = fit("turning dial", t, u, 1995.0)
        b.plot(tt, turning_E(q, tt - 1995), color=C["turn"], lw=1.6, label="turning dial")
        b.axhline(1 / p[1], color=C["exp"], lw=2, label="k = 0")
        b.set_ylim(0, 25 if row else 8)
        b.set_ylabel("e-folding time E (years)")
        b.set_title(f"{'BD'[row]}. The same in the e-folding plane")
        b.legend(fontsize=7.5, loc="upper left")
    ax[1][0].set_xlabel("year")
    ax[1][1].set_xlabel("year")
    save(fig, "5-moores-law-and-clock-speed.png")


# ------------------------------------------------------------------------------- Figure 6: ceiling
def fig6():
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4))
    t = np.linspace(0, 60, 600)
    a, b = ax
    cases = [("fixed k = 1/2 (bounded k)", lambda s: 2 + 0.5 * s, C["fixed"]),
             ("fixed k = 2 (bounded k)", lambda s: 2 + 2.0 * s, C["exp"]),
             ("k = 0.27 t, turning without end", lambda s: 2 + 0.137 * s ** 2, C["turn"]),
             ("logistic, K = 20", None, C["log"])]
    for lab, Ef, col in cases:
        if Ef is None:
            r = 0.5
            N = 20 / (1 + 19 * np.exp(-r * t))
            E = 1 / (r * (1 - N / 20))
        else:
            E = Ef(t)
            N = np.exp(np.concatenate([[0], np.cumsum(0.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(t))]))
        a.plot(t, E, color=col, lw=2, label=lab)
        b.plot(t, N, color=col, lw=2, label=lab)
    a.set_ylim(0, 60)
    a.set_xlabel("time")
    a.set_ylabel("e-folding time E")
    a.set_title("A. E at most a line (k bounded): no ceiling")
    b.set_ylim(0, 25)
    b.set_xlabel("time")
    b.set_ylabel("size N")
    b.set_title("B. Size: only an unbounded k levels off")
    b.legend(fontsize=8, loc="lower right")
    save(fig, "6-a-ceiling-needs-k-without-end.png")


if __name__ == "__main__":
    for f in (fig1, fig2, fig3, fig4, fig5, fig6):
        f()
    print("figures written to", OUT)
