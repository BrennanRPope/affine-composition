"""The Navier-Stokes runs behind 6.2.8 (about a minute on one core). Writes runs_results.json and snapshots.npz,
which figures.py draws and checks.py tests (group E reads them; the other groups rerun small cases).

Runs (all 2D, periodic box [0, 2pi)^2, N = 128):
  pair   two same-spin Lamb-Oseen vortices, separation 1, cores 0.15, nu = 5e-4 (Re = G/nu = 2000): merger
  dipole two opposite-spin vortices, same sizes: the pin-less pair
  crowd  the six-vortex crowd of 6.2.7, scaled 2.5x, circulations 2x, cores 0.15, nu = 1e-3
  shear  a double shear layer rolling up: charts being born
"""
import json
import numpy as np
from vpins import (Box, TWO_PI, all_pins, find_pins, pin_model, rel_error, wrap, chart_count, morse_counts)

C0 = np.pi + np.pi * 1j
CROWD = np.array([0.30 + 0.12j, -0.26 + 0.22j, 0.06 - 0.33j, -0.18 - 0.14j, 0.38 - 0.24j, -0.05 + 0.40j])
CROWD_SPINS = np.array([1.0, 1.0, -1.0, 1.0, -0.7, 0.8])


def cz(z):
    return [float(np.real(z)), float(np.imag(z))]


def moments(box, w, ref):
    """Centre of vorticity and angular impulse I = sum w |x - centre|^2 dA (positive part only, unwrapped)."""
    a = np.where(w > 0, w, 0.0)
    dA = (TWO_PI / box.n) ** 2
    dz = wrap(box.X + 1j * box.Y - ref)
    G = a.sum() * dA
    cen = ref + (a * dz).sum() * dA / G
    I = (a * np.abs(wrap(box.X + 1j * box.Y - cen)) ** 2).sum() * dA
    return cen, G, I


def frames(box, w0, T, dt, every, record):
    times, snaps = box.run(w0, T, dt, every)
    return [record(t, w) for t, w in zip(times, snaps)], times, snaps


def run_pair():
    box = Box(128, 5e-4)
    w0 = box.blobs([C0 - 0.5, C0 + 0.5], [1.0, 1.0], 0.15)

    def rec(t, w):
        P = find_pins(box, w, +1)
        cen, G, I = moments(box, w, C0)
        return dict(t=float(t), pins=[cz(p[0] - C0) for p in P], G=[p[1] for p in P], s=[p[2] for p in P],
                    err=float(rel_error(box, w, pin_model(box, P))), centre=cz(cen - C0), Gtot=float(G),
                    I=float(I), charts=chart_count(w, 0.5)[0])
    out, times, snaps = frames(box, w0, 40.0, 0.02, 25, rec)
    keep = [0, 20, 40, 48, 56, 64, 80]
    return out, times[keep], snaps[keep]


def run_dipole():
    box = Box(128, 5e-4)
    w0 = box.blobs([C0 - 0.5, C0 + 0.5], [1.0, -1.0], 0.15)

    def rec(t, w):
        P = all_pins(box, w)
        return dict(t=float(t), pins=[cz(wrap(p[0] - C0)) for p in P], G=[p[1] for p in P], s=[p[2] for p in P])
    out, times, snaps = frames(box, w0, 20.0, 0.02, 25, rec)
    return out, times[[0, 20, 40]], snaps[[0, 20, 40]]


def run_crowd():
    box = Box(128, 1e-3)
    w0 = box.blobs(C0 + 2.5 * CROWD, 2.0 * CROWD_SPINS, 0.15)

    def rec(t, w):
        P = all_pins(box, w, 0.15)
        pos, neg = chart_count(w, 1.0)
        mx, mn, sad = morse_counts(w)
        return dict(t=float(t), pins=[cz(p[0] - C0) for p in P], G=[p[1] for p in P], s=[p[2] for p in P],
                    err=float(rel_error(box, w, pin_model(box, P))), charts=[pos, neg], morse=[mx, mn, sad])
    out, times, snaps = frames(box, w0, 30.0, 0.01, 25, rec)
    keep = [0, 4, 8, 16, 24, 40, 60, 120]
    return out, times[keep], snaps[keep]


def run_shear():
    box = Box(128, 5e-4)
    y = box.Y
    d = np.pi / 15
    u = np.where(y <= np.pi, np.tanh((y - np.pi / 2) / d), np.tanh((3 * np.pi / 2 - y) / d))
    v = 0.05 * np.sin(2 * box.X)
    uh, vh = np.fft.rfft2(u), np.fft.rfft2(v)
    w0 = np.fft.irfft2(1j * box.KX * vh - 1j * box.KY * uh, s=(box.n, box.n))

    def rec(t, w):
        pos, neg = chart_count(w, 1.0)
        return dict(t=float(t), charts=[pos, neg], peak=float(np.abs(w).max()))
    out, times, snaps = frames(box, w0, 8.0, 0.01, 25, rec)
    return out, times[[0, 12, 20, 32]], snaps[[0, 12, 20, 32]]


if __name__ == "__main__":
    res, npz = {}, {}
    for name, fn in (("pair", run_pair), ("dipole", run_dipole), ("crowd", run_crowd), ("shear", run_shear)):
        out, t, s = fn()
        res[name] = out
        npz[name + "_t"] = t
        npz[name + "_w"] = s.astype(np.float16)
        print(name, "done", len(out), "frames")
    with open("runs_results.json", "w") as f:
        json.dump(res, f, indent=0, default=float)
    np.savez_compressed("snapshots.npz", **npz)
