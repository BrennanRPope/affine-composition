"""Round 2 runs for 6.2.8: charts that deform (about two minutes on one core). Writes runs2_results.json and
snapshots2.npz, which figures2.py draws and checks2.py tests.

Encounters (all 2D, periodic box [0, 2pi)^2, N = 128, nu = 5e-4, cores 0.15 to start, vortex 1 has spin 1):
  same-equal     spins 1, 1, apart 1         (merge; the pair of round 1)
  same-2to1      spins 1, 0.5, apart 1       (unequal merge)
  same-4to1      spins 1, 0.25, apart 1      (the weak one is stripped)
  same-far       spins 1, 1, apart 1.6       (no merge in the run: steady ovals)
  opposite-equal spins 1, -1, apart 1        (dipole: walks straight)
  opposite-2to1  spins 1, -0.5, apart 1      (curving pair)

Each frame records, for the per-vortex picture at each step of the deformation ladder, the error of the velocity
it gives; each vortex's measured oval (at two levels: 0.5 and 0.2 of its peak); and the oval its neighbour's flow
predicts (the steady Moore-Saffman/Kida patch in the neighbour's strain, in the frame that turns with the pair).
"""
import json
import numpy as np
from vpins import Box, TWO_PI, wrap, rel_error
from ovals import (ovals, oval_of_cell, cells, oval_model, round_model, mode_model, gradient_at, steady_oval, track,
                   axis_ratio, major_angle)

C0 = np.pi + np.pi * 1j
CASES = [("same-equal", 1.0, 1.0, 40.0), ("same-2to1", 0.5, 1.0, 40.0), ("same-4to1", 0.25, 1.0, 40.0),
         ("same-far", 1.0, 1.6, 40.0), ("opposite-equal", -1.0, 1.0, 12.0), ("opposite-2to1", -0.5, 1.0, 24.0)]
LADDER = [("round profile", [0]), ("ovals per ring", [0, 2]), ("+ shift (m=1)", [0, 1, 2]),
          ("+ triangle (m=3)", [0, 1, 2, 3]), ("+ square/pinch (m=4)", [0, 1, 2, 3, 4]), ("up to m=8", list(range(9)))]


def ovals_at(box, w, level):
    out = []
    for sign in (+1, -1):
        out += [oval_of_cell(box, s, c, sign, level) for s, c in cells(box, w, sign)]
    return out


def ring_angles(box, w, o, rmax, nr=10):
    """Angle and size of the m = 2 (oval) part of one chart, ring by ring out to rmax (half the distance to its
    neighbour): how the oval twists with radius. Size is the m = 2 amplitude over the ring's mean."""
    d = wrap(box.X + 1j * box.Y - o["c"])
    r, th = np.abs(d), np.angle(d)
    a = np.where(np.sign(o["G"]) * w > 0, np.abs(w), 0.0)
    out = []
    for k in range(nr):
        sel = (r >= k * rmax / nr) & (r < (k + 1) * rmax / nr) & (a > 0)
        if sel.sum() < 8:
            out.append([None, None])
            continue
        c0 = a[sel].mean()
        c2 = (a[sel] * np.exp(2j * th[sel])).mean()
        out.append([float(np.angle(c2) / 2 % np.pi), float(2 * abs(c2) / c0) if c0 > 0 else None])
    return out


def run_case(name, g2, sep, T, every=50, dt=0.02, ladder_every=2):
    box = Box(128, 5e-4)
    w0 = box.blobs([C0 - sep / 2, C0 + sep / 2], [1.0, g2], 0.15)
    times, snaps = box.run(w0, T, dt, every)
    frames, prev = [], None
    for i, (t, w) in enumerate(zip(times, snaps)):
        ov = ovals(box, w)
        f = dict(t=float(t), n=len(ov), round=float(rel_error(box, w, round_model(box, ov))),
                 oval=float(rel_error(box, w, oval_model(box, ov))))
        if i % ladder_every == 0:
            f["ladder"] = []
            for _, modes in LADDER:
                m, p = mode_model(box, w, modes, ring=1)
                f["ladder"].append([float(rel_error(box, w, m)), float(p)])
        if len(ov) == 2:
            ov = track(prev, ov) if prev is not None else sorted(ov, key=lambda o: o["c"].real)
            prev = ov
            inner = track(ov, ovals_at(box, w, 0.5)) if len(ovals_at(box, w, 0.5)) == 2 else None
            dz = wrap(ov[1]["c"] - ov[0]["c"])
            d = abs(dz)
            line = float(np.angle(dz) % np.pi)
            Om = (ov[0]["G"] + ov[1]["G"]) / (2 * np.pi * d ** 2)      # the pair turns at this rate
            vs = []
            for j in (0, 1):
                o, other = ov[j], ov[1 - j]
                s_other = np.sqrt(2 * np.sqrt(np.linalg.det(other["Sigma"])))
                L = gradient_at(o["c"], [(o["c"] + wrap(other["c"] - o["c"]), other["G"], s_other)])
                area = np.sqrt(np.linalg.det(o["Sigma"]))
                pred = steady_oval(o["G"], area, L, Om)
                vs.append(dict(c=[o["c"].real - C0.real, o["c"].imag - C0.imag], G=float(o["G"]),
                               Sigma=o["Sigma"].tolist(),
                               lam=axis_ratio(o["Sigma"]), ang=(major_angle(o["Sigma"]) - line) % np.pi,
                               lam_in=axis_ratio(inner[j]["Sigma"]) if inner else None,
                               pred=None if pred is None else [pred[0], (pred[1] - line) % np.pi],
                               e=float(np.hypot(L[0, 0], (L[0, 1] + L[1, 0]) / 2)),
                               w=float(abs(o["G"]) / (2 * np.pi * area)),   # vorticity of the patch with this spread
                               rings=ring_angles(box, w, o, 0.5 * d) if i % 2 == 0 else None))
            f.update(d=float(d), line=line, Omega=float(Om), v=vs)
        elif len(ov) == 1:
            o = ov[0]
            f.update(v=[dict(c=[o["c"].real - C0.real, o["c"].imag - C0.imag], G=float(o["G"]),
                             Sigma=o["Sigma"].tolist(), lam=axis_ratio(o["Sigma"]))])
        frames.append(f)
    keep = [i for i in range(len(times)) if i % max(1, len(times) // 8) == 0][:8]
    return frames, times[keep], snaps[keep]


if __name__ == "__main__":
    import time
    res, npz = {}, {}
    for name, g2, sep, T in CASES:
        t0 = time.time()
        frames, t, s = run_case(name, g2, sep, T)
        res[name] = dict(g2=g2, sep=sep, T=T, frames=frames)
        npz[name + "_t"] = t
        npz[name + "_w"] = s.astype(np.float16)
        print(name, len(frames), "frames", f"{time.time() - t0:.0f} s")
    res["ladder_names"] = [n for n, _ in LADDER]
    with open("runs2_results.json", "w") as f:
        json.dump(res, f, indent=0, default=float)
    np.savez_compressed("snapshots2.npz", **npz)
