"""Tests written before the runs (TDD). Each checks one piece of the rules in threads.py on a small net."""
import math, sys
import numpy as np
from threads import cores, ring, grow, update, force, energy
from threads import wound
force_plain, pair_field, L, LZ = wound.force, wound.pair_field, wound.L, wound.LZ
ok = 0; N = 0
def t(name, cond):
    global ok, N
    N += 1; ok += bool(cond); print(f"{name}  {'PASS' if cond else 'FAIL'}")
th = np.repeat(pair_field(40.0, 56.0), 2, axis=2)            # two straight lines at x = 40 and 56, y = 48, 2 slices
w = cores(th)
t("R1 the pair field has exactly one +1 face and one -1 face per slice", all((w[:, :, z] == 1).sum() == 1 and (w[:, :, z] == -1).sum() == 1 for z in range(2)))
z = np.zeros_like(th, bool)
tx, ty = update('slide', th, z, z)
t("R2 sliding marks the 4 ring links of each core: 8 threads per slice", all(tx[:, :, k].sum() + ty[:, :, k].sum() == 8 for k in range(2)))
rx, ry = update('roll', th, tx, ty)
t("R3 rolling starting from the same threads keeps the same 8 (all still beside their core)", (rx == tx).all() and (ry == ty).all())
sh = np.roll(th, 1, 0)                                      # move both lines one cell along x
sx, sy = update('slide', sh, tx, ty); qx, qy = update('roll', sh, tx, ty)
t("R4 after one step along x, sliding holds 8 per slice again (it drops the old ring at once)", all(sx[:, :, k].sum() + sy[:, :, k].sum() == 8 for k in range(2)))
t("R5 rolling keeps the trailing links too: it holds the new ring plus the old one (14 per slice: 8 + 8 - 2 shared)", all(qx[:, :, k].sum() + qy[:, :, k].sum() == 14 for k in range(2)))
far = np.roll(th, 3, 0); fx, fy = update('roll', far, qx, qy)
t("R6 two more cells on, rolling keeps only the one old link that borders a face beside the core: 10 per slice", all(fx[:, :, k].sum() + fy[:, :, k].sum() == 10 for k in range(2)))
far = np.roll(th, 4, 0); fx, fy = update('roll', far, qx, qy)
t("R6b three more cells on, the whole old trail is dropped behind: 8 per slice", all(fx[:, :, k].sum() + fy[:, :, k].sum() == 8 for k in range(2)))
nx, ny = update('none', th, tx, ty)
rng = np.random.default_rng(1); tr = rng.uniform(-3, 3, (L, L, LZ))
t("R7 with no threads the force is exactly the wound-turn force", np.allclose(force(tr, nx[:, :, :1].repeat(LZ, 2) & False, ny[:, :, :1].repeat(LZ, 2) & False), force_plain(tr)))
mx = rng.random((L, L, LZ)) < 0.1; my = rng.random((L, L, LZ)) < 0.1
e0 = energy(tr, mx, my); h = 1e-6; p = (3, 5, 2); tp = tr.copy(); tp[p] += h
t("R8 the force is minus the slope of the cost with threads cut (energy and force agree)", abs(-(energy(tp, mx, my) - e0) / h - force(tr, mx, my)[p]) < 1e-4)
print(f"{ok} of {N} pass")
