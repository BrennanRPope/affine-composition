"""4.4.29.33.3.1.1 rules: tangles (kept turns) that gain and lose threads as they move, sliding or rolling.

What the axioms give (C98, 3.3.3.2; C95, 3.3.3.1): a meeting leaves a thread, a thread carries no sync, and a trade
with an outsider breaks it. What they don't give in the clock net: the net here has no records, so nothing says which
links are threads at a given moment. That rule is HAND-ADDED (borrowed, not tuned):
- a thread is a link whose sync is switched off (coupling 0), the axioms' "no sync";
- GAIN: a tangle's core (the 4 cells round a face that a kept turn pierces, in an xy slice) meets the 4 links of that
  face's ring, and each becomes a thread;
- LOSS, sliding: a thread breaks as soon as no core touches it (the threads move with the core as one block);
- LOSS, rolling: like a wheel, a thread picked up at the leading side stays on while the core is still beside it and
  is dropped only behind, once no core is within one face of it (it lies outside the rings of the 3 x 3 faces round
  every core).
'none' switches threads off and must give back the wound-turn runs exactly."""
import math
import numpy as np
import importlib.util, os
_spec = importlib.util.spec_from_file_location('wound_runs', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'runs.py'))
wound = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(wound)   # the parent page's net (4.4.29.33.3.1)
def wrap(a): return (a + math.pi) % (2 * math.pi) - math.pi
def cores(th):
    """winding of every xy face (corners i,j / i+1,j / i+1,j+1 / i,j+1), per z slice: array (L, L, LZ) of -1, 0, 1."""
    a = np.roll(th, -1, 0); b = np.roll(a, -1, 1); c = np.roll(th, -1, 1)
    s = wrap(a - th) + wrap(b - a) + wrap(c - b) + wrap(th - c)
    return np.rint(s / (2 * math.pi)).astype(int)
def ring(face):
    """links on the ring of the marked faces. Returns (tx, ty): x-link (i,j)->(i+1,j), y-link (i,j)->(i,j+1)."""
    tx = face | np.roll(face, 1, 1)          # x-links at (i,j) and (i,j+1)
    ty = face | np.roll(face, 1, 0)          # y-links at (i,j) and (i+1,j)
    return tx, ty
def grow(face):
    g = face.copy()
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            g |= np.roll(np.roll(face, dx, 0), dy, 1)
    return g
def update(mode, th, tx, ty):
    """new thread masks from the old ones and the current cores."""
    if mode == 'none':
        return np.zeros_like(tx), np.zeros_like(ty)
    core = cores(th) != 0
    gx, gy = ring(core)
    if mode == 'slide':
        return gx, gy
    kx, ky = ring(grow(core))
    return gx | (tx & kx), gy | (ty & ky)
def force(th, tx, ty):
    f = np.zeros_like(th)
    for ax, t in ((0, tx), (1, ty), (2, None)):
        s = np.sin(np.roll(th, -1, ax) - th)
        if t is not None: s = np.where(t, 0.0, s)       # a thread carries no sync
        f += s - np.roll(s, 1, ax)
    return f
def energy(th, tx, ty):
    e = 0.0
    for ax, t in ((0, tx), (1, ty), (2, None)):
        c = 1 - np.cos(np.roll(th, -1, ax) - th)
        if t is not None: c = np.where(t, 0.0, c)
        e += c.sum()
    return e
