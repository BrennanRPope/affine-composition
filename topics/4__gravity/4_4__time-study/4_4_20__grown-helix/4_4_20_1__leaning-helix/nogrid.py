"""Side check for finding 14: the writer's hops on random cells (no grid), in 1+1 and 2+1.

Sprinkle cells at random (Poisson, the causal-set picture), join each cell to the cells it reaches with nothing in
between (links), and measure each link's speed |dx|/dt and, in 2+1, its direction in the plane and the turn between
one hop and the next along random walks. Seeded; runs in a few seconds. Output: nogrid_output.txt.
"""
import numpy as np

rng = np.random.default_rng(20261204)


def links(P):
    t = P[:, 0]
    dx = P[None, :, 1:] - P[:, None, 1:]
    dt = t[None, :] - t[:, None]
    C = (dt > 0) & (dt * dt > (dx * dx).sum(-1))
    Ci = C.astype(np.float64)
    between = (Ci @ Ci) > 0
    return C & ~between


def sprinkle(n, dim):
    return rng.random((n, dim))


def speeds(P, L):
    i, j = np.nonzero(L)
    d = P[j] - P[i]
    return np.sqrt((d[:, 1:] ** 2).sum(-1)) / d[:, 0], i, j, d


out = []
for n in (400, 1600):
    P = sprinkle(n, 2)
    v, *_ = speeds(P, links(P))
    out.append(f"1+1, {n} cells: {len(v)} links, all below light speed: {bool((v < 1).all())}, "
               f"median speed {np.median(v):.3f}, share above 0.9: {np.mean(v > 0.9):.2f}")

for n in (800, 2000):
    P = sprinkle(n, 3)
    L = links(P)
    v, i, j, d = speeds(P, L)
    ang = np.arctan2(d[:, 2], d[:, 1])
    hist, _ = np.histogram(ang, bins=8, range=(-np.pi, np.pi))
    # random walks along links: turn angle between consecutive hops
    nbr = [np.nonzero(L[a])[0] for a in range(n)]
    turns = []
    for _ in range(4000):
        a = rng.integers(n // 4)
        prev = None
        for _ in range(6):
            if len(nbr[a]) == 0:
                break
            b = rng.choice(nbr[a])
            h = P[b, 1:] - P[a, 1:]
            if prev is not None:
                c = np.dot(h, prev) / (np.linalg.norm(h) * np.linalg.norm(prev))
                turns.append(np.degrees(np.arccos(np.clip(c, -1, 1))))
            prev, a = h, b
    turns = np.array(turns)
    th, _ = np.histogram(turns, bins=6, range=(0, 180))
    out.append(f"2+1, {n} cells: {len(v)} links, all below light speed: {bool((v < 1).all())}, "
               f"median speed {np.median(v):.3f}, share above 0.9: {np.mean(v > 0.9):.2f}")
    out.append(f"  link directions in 8 equal sectors of the circle: {hist.tolist()}")
    out.append(f"  turns between hops ({len(turns)}), counts in 30-degree bins from 0 to 180: {th.tolist()}; "
               f"share that are near-reversals (>150 deg): {np.mean(turns > 150):.2f}")

text = "\n".join(out)
print(text)
open(__file__.replace(".py", "_output.txt"), "w").write(text + "\n")
