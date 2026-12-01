# Small tools for causal sets and their down-sets (4.4.24). Pure Python, no libraries.
# A causal set on elements 0..n-1 is a strict order given as a set of pairs (i, j) meaning i < j ("i is in j's past").
# Every tool here is known math (Birkhoff 1937; Rideout and Sorkin 1999; Mattern 1989); the names follow the literature.
from itertools import permutations, combinations
from fractions import Fraction as F
from math import comb

def closure(n, rel):
    """Transitive closure of a set of pairs on 0..n-1."""
    below = [set() for _ in range(n)]
    for i, j in rel: below[j].add(i)
    changed = True
    while changed:
        changed = False
        for j in range(n):
            new = set(below[j])
            for i in below[j]: new |= below[i]
            if new != below[j]: below[j] = new; changed = True
    return {(i, j) for j in range(n) for i in below[j]}

def past(n, rel, x):
    return frozenset(i for (i, j) in rel if j == x)

def is_downset(rel, S):
    """A down-set (order ideal; Rideout-Sorkin's 'partial stem'): contains the past of each of its members."""
    return all(i in S for (i, j) in rel if j in S)

def downsets(n, rel):
    """All down-sets: the 'partial power set' the order keeps."""
    out = []
    for mask in range(1 << n):
        S = frozenset(i for i in range(n) if mask >> i & 1)
        if is_downset(rel, S): out.append(S)
    return out

def maximal(rel, S):
    return frozenset(x for x in S if not any(i == x and j in S for (i, j) in rel))

def downset_closure(rel, S):
    """Smallest down-set containing S: everything S needs to have been written first."""
    S = set(S)
    for (i, j) in rel:
        if j in S: S.add(i)
    return frozenset(S)

def linear_extensions(n, rel):
    """Birth orders (natural labelings): every order of writing the log that respects the causal order."""
    out = []
    def go(done, seq):
        if len(seq) == n: out.append(tuple(seq)); return
        for x in range(n):
            if x not in done and all(i in done for (i, j) in rel if j == x):
                done.add(x); seq.append(x); go(done, seq); seq.pop(); done.discard(x)
    go(set(), []); return out

def wavefronts(n, rel):
    """Layers by longest chain from below: elements in one layer are unrelated and can be written at once."""
    h = {}
    for x in linear_extensions_one(n, rel):
        h[x] = 1 + max((h[i] for (i, j) in rel if j == x), default=-1)
    L = {}
    for x, v in h.items(): L.setdefault(v, []).append(x)
    return [sorted(L[v]) for v in sorted(L)]

def linear_extensions_one(n, rel):
    done, seq = set(), []
    while len(seq) < n:
        for x in range(n):
            if x not in done and all(i in done for (i, j) in rel if j == x):
                done.add(x); seq.append(x); break
    return seq

def weighted_count(n, rel, t):
    """Sum over down-sets of the product of the weights t[x] of their members."""
    tot = 0
    for S in downsets(n, rel):
        w = 1
        for x in S: w *= t[x]
        tot += w
    return tot

# ---- series-parallel orders, each summarised by the affine map y = m x + b (m = whole weight, b = proper down-sets)
def sp_point(t):           return {"n": 1, "rel": set(), "t": [t]}
def sp_par(A, B):
    s = A["n"]; return {"n": s + B["n"], "rel": A["rel"] | {(i + s, j + s) for i, j in B["rel"]}, "t": A["t"] + B["t"]}
def sp_ser(A, B):          # A entirely below B (ordinal sum)
    s = A["n"]
    rel = A["rel"] | {(i + s, j + s) for i, j in B["rel"]} | {(i, j + s) for i in range(s) for j in range(B["n"])}
    return {"n": s + B["n"], "rel": rel, "t": A["t"] + B["t"]}
def aff(P):
    """P as the map y = m x + b, m = product of all its weights, b = (its weighted down-set count) - m."""
    Z = weighted_count(P["n"], P["rel"], P["t"]); m = 1
    for x in P["t"]: m *= x
    return (m, Z - m)
def comp(f, g):            # do g, then f
    return (f[0] * g[0], f[0] * g[1] + f[1])

def has_N(n, rel):
    """An induced N: a<c, b<c, b<d with a, d unrelated, a, b unrelated, c, d unrelated. N-free = series-parallel."""
    R = rel; un = lambda x, y: (x, y) not in R and (y, x) not in R
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(n):
                    if len({a, b, c, d}) < 4: continue
                    if (a, c) in R and (b, c) in R and (b, d) in R and un(a, d) and un(a, b) and un(c, d):
                        return True
    return False

def canon(n, rel):
    """Canonical form up to relabelling (smallest relation bit string over all permutations)."""
    best = None
    for p in permutations(range(n)):
        s = tuple(sorted((p[i], p[j]) for i, j in rel))
        if best is None or s < best: best = s
    return best

# ---- Rideout-Sorkin classical sequential growth, eq. (12)/(17): a new element's past is a partial stem
def rs_lambda(t, w, m):
    """lambda(w, m) = sum_{k=m}^{w} C(w-m, w-k) t_k  (Rideout and Sorkin 1999, eq. (17))."""
    return sum(comb(w - m, w - k) * t[k] for k in range(m, w + 1))
def rs_alpha(t, n, S, rel):
    """Probability that the new element (n-th birth) has past exactly the partial stem S (eq. (12))."""
    return F(rs_lambda(t, len(S), len(maximal(rel, S)))) / F(rs_lambda(t, n, 0))
