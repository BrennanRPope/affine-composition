"""Colour rule-it-out test (4.4.29.11.1).

Question: which ways of turning three colour slots let neutral (colour-free) combinations of n quarks and m
antiquarks form, and does any of them make a neutral combination with fractional charge?
Quark charges come in thirds (the 15 states, 4.4.29.7): every quark's charge is 2/3 mod 1, so n quarks and m
antiquarks carry integer charge only when n = m mod 3.  Observation: no free particle with fractional charge has
ever been seen.  So a candidate that makes a neutral state with n != m mod 3 is ruled out.

Neutral states = vectors in 3^{(x)n} (x) 3bar^{(x)m} left alone by every turn of the candidate.
Continuous turns are tested by their generators (killed by every generator), discrete ones by their elements.
"""
import itertools, json
import numpy as np

w = np.exp(2j*np.pi/3)
I3 = np.eye(3)

def gell_mann():
    L = []
    for i, j in [(0,1),(0,2),(1,2)]:
        a = np.zeros((3,3),complex); a[i,j]=a[j,i]=1; L.append(a)
        b = np.zeros((3,3),complex); b[i,j]=-1j; b[j,i]=1j; L.append(b)
    L.append(np.diag([1,-1,0]).astype(complex))
    L.append(np.diag([1,1,-2]).astype(complex)/np.sqrt(3))
    return L

def perm(p):
    P = np.zeros((3,3),complex)
    for i,j in enumerate(p): P[j,i]=1
    return P

# swaps of the three places, kept inside SU(3) (an odd swap gets an overall minus sign, det 1)
swaps = [perm((1,0,2)) * -1, perm((1,2,0))]
real_swaps = [perm((1,0,2)), perm((1,2,0))]

CANDIDATES = {
 "frame rulers (SO(3))": dict(gens=[1j*np.array(m,complex) for m in (
      [[0,0,0],[0,0,-1],[0,1,0]], [[0,0,1],[0,0,0],[-1,0,0]], [[0,-1,0],[1,0,0],[0,0,0]])], elems=[]),
 "two slots + a spare (SU(2) on 2, 1 left alone)": dict(gens=[np.pad(s,((0,1),(0,1))) for s in (
      np.array([[0,1],[1,0]],complex), np.array([[0,-1j],[1j,0]]), np.array([[1,0],[0,-1]],complex))], elems=[]),
 "three places, real values (swaps only)": dict(gens=[], elems=real_swaps),
 "three places, own phase each (U(1)^3 + swaps)": dict(gens=[np.diag(d).astype(complex) for d in I3], elems=real_swaps),
 "three places, phases with fixed product (torus of SU(3) + swaps)": dict(gens=gell_mann()[6:], elems=swaps),
 "smooth turns of three complex slots (SU(3))": dict(gens=gell_mann(), elems=[]),
}

def on_tensor(X, n, m, lie):
    """Action of X (3x3; generators Hermitian, g = exp(iX)) on 3^n (x) 3bar^m; generator (sum rule) if lie, element (product) otherwise."""
    Xb = -X.conj() if lie else X.conj()
    facs = [X]*n + [Xb]*m
    if lie:
        dim = 3**(n+m); out = np.zeros((dim,dim),complex)
        for k in range(n+m):
            mats = [I3]*(n+m); mats[k] = facs[k]
            M = mats[0]
            for A in mats[1:]: M = np.kron(M, A)
            out += M
        return out
    M = facs[0]
    for A in facs[1:]: M = np.kron(M, A)
    return M

def neutral_count(c, n, m):
    dim = 3**(n+m)
    rows = [on_tensor(X,n,m,True) for X in c["gens"]] + [on_tensor(g,n,m,False)-np.eye(dim) for g in c["elems"]]
    if not rows: return dim
    A = np.vstack(rows)
    s = np.linalg.svd(A, compute_uv=False)
    return int(dim - np.sum(s > 1e-9))

combos = [(n,m) for t in range(1,5) for n in range(t,-1,-1) for m in [t-n] if n >= m]
results = {}
lines = []
for name, c in CANDIDATES.items():
    row = {}
    bad = []
    for n,m in combos:
        k = neutral_count(c,n,m)
        row[f"{n}q{m}qbar"] = k
        if k and (n-m) % 3: bad.append(f"{n} quarks + {m} antiquarks")
    meson, baryon = row["1q1qbar"] > 0, row["3q0qbar"] > 0
    verdict = "ruled out" if bad else ("ruled out within our particle list (no neutral 3-quark state)" if not baryon else "passes")
    results[name] = dict(counts=row, fractional_neutral=bad, meson=meson, baryon=baryon, verdict=verdict)
    lines.append(f"{name}: {verdict}")
    lines.append("   neutral states: " + ", ".join(f"{k}={v}" for k,v in row.items()))
    if bad: lines.append("   neutral with fractional charge: " + "; ".join(bad))

# Number of colours N for SU(N): neutral iff n = m mod N; integer charge needs (n = m mod N) => (n = m mod 3)
Ns = {N: all(((n-m) % N) or ((n-m) % 3 == 0) for n in range(0,13) for m in range(0,13)) for N in range(2,10)}
lines.append("SU(N) colours that keep every neutral state integer-charged: N = " + ", ".join(str(N) for N,ok in Ns.items() if ok))

R_ = results
def v(name): return R_[name]["verdict"]
checks = [
 ("C1 the frame's three rulers make a neutral pair of two quarks (fractional charge): ruled out",
  "2 quarks + 0 antiquarks" in R_["frame rulers (SO(3))"]["fractional_neutral"]),
 ("C2 two slots with one left alone leave a lone quark neutral: ruled out",
  "1 quarks + 0 antiquarks" in R_["two slots + a spare (SU(2) on 2, 1 left alone)"]["fractional_neutral"]),
 ("C3 three places with real values (swaps only) leave a lone quark neutral: ruled out",
  "1 quarks + 0 antiquarks" in R_["three places, real values (swaps only)"]["fractional_neutral"]),
 ("C4 three places with free phases have no neutral three-quark state",
  not R_["three places, own phase each (U(1)^3 + swaps)"]["baryon"] and not R_["three places, own phase each (U(1)^3 + swaps)"]["fractional_neutral"]),
 ("C5 three places with phases summing to zero pass (neutral only when n = m mod 3; meson and baryon neutral)",
  v("three places, phases with fixed product (torus of SU(3) + swaps)") == "passes"),
 ("C6 smooth complex turns of three slots (SU(3)) pass", v("smooth turns of three complex slots (SU(3))") == "passes"),
 ("C7 the two survivors part at two quarks and two antiquarks (3 neutral states vs 2)",
  R_["three places, phases with fixed product (torus of SU(3) + swaps)"]["counts"]["2q2qbar"] == 3
  and R_["smooth turns of three complex slots (SU(3))"]["counts"]["2q2qbar"] == 2),
 ("C8 SU(N) keeps every neutral state whole-charged only for N a multiple of 3 (N = 2..9)",
  [N for N,ok in Ns.items() if ok] == [3,6,9]),
]
for t, ok in checks: lines.append(("PASS " if ok else "FAIL ") + t)
lines.append(f"{sum(ok for _,ok in checks)} of {len(checks)} checks pass")
open("checks_output.txt","w").write("\n".join(lines)+"\n")
json.dump(dict(combos=[f"{n}q{m}qbar" for n,m in combos], results=results, N_ok=[N for N,ok in Ns.items() if ok]),
          open("results.json","w"), indent=1)
print("\n".join(lines))
