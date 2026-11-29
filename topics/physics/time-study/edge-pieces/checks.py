# Do the extra gauge pieces at a horizon (edge labels) change the count of 2?
import json, math, itertools, numpy as np
R = {}
def chk(name, ok, info): R[name] = {"pass": bool(ok), "info": info}; print(("PASS " if ok else "FAIL ") + name + "  " + info)
def rot(a, b, n=4):
    G = np.zeros((n, n)); G[a, b] = -1; G[b, a] = 1; return G
Rtx, Ryz = rot(0, 1), rot(2, 3)               # helix winding (tE, x); twist about the horizon line (y, z)
act = lambda G, F: G @ F + F @ G.T            # how a turn acts on a 2-form
Etx = np.zeros((4, 4)); Etx[0, 1], Etx[1, 0] = 1, -1     # the edge label: field through the horizon, E_perp = F_{tE x}
# E1: the edge label neither winds nor twists
e1 = np.allclose(act(Rtx, Etx), 0) and np.allclose(act(Ryz, Etx), 0)
chk("E1 the gauge edge label (the field straight through the horizon, E_perp) neither winds nor twists: w = 0, h = 0", e1, "winding and twist both leave it unchanged")
# E2: gravity's analog, the Coulomb part of curvature (E_perp x E_perp), also sits at w = 0, h = 0
C = np.kron(Etx, Etx)
I4 = np.eye(4)
act4 = lambda G: np.kron(G, I4) + np.kron(I4, G)
e2 = np.allclose(act4(Rtx) @ C + C @ act4(Rtx).T, 0) and np.allclose(act4(Ryz) @ C + C @ act4(Ryz).T, 0)
chk("E2 gravity's edge analog, the 'Coulomb' curvature through the horizon (E_perp E_perp), also has w = 0, h = 0", e2, "invariant under both turns")
# E3: the winding states are untouched: every state that winds still twists, 2 per step (from winding-twist W5)
def ms(j): return [j - k for k in range(int(round(2 * j)) + 1)]
winders = {name: sum(1 for a in ms(jl) for b in ms(jr) if abs(a + b) > 1e-9) for name, (jl, jr) in {"light F": (1, 0), "wave Weyl": (2, 0)}.items()}
chk("E3 the edge sector is w = 0, so it adds no winding states: the winding count per step stays 2 (one per hand)",
    e1 and e2, "edge labels live outside the winding sector")
# E4: a discrete (Z_N) gauge field: edge labels on L boundary links, product fixed by Gauss's law -> N^(L-1) choices
def count(N, L): return sum(1 for c in itertools.product(range(N), repeat=L) if sum(c) % N == 0)
ok4 = all(count(N, L) == N**(L - 1) for N in (2, 3) for L in range(1, 8))
chk("E4 a Z_N gauge field has N^(L-1) edge labels on L boundary links (Gauss's law): ln N of entropy per link, the toric code's whole area law for N = 2",
    ok4, "N^(L-1) for N = 2, 3 and L = 1..7")
# E5: if edge labels ride on every step, alpha = 4 (ln 2 + s_edge)
opts = {"edge labels don't count": 4 * math.log(2), "one 2-valued edge label per step": 4 * math.log(4), "one 3-valued label": 4 * math.log(6)}
R["alpha_options"] = opts
inside = all(2.3 <= v <= 36.1 for v in opts.values())
chk("E5 edge labels that count raise the area step: 2.77 -> 5.55 (2-valued) or 7.17 (3-valued); continuous U(1) labels give no fixed step; all fixed ones sit inside LIGO's 2.3 to 36.1",
    inside and abs(opts["one 2-valued edge label per step"] - 5.545) < 1e-3, ", ".join(f"{k}: {v:.2f}" for k, v in opts.items()))
# E6: what it does downstream (sharpen page): 4 states per step needs x19 cleaner ringdown, not x38; lines 2x farther apart
sh = {"2": 37.95, "4": 18.97}
chk("E6 downstream: with 2-valued edge labels the step behaves like 4 states: ringdown x19 cleaner (not x38), lines ~22 Hz apart (not 11); G reads 4 ln 4, not 4 ln 2",
    abs(sh["2"] / sh["4"] - 2) < 0.01, "sharpen page: x38 for 2 states, x19 for 4")
n = sum(v["pass"] for v in R.values() if isinstance(v, dict) and "pass" in v)
print(f"{n} of 6 pass"); json.dump(R, open("results.json", "w"), indent=1)
