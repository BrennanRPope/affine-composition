"""Checks for page 4.4.27: can the self-writing log be written on randomly placed cells and still undo exactly?
Run through the repo's runner: python3 tools/run_checks.py <this file>."""
import numpy as np
import randomcells as rc

results = []
def check(name, ok, detail):
    results.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")

rng = np.random.default_rng(20261201)

def psi_forward(P, D, chosen, psi0):
    s = psi0.copy()
    for z in np.argsort(P.sum(axis=1)):
        if z in chosen:
            x, a, b, _ = D[chosen[z]]
            s[z] = s[a] + s[b] - s[x]
    return s

# ---------------------------------------------------------------- G: the grid, for comparison
n = 20
Pg = rc.grid(n); Mg = rc.order(Pg, weak=True); Dg = rc.diamonds(Mg)
tops = np.bincount(Dg[:, 3], minlength=n * n)
inner_g = (Pg[:, 0] > 0) & (Pg[:, 1] > 0)
free_g = rc.all_rule_freedom(Dg, n * n)
mg = rc.matching(Pg, Dg, n * n)
psi = np.sin(2 * np.pi * Pg[:, 0] / 7.3) + 0.5 * np.cos(2 * np.pi * Pg[:, 1] / 3.1)
wave_g = np.max(np.abs(psi_forward(Pg, Dg, mg, psi) - psi))
check("G1 on the log's own grid every cell past the first rows is the top of exactly one small diamond, the rule leaves the 2n - 1 free values of f(u) + g(v), and waves are exact",
      np.all(tops[inner_g] == 1) and free_g == 2 * n - 1 and wave_g < 1e-12,
      f"{n}×{n} grid: diamonds per cell {tops[inner_g].min()} to {tops[inner_g].max()}, free values {free_g} (2n - 1 = {2 * n - 1}), wave miss {wave_g:.0e}")

# ---------------------------------------------------------------- C: counting on random cells
cnt = {}
for N in (400, 800, 1600):
    P = rc.sprinkle(N, rng); M = rc.order(P); D = rc.diamonds(M)
    inn = rc.interior(P)
    cnt[N] = (np.bincount(D[:, 3], minlength=N)[inn].mean(), rc.links_per_event(M)[inn].mean())
check("C1 on random cells the small diamonds exist, but a cell is the top of a varying number of them, and the average grows with the number of cells (each cell has ever more nearest neighbours, as known for causal sets)",
      cnt[1600][0] > cnt[400][0] > 1 and cnt[1600][1] > cnt[400][1],
      "diamonds topped per cell / past-and-future links per cell (middle of the region): "
      + ", ".join(f"N={N}: {d:.2f} / {l:.2f}" for N, (d, l) in cnt.items()))

# ---------------------------------------------------------------- R1: every diamond obeys the law
fr = {}
for N in (100, 200, 400, 800):
    P = rc.sprinkle(N, rng); D = rc.diamonds(rc.order(P))
    fr[N] = rc.all_rule_freedom(D, N)
grid_fr = {N: 2 * int(round(np.sqrt(N))) - 1 for N in fr}
check("R1 rule 1, every small diamond obeys the law: on random cells it is overdetermined and freezes the log, leaving a handful of free values however many cells there are (the grid keeps 2√N - 1)",
      max(fr.values()) < 30 and fr[800] < grid_fr[800] / 2,
      "free values on random cells: " + ", ".join(f"N={N}: {f}" for N, f in fr.items())
      + "; grid of the same size: " + ", ".join(f"{g}" for g in grid_fr.values()))

# ---------------------------------------------------------------- R2: each cell picks its smallest diamond
N = 1600
P = rc.sprinkle(N, rng); M = rc.order(P); D = rc.diamonds(M); inn = rc.interior(P)
fw = rc.smallest_choice(P, D, 3); bw = rc.smallest_choice(P, D, 0)
mutual = len(set(fw.values()) & set(bw.values())) / len(fw)
C = D[list(fw.values())]
bot = np.bincount(C[:, 0], minlength=N); side = np.bincount(np.r_[C[:, 1], C[:, 2]], minlength=N)
not_bottom = (bot == 0)[inn].mean(); erased = ((bot == 0) & (side == 0))[inn].mean()
check("R2 rule 2, each cell is written from its own smallest diamond: the rule is not its own reverse and some cells feed nothing later, so their values are lost and it cannot undo",
      mutual < 0.6 and erased > 0.03,
      f"N = {N}: forward and backward choices agree on {mutual:.0%}; middle cells that are no chosen bottom {not_bottom:.0%}; feeding nothing at all {erased:.0%}")

# ---------------------------------------------------------------- R3: a one-to-one pairing undoes exactly
mt = rc.matching(P, D, N)
k = 7
start = [int(v) for v in rng.integers(1, rc.PRIME, N)]
fwd = rc.write_forward_mod(P, D, mt, k, start)
bottoms = {D[r, 0] for r in mt.values()}
final = [None if x in bottoms else fwd[x] for x in range(N)]           # forget every value the backward run should rebuild
back = rc.undo_backward_mod(P, D, mt, k, final)
miss = sum(back[x] != fwd[x] for x in range(N))
free_in, free_out = N - len(mt), N - len(bottoms)
idx = np.nonzero(inn)[0]
births = np.mean([i not in mt for i in idx]); deaths = np.mean([i not in bottoms for i in idx])
cover = {}
for Nc in (400, 1600):
    Pc = rc.sprinkle(Nc, rng); Dc = rc.diamonds(rc.order(Pc)); mc = rc.matching(Pc, Dc, Nc)
    ic = np.nonzero(rc.interior(Pc))[0]
    cover[Nc] = np.mean([i in mc for i in ic])
check("R3 rule 3, a one-to-one pairing (each cell the top of at most one chosen diamond and the bottom of at most one): run by the law it undoes exactly and values in = values out, but unlike the grid some middle cells take a value from outside; their share falls as cells are added",
      miss == 0 and free_in == free_out and cover[1600] > cover[400],
      f"N = {N}, k = {k}, integers mod 2³¹ - 1 (exact): the backward run rebuilds all {len(bottoms)} forgotten values, {miss} wrong; free values in {free_in}, out {free_out}; but {births:.0%} of middle cells are written by no diamond (births: a value must come in from outside) and {deaths:.0%} write none (the backward run must be told them); middle cells paired: "
      + ", ".join(f"N={Nc}: {c:.0%}" for Nc, c in cover.items()) + " (85% at N = 6400 in figures.py)")

# ---------------------------------------------------------------- R4: no frame
eta = 1.3
Pb = rc.boost(P, eta)
same_D = np.array_equal(rc.diamonds(rc.order(Pb)), D)
mb = rc.matching(Pb, D, N)
check("R4 the pairing picks no frame: boosting every cell gives exactly the same diamonds and the same pairing, since it uses only the order and spacetime areas",
      same_D and mb == mt and np.allclose(rc.volume(Pb, D), rc.volume(P, D)),
      f"rapidity {eta}: diamonds identical {same_D}, pairing identical {mb == mt}; areas kept to {np.max(np.abs(rc.volume(Pb, D) - rc.volume(P, D))):.0e} (the grid is not carried to itself by a boost; 4.4.25)")

# ---------------------------------------------------------------- R5: waves
werr = {}
for Nw in (400, 1600):
    Pw = rc.sprinkle(Nw, rng); Dw = rc.diamonds(rc.order(Pw)); mw = rc.matching(Pw, Dw, Nw)
    written = np.array([z in mw for z in range(Nw)])
    t = Pw.sum(axis=1) / 2
    psi = np.sin(2 * np.pi * Pw[:, 0] / 0.4) + 0.5 * np.cos(2 * np.pi * Pw[:, 1] / 0.4)
    e = np.abs(psi_forward(Pw, Dw, mw, psi) - psi)
    werr[Nw] = [np.median(e[written & (t > a) & (t < a + 0.2)]) for a in (0.1, 0.3, 0.5, 0.7)]
check("R5 but random cells lose the waves: written from wave data, the paired log drifts from the wave, the miss grows with time and gets worse, not better, with more cells (the grid is exact, G1)",
      werr[1600][-1] > werr[1600][0] and werr[1600][-1] > werr[400][-1] and werr[1600][-1] > 1,
      "median miss of a wave of amplitude 1 by time (0.1, 0.3, 0.5, 0.7 of the region): "
      + "; ".join(f"N={Nw}: " + ", ".join(f"{x:.1f}" for x in v) for Nw, v in werr.items()))

n_pass = sum(ok for _, ok in results)
print(f"\n{n_pass}/{len(results)} checks pass")
if n_pass != len(results):
    raise SystemExit(1)
