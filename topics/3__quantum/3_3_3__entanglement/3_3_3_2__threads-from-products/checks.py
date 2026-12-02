"""3.3.3.2 checks: do axiom 4's last two parts (meetings leave threads; reading one end
settles both) follow from the other axioms?  Pure numpy, a few seconds, fixed seed.
Writes checks_output.txt, results.json and curves.npz (for figures.py)."""
import json
import numpy as np

rng = np.random.default_rng(20261202)
out = []; P = lambda s='': out.append(s)
ok = True; res = {}

def haar(n):
    z = (rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))) / np.sqrt(2)
    q, r = np.linalg.qr(z)
    return q * (np.diag(r) / abs(np.diag(r)))

def rand_state(n):
    v = rng.normal(size=n) + 1j * rng.normal(size=n)
    return v / np.linalg.norm(v)

def thread(psi):
    """Thread strength of a two-cell record: 2|det| of its 2x2 table (Wootters' concurrence)."""
    t = psi.reshape(2, 2)
    return 2 * abs(t[0, 0] * t[1, 1] - t[0, 1] * t[1, 0])

def bloch_len(rho):
    return float(np.sqrt(max(0.0, 2 * np.trace(rho @ rho).real - 1)))

SWAP = np.eye(4)[[0, 2, 1, 3]]
I2 = np.eye(2)

# ---------------------------------------------------------------------------------------------
P("T1. Rule-it-out first: can axioms 1 to 3 alone (no axiom 7) leave a thread?")
# Each cell keeps its own record; a meeting rewrites the pair (a, b) -> (f(a, b), g(a, b)) with any
# rule; afterwards each end answers a setting from its own record only. Try random meetings and
# random reading rules on records drawn from a small alphabet.
best = 0.0
for _ in range(4000):
    K = 4
    f = rng.integers(K, size=(K, K)); g = rng.integers(K, size=(K, K))
    readA = rng.choice([-1, 1], size=(2, K)); readB = rng.choice([-1, 1], size=(2, K))
    w = rng.dirichlet(np.ones(K * K)).reshape(K, K)
    E = np.zeros((2, 2))
    for a in range(K):
        for b in range(K):
            ra, rb = f[a, b], g[a, b]
            for x in range(2):
                for y in range(2):
                    E[x, y] += w[a, b] * readA[x, ra] * readB[y, rb]
    S = abs(E[0, 0] + E[0, 1] + E[1, 0] - E[1, 1])
    best = max(best, S)
P(f"  4000 random meetings with random reading rules: best CHSH {best:.4f} (Bell's bound 2; C71 proves it in Lean)")
g = best <= 2 + 1e-12
P(f"  {'PASS' if g else 'FAIL'}: with two separate records no meeting leaves a thread; the axioms need axiom 7 for this part")
ok &= g; res['T1'] = dict(best_chsh=best); P()

# ---------------------------------------------------------------------------------------------
P("T2. With axiom 7 (one joint record for a pair): can the ends' own turns open or close a thread?")
# Axiom 6 at one cell: its turns multiply its values, so on the pair's record they act as A x B.
psi0 = rand_state(4); c0 = thread(psi0); drift = 0.0; psi = psi0.copy()
for _ in range(10000):
    psi = np.kron(haar(2), haar(2)) @ psi
    drift = max(drift, abs(thread(psi) - c0))
prod = np.kron(rand_state(2), rand_state(2)); pmax = 0.0
for _ in range(10000):
    prod = np.kron(haar(2), haar(2)) @ prod
    pmax = max(pmax, thread(prod))
P(f"  a pair with thread {c0:.4f}, 10000 ticks of random local turns at both ends: thread drifts at most {drift:.1e}")
P(f"  a pair with no thread, same 10000 ticks: thread never above {pmax:.1e}")
P("  why: det(A T B^T) = det A det B det T, and a turn has |det| = 1 (Lean: ThreadsFromProducts.local_det)")
g = drift < 1e-10 and pmax < 1e-10
P(f"  {'PASS' if g else 'FAIL'}: once the ends part, their own turns neither open nor close the thread; it outlives the meeting")
ok &= g; res['T2'] = dict(c0=c0, drift=drift, product_max=pmax); P()

# ---------------------------------------------------------------------------------------------
P("T3. Does a meeting leave a thread? (a meeting = a joint turn of the pair's record, axiom 6 on the pair)")
th = np.linspace(0, np.pi / 2, 181)
up_down = np.array([0, 1, 0, 0], dtype=complex)
trade = []
for t in th:
    U = np.cos(t) * np.eye(4) - 1j * np.sin(t) * SWAP          # the spin trade exp(-i t SWAP)
    trade.append(thread(U @ up_down))
trade = np.array(trade)
P(f"  spin trade exp(-i t SWAP) on up-down: thread = |sin 2t| to {np.max(abs(trade - abs(np.sin(2 * th)))):.1e};"
  f" zero only at t = 0 (no trade) and t = pi/2 (a full swap), 1 at t = pi/4")
def mean_thread(U, n=200):
    return float(np.mean([thread(U @ np.kron(rand_state(2), rand_state(2))) for _ in range(n)]))
rnd = np.array([mean_thread(haar(4)) for _ in range(1000)])
loc = max(mean_thread(np.kron(haar(2), haar(2))) for _ in range(50))
swp = max(mean_thread(np.kron(haar(2), haar(2)) @ SWAP) for _ in range(50))
P(f"  1000 random joint turns, each on 200 random untied starts: mean thread from {rnd.min():.3f} to {rnd.max():.3f},"
  f" average {rnd.mean():.3f}; all 1000 leave threads")
P(f"  local turns only: at most {loc:.1e}; local turns with a swap: at most {swp:.1e}")
P("  Lean: the trade p.I + q.SWAP on up-down gives a table of determinant -pq (ThreadsFromProducts.trade_det),"
  " so it ties the pair exactly when both the stay and the swap parts are present")
g = rnd.min() > 0.01 and loc < 1e-10 and swp < 1e-10 and abs(trade[90] - 1) < 1e-12
P(f"  {'PASS' if g else 'FAIL'}: every joint turn that is not just two local turns (or those and a swap) leaves a thread"
  " (known: Zanardi, Zalka and Faoro 2000)")
ok &= g; res['T3'] = dict(random_min=float(rnd.min()), random_mean=float(rnd.mean()), local_max=loc, swap_max=swp); P()

# ---------------------------------------------------------------------------------------------
P("T4. Does a trade with an outsider break it?")
singlet = np.array([0, 1, -1, 0], dtype=complex) / np.sqrt(2)
ab_c, cb_c, ts = [], [], np.linspace(0, np.pi / 2, 91)
for t in ts:
    # order A, B, C; C starts as up; A trades with C by exp(-i t SWAP_AC)
    psi = np.kron(singlet, np.array([1, 0], dtype=complex))
    S_AC = np.zeros((8, 8))
    for a in range(2):
        for b in range(2):
            for c in range(2):
                S_AC[c * 4 + b * 2 + a, a * 4 + b * 2 + c] = 1
    U = np.cos(t) * np.eye(8) - 1j * np.sin(t) * S_AC
    psi = (U @ psi).reshape(2, 2, 2)
    rho_ab = np.einsum('abc,dec->abde', psi, psi.conj()).reshape(4, 4)
    rho_cb = np.einsum('abc,aed->cbde', psi, psi.conj()).reshape(4, 4)
    def conc(r):
        yy = np.kron([[0, -1j], [1j, 0]], [[0, -1j], [1j, 0]])
        ev = np.sqrt(np.clip(np.sort(np.linalg.eigvals(r @ yy @ r.conj() @ yy).real)[::-1], 0, None))
        return max(0.0, ev[0] - ev[1] - ev[2] - ev[3])
    ab_c.append(conc(rho_ab)); cb_c.append(conc(rho_cb))
ab_c = np.array(ab_c); cb_c = np.array(cb_c)
P(f"  A tied to B, then A trades with an outsider C: A-B thread goes {ab_c[0]:.3f} -> {ab_c[-1]:.3f},"
  f" C-B thread {cb_c[0]:.3f} -> {cb_c[-1]:.3f}")
g = abs(ab_c[0] - 1) < 1e-9 and ab_c[-1] < 1e-9 and abs(cb_c[-1] - 1) < 1e-9
P(f"  {'PASS' if g else 'FAIL'}: the outsider's trade takes the thread over (as 3.3.3 E9 found; Coffman, Kundu and Wootters 2000)")
ok &= g; res['T4'] = dict(ab_end=float(ab_c[-1]), cb_end=float(cb_c[-1])); P()

# ---------------------------------------------------------------------------------------------
P("T5. Reading one end: what may a reading at A do to the pair's one record?")
# Axiom 6 at A: the reading acts on the record as M x I. The log keeps the entry (append-only, C25),
# so reading A again gives the same answer: M's output lies on the outcome's own line a, so M = |a><m|.
# The chance of the entry is the half-turn rule (C44), ||(<a| x I) psi||^2, for every record.
a = np.array([1, 0], dtype=complex); b = np.array([0, 1], dtype=complex)
eps = np.linspace(-1, 1, 201); mism = []
recs = [rand_state(4) for _ in range(400)]
def chance(row, psi):
    return float(np.linalg.norm(np.kron(row.conj(), I2) @ psi) ** 2)
for e in eps:
    m = a + e * b
    mism.append(max(abs(chance(m, p) - chance(a, p)) for p in recs))
mism = np.array(mism)
ph = max(abs(chance(np.exp(1j * 0.7) * a, p) - chance(a, p)) for p in recs)
P(f"  M = |a><m| with m = a + e.b: worst chance mismatch over 400 records {mism[100]:.1e} at e = 0,"
  f" {mism[110]:.3f} at e = 0.1, {mism[-1]:.3f} at e = 1; m = a times a phase: {ph:.1e}")
P("  why: ||(<m| x I) psi|| = ||(<a| x I) psi|| for every record needs |m><m| = |a><a|, so m is a up to a phase:"
  " the reading is forced to be the projection onto a (the Luders rule)")
afterB, beforeB, ths = [], [], []
for _ in range(2000):
    psi = rand_state(4); T = psi.reshape(2, 2); C = thread(psi)
    rhoB = T.T @ T.conj()
    beforeB.append(bloch_len(rhoB)); ths.append(C)
    al, be = rng.uniform(0, np.pi), rng.uniform(0, 2 * np.pi)
    ax = np.array([np.cos(al / 2), np.exp(1j * be) * np.sin(al / 2)])
    row = ax.conj() @ T                                         # B's record after A reads "ax"
    if np.linalg.norm(row) > 1e-9:
        r = row / np.linalg.norm(row); afterB.append(bloch_len(np.outer(r, r.conj())))
ths = np.array(ths); beforeB = np.array(beforeB)
P(f"  2000 random records: B's own settledness (Bloch length) before A is read = sqrt(1 - thread^2) to"
  f" {np.max(abs(beforeB - np.sqrt(1 - ths ** 2))):.1e}; after A is read it is {min(afterB):.12f} to {max(afterB):.12f}")
P("  so reading A leaves B fully settled, and how unsettled B was before is exactly how strong the thread was")
P("  after the reading the record is |a> x (row): a product, so the thread is spent by being read")
nos = 0.0
for _ in range(500):
    psi = rand_state(4); T = psi.reshape(2, 2)
    base = T.T @ T.conj()
    for _ in range(5):
        Ua = haar(2); avg = np.zeros((2, 2), dtype=complex)
        for k in range(2):
            row = Ua[:, k].conj() @ T
            avg += np.outer(row, row.conj())
        nos = max(nos, float(np.max(abs(avg - base))))
P(f"  A's choice of setting moves B's average record by at most {nos:.1e} over 500 records x 5 settings"
  " (Lean, real case: ThreadsFromProducts.setting_free)")
E = lambda al, be: float(np.real(singlet.conj() @ np.kron(
    np.array([[np.cos(al), np.sin(al)], [np.sin(al), -np.cos(al)]]),
    np.array([[np.cos(be), np.sin(be)], [np.sin(be), -np.cos(be)]])) @ singlet))
S = abs(E(0, np.pi / 4) + E(0, -np.pi / 4) + E(np.pi / 2, np.pi / 4) - E(np.pi / 2, -np.pi / 4))
P(f"  on the fully tied pair (the singlet; the spin trade at t = pi/4 gives it up to a local turn), CHSH = {S:.6f} (2 sqrt 2 = {2*np.sqrt(2):.6f}),"
  " the same as 3.3.3's far account (C72)")
g = mism[100] < 1e-12 and mism[110] > 1e-3 and ph < 1e-12 and min(afterB) > 1 - 1e-9 and nos < 1e-12 and abs(S - 2 * np.sqrt(2)) < 1e-9
P(f"  {'PASS' if g else 'FAIL'}: a reading that keeps its entry and follows the half-turn chances settles both ends, sends nothing,"
  " and gives 2 sqrt 2")
ok &= g; res['T5'] = dict(mismatch_e01=float(mism[110]), phase_mismatch=ph, after_min=float(min(afterB)),
                         no_signal=nos, chsh=S); P()

P("ALL PASS" if ok else "SOME FAILED")
open('checks_output.txt', 'w').write('\n'.join(out) + '\n')
json.dump(res, open('results.json', 'w'), indent=1)
np.savez('curves.npz', th=th, trade=trade, rnd=rnd, ts=ts, ab=ab_c, cb=cb_c, eps=eps, mism=mism,
         ths=ths, beforeB=beforeB)
print('\n'.join(out))
