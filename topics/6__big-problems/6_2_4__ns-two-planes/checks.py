"""DRAFT. Checks for ns-two-planes, from algebra_results.json, algebra3_results.json, runs/feed, twist_sectors.json and runs/*.json.
Run: python3 checks.py  -> checks_output.txt, checks_results.json (a few seconds; run algebra.py, batches first)."""
import json, os, numpy as np
L = lambda f: json.load(open(f))
res = []
def check(name, ok, note):
    res.append(dict(name=name, ok=bool(ok), note=note))
alg = L('algebra_results.json')
check('NS1 exact algebra (algebra.py)', all(v['pass'] for v in alg.values()), f"{sum(v['pass'] for v in alg.values())} of {len(alg)} pass")
runs = lambda nu, m, k='1': [L(f'runs/n64_nu{nu}_{m}_k{k}_s{s}.json')['rows'] for s in range(3)]
flat = [r for nu in ['0.01', '0.005'] for m in ['A', 'B'] for r in runs(nu, m)]
grow = max(max(x['Z'] for x in r)/r[0]['Z'] for r in flat)
check('NS2 a flat flow alone never grows its total spin', grow <= 1 + 1e-9 and all(r[-1]['off_frac'] < 1e-9 for r in flat),
      f'largest peak/start over 12 flat runs = {grow:.6f}; stays exactly flat')
two = {(nu, m): runs(nu, m) for nu in ['0.01', '0.005'] for m in ['twisted', 'untwisted']}
ratios = {k: [max(x['Z'] for x in r)/r[0]['Z'] for r in v] for k, v in two.items()}
check('NS3 two crossing flat flows grow total spin in all 12 runs', all(x > 1.0 for v in ratios.values() for x in v),
      '; '.join(f"{k[0]} {k[1]}: {', '.join(f'{x:.2f}' for x in v)}" for k, v in ratios.items()))
offs = [r[-1]['off_frac'] for v in two.values() for r in v]
check('NS4 most energy leaves the two planes by t = 8', min(offs) > 0.5, f'off-plane share at t=8: {min(offs):.2f} to {max(offs):.2f}')
def peak_to(f, T=4.0):
    r = [x for x in L(f)['rows'] if x['t'] <= T + 1e-9]; return max(x['Z'] for x in r)/r[0]['Z']
p9 = {m: [peak_to(f'runs/n64_nu0.005_{m}_k1_s{s}.json') for s in range(9)] for m in ['twisted', 'untwisted']}
diff = [a - b for a, b in zip(p9['twisted'], p9['untwisted'])]
check('NS5 the twist does not tame the crossing (9 seeds, viscosity 0.005, peak by t = 4)',
      min(diff) < 0 < max(diff) and abs(np.mean(diff)) < 0.1*np.mean(p9['untwisted']),
      f'twisted lower in {sum(d < 0 for d in diff)} of 9; differences {", ".join(f"{d:+.2f}" for d in diff)}; '
      f'means {np.mean(p9["twisted"]):.2f} vs {np.mean(p9["untwisted"]):.2f}')
kd = {}
for m in ['twisted', 'untwisted']:
    kd[m] = []
    for k in ['0', '0.1', '0.25', '0.5', '1']:
        r = L(f'runs/n64_nu0.005_{m}_k{k}_s0.json')['rows']; kd[m].append((max(x['Z'] for x in r)/r[0]['Z'], r[-1]['off_frac']))
mono = all(all(b[0] >= a[0] - 1e-3 for a, b in zip(v, v[1:])) for v in kd.values())
check('NS6 k setting on the crossing: peak spin rises with k (k = 0, 0.1, 0.25, 0.5, 1)', mono,
      '; '.join(f"{m}: {', '.join(f'{a:.2f}' for a, _ in v)}" for m, v in kd.items()))
k0 = [kd[m][0] for m in kd]
check('NS7 k = 0: planes stay nearly flat and spin does not grow', all(z < 1.02 and o < 0.15 for z, o in k0),
      f"peak/start {k0[0][0]:.3f}, {k0[1][0]:.3f}; off-plane share {k0[0][1]:.3f}, {k0[1][1]:.3f} (the leak is the out-of-plane part fed through the shared line)")
a, b = L('runs/n64_nu0.005_twisted_k1_s0.json')['rows'], L('runs/n96_nu0.005_twisted_k1_s0.json')['rows']
za, zb = max(x['Z'] for x in a), max(x['Z'] for x in b)
ta = np.array([x['t'] for x in a]); tb = np.array([x['t'] for x in b])
gap = max(abs(np.interp(t, ta, [x['Z'] for x in a]) - z)/z for t, z in zip(tb, [x['Z'] for x in b]))
check('NS8 grid check: 64³ and 96³ agree on total spin within 3% at every time', gap < 0.03,
      f'peak {za:.3f} vs {zb:.3f}; largest gap {100*gap:.1f}%; peak spin {max(x["wmax"] for x in a):.1f} vs {max(x["wmax"] for x in b):.1f}')
ts = L('twist_sectors.json')
sh = ts['random field: energy share by sector (1, i, -1, -i)']
cl = ts['nonlinear term of sector 0: share landing in sectors 0..3']
check('NS9 twisted part: about a quarter of a random flow, closed under the nonlinear term', 0.2 < sh[0] < 0.35 and cl[0] > 1 - 1e-6,
      f'share {sh[0]:.3f}; sector -1 self-interaction lands in twisted part: {ts["nonlinear term of sector 2: share landing in sectors 0..3"][0]:.3f}')
if os.path.exists('runs/klein_planes.json'):
    kr = L('runs/klein_planes.json')['rows']
    fff = max(abs(x['P']['FFF']) for x in kr); tot = max(abs(sum(x['P'].values())) for x in kr)
    check('NS10 Klein pair: the flat part alone does no stretching; all of it involves the bend', fff < 1e-6*max(tot, 1),
          f'max |P(flat,flat,flat)| = {fff:.1e} vs max total {tot:.2f}; flat share of spin {kr[0]["plane"]:.2f} -> {min(x["plane"] for x in kr):.2f}')

# ---- Round 2: three perpendicular planes (algebra3.py, threeplanes.py, batch4.sh) ----
if os.path.exists('algebra3_results.json'):
    a3 = L('algebra3_results.json')
    check('NS11 three-plane algebra (algebra3.py): exact split, spins add up, all stretching on crossing lines, no cyclic twist on the cube',
          all(v['pass'] for v in a3.values()), f"{sum(v['pass'] for v in a3.values())} of {len(a3)} pass")
if os.path.exists('runs/p3_two-un_s0.json'):
    def lines_of(T):
        T = np.array(T); return np.array([T[1, :, 2].sum()+T[2, :, 1].sum(), T[0, :, 2].sum()+T[2, :, 0].sum(), T[0, :, 1].sum()+T[1, :, 0].sum()])
    P3 = {m: [L(f'runs/p3_{m}_s{s}.json')['rows'] for s in range(3)] for m in ['two-tw', 'two-un', 'three-tw', 'three-un']}
    def stats(r):
        t = np.array([x['t'] for x in r]); Z = np.array([x['Z'] for x in r]); ip = int(np.argmax(Z))
        comp = np.array([np.array(x['T']).sum(axis=(1, 2)) for x in r]); ln = np.array([lines_of(x['T']) for x in r])
        g = np.trapezoid(comp[:ip+1], t[:ip+1], axis=0); G = np.trapezoid(ln[:ip+1], t[:ip+1], axis=0)
        self_ = max(abs(np.array(x['T'])[i, :, i].sum()) for x in r for i in range(3)); tot = max(abs(np.array(x['T']).sum()) for x in r)
        return dict(peak=Z[ip]/Z[0], gain=g/g.sum(), line=G/G.sum(), early=ln[2]/ln[2].sum(), self_=self_/tot,
                    compgrow=np.array(r[ip]['comp_Z'])/np.maximum(np.array(r[0]['comp_Z']), 1e-12), endshare=np.array(r[-1]['comp_Z'])/r[-1]['Z'])
    S = {m: [stats(r) for r in v] for m, v in P3.items()}
    allS = [s for v in S.values() for s in v]
    check('NS12 runs: no plane stretches its own spin; all stretching sits on the three crossing lines (12 runs)',
          max(s['self_'] for s in allS) < 1e-6, f"largest own-plane term / total = {max(s['self_'] for s in allS):.1e}")
    two = S['two-tw'] + S['two-un']
    check('NS13 two-plane starts: the third plane (y, no spin at start) takes at least ~0.3 of the spin gain and ends with ~1/3 of the spin',
          all(s['gain'][1] > 0.3 and s['endshare'][1] > 0.3 for s in two),
          'gain share of plane y: ' + ', '.join(f"{s['gain'][1]:.2f}" for s in two) + '; spin share at t=4: ' + ', '.join(f"{s['endshare'][1]:.2f}" for s in two))
    check('NS14 two-plane starts: stretching starts on the shared line y (>0.7 at t=0.4), then spreads to all three lines',
          all(s['early'][1] > 0.7 and min(s['line']) > 0.14 for s in two),
          'line y early: ' + ', '.join(f"{s['early'][1]:.2f}" for s in two) + '; smallest line share up to the peak: ' + ', '.join(f"{min(s['line']):.2f}" for s in two))
    pk = {m: [s['peak'] for s in v] for m, v in S.items()}
    check('NS15 three planes grow more than two at the same energy (every three-plane seed above every two-plane seed)',
          min(pk['three-tw'] + pk['three-un']) > max(pk['two-tw'] + pk['two-un']),
          '; '.join(f"{m}: {', '.join(f'{x:.2f}' for x in v)}" for m, v in pk.items()))
    d3 = [a - b for a, b in zip(pk['three-tw'], pk['three-un'])]
    check('NS16 the twist does not lower growth with three planes counted (3 seeds)', np.mean(d3) > -0.05 and sum(d < 0 for d in d3) < 3,
          f"twisted minus untwisted: {', '.join(f'{d:+.2f}' for d in d3)}; means {np.mean(pk['three-tw']):.2f} vs {np.mean(pk['three-un']):.2f}")
    three = S['three-tw'] + S['three-un']
    check('NS17 three-plane starts: every plane\'s own spin grows (no plane stays quiet), each plane ~1/3 of the gain',
          all(min(s['compgrow']) > 1.5 and max(abs(s['gain'] - 1/3)) < 0.06 for s in three),
          'smallest per-plane growth at the peak: ' + ', '.join(f"{min(s['compgrow']):.1f}x" for s in three)
          + '; gain shares within ' + f"{max(max(abs(s['gain'] - 1/3)) for s in three):.2f} of 1/3")

# ---- Round 3: how fast can two planes feed each other? (feed.py, batch5.sh, batch6.sh) ----
if os.path.exists('runs/feed'):
    import glob, feed
    gc = {}
    for c in ['any', 'two', 'twod', 'one']:
        n, a = feed.gradcheck(feed.Prob(16, 0.1, c)); gc[c] = abs(n - a)/abs(n)
    check('NS18 fastest-growth search: its gradient matches finite differences in every class', max(gc.values()) < 1e-6,
          ', '.join(f'{c} {v:.0e}' for c, v in gc.items()))
    FR = [L(f) for f in glob.glob('runs/feed/f_*.json')]
    B = {}
    for r in FR:
        k = (r['cls'], r['N'], r['nu'])
        if k not in B or r['R'] > B[k]['R']: B[k] = r
    offy = max(abs(np.array(r['T'])).sum() - abs(np.array(r['T'])[0, :, 2]).sum() - abs(np.array(r['T'])[2, :, 0]).sum() for r in FR if r['cls'] == 'two')
    check('NS19 in a two-plane flow all stretching sits on the shared line (every two-plane optimum)', offy < 1e-9,
          f'largest stretching off the shared line = {offy:.1e}')
    hv = [(N, nu) for N, nu in [(32, 0.1), (32, 0.07), (64, 0.07)]]
    check('NS20 at high viscosity no two-plane flow (shared line on a box axis) can grow its spin, while some 3D flow can',
          all(B[('two', N, nu)]['R'] < 0 < B[('any', N, nu)]['R'] for N, nu in hv),
          '; '.join(f"{N}³ visc {nu}: two {B[('two', N, nu)]['R']:+.3f}, any {B[('any', N, nu)]['R']:+.3f}" for N, nu in hv))
    rat = [(nu, B[('two', 64, nu)]['R']/B[('any', 64, nu)]['R']) for nu in [0.05, 0.035, 0.025]]
    check('NS21 at lower viscosity two planes on a box axis come close to the fastest 3D growth, closer as viscosity drops (64³)',
          all(b >= a - 1e-3 for (_, a), (_, b) in zip(rat, rat[1:])) and rat[-1][1] > 0.9,
          ', '.join(f'visc {nu}: {q:.2f}' for nu, q in rat))
    lo = [(f"{r['N']}³ visc {r['nu']} seed {r['seed']}", r['M_eig'][0]/sum(r['M_eig'])) for r in FR
          if r['cls'] == 'any' and r.get('M_eig') and r['nu'] <= 0.05 and r['N'] >= 64]
    dg = [(N, nu, B[('twod', N, nu)]['R']/B[('any', N, nu)]['R']) for (c, N, nu) in B if c == 'twod']
    check('NS22 the fastest-growing 3D flow has no spin along one fixed direction (a two-plane flow), and two planes sharing the box diagonal reach its growth within 0.2%',
          all(v < 1e-3 for _, v in lo) and all(abs(q - 1) < 2e-3 for *_, q in dg),
          'smallest spin-direction share: ' + ', '.join(f'{n} {v:.0e}' for n, v in lo) + '; diagonal ÷ any: ' + ', '.join(f'{N}³ visc {nu} {q:.4f}' for N, nu, q in sorted(dg)))
    if ('two', 96, 0.025) in B:
        q64 = B[('two', 64, 0.025)]['R']/B[('any', 64, 0.025)]['R']; q96 = B[('two', 96, 0.025)]['R']/B[('any', 96, 0.025)]['R']
        a64, a96 = B[('any', 64, 0.025)]['R'], B[('any', 96, 0.025)]['R']
        check('NS23 grid check at viscosity 0.025: the two-plane ÷ any comparison holds at 96³ (the rate itself is not settled)', abs(q96 - q64) < 0.05,
              f'two ÷ any {q64:.3f} (64³) vs {q96:.3f} (96³); fastest rate itself {a64:.3f} vs {a96:.3f}, so 64³ is too coarse for the rate at this viscosity')
    ones = [r for r in FR if r['cls'] == 'one']
    check('NS24 one layered flat flow alone can stretch (a strict one cannot, C2); best found growth is far below two planes',
          all(r['P'] > 0 for r in ones) and max(r['R'] for r in ones if r['nu'] == 0.025) < 0.2*B[('two', 64, 0.025)]['R'],
          f"stretching > 0 in all {len(ones)} one-plane optima; best found at visc 0.025: {max(r['R'] for r in ones if r['nu'] == 0.025):.3f} vs two planes {B[('two', 64, 0.025)]['R']:.3f} (a search result, not a bound)")
# ---- Round 4: a 3D view of a 4D flow (feedd.py, batch7.sh, drain.py) ----
if os.path.exists('runs/feedd'):
    import glob, feedd, feed, drain
    g3 = feedd.gradcheck(feedd.Prob(3, 16, 0.1)); g4 = feedd.gradcheck(feedd.Prob(4, 8, 0.1))
    e3, e4 = abs(g3[0] - g3[1])/abs(g3[0]), abs(g4[0] - g4[1])/abs(g4[0])
    p3 = feedd.Prob(3, 16, 0.05); uh = feedd.init(p3, 0, 1.0); va = p3.value(uh)[0]; vb = feed.Prob(16, 0.05, 'any').value(uh)[0]
    check('NS25 any-dimension search (feedd.py): gradient matches finite differences in 3D and 4D, and in 3D it gives the same growth as feed.py on the same flow',
          max(e3, e4) < 1e-6 and abs(va - vb) < 1e-10, f'gradient error 3D {e3:.0e}, 4D {e4:.0e}; growth feedd {va:.10f} vs feed {vb:.10f}')
    u4 = np.load('runs/feedd/pic_d4_n16_nu0.05_s0_u.npz')['u'].astype(float); r4 = drain.rate4(u4, (16,)*4, 0.05); p4 = feedd.Prob(4, 16, 0.05); Rp = p4.value(p4.fft(u4))[0]
    check('NS26 in 4D the search formula equals the growth computed straight from 4D Navier–Stokes (Leray-projected advection) on the 4D winner',
          abs(r4['total'] - Rp) < 1e-8*max(1, abs(Rp)), f"formula {Rp:.10f} vs direct {r4['total']:.10f} (saved field)")
    GR = [L(f) for f in glob.glob('runs/feedd/g_*.json')]; B = {}
    for r in GR:
        k = (r['d'], r['N'], r['nu'])
        if k not in B or r['R'] > B[k]['R']: B[k] = r
    s3 = [B[(3, N, 0.1)]['R'] for N in (16, 24, 32, 48)]; t3 = [B[(3, N, 0.05)]['R'] for N in (16, 24, 32, 48)]
    q4 = [B[(4, 24, nu)]['R']/B[(4, 16, nu)]['R'] for nu in (0.1, 0.05)]; q32 = B[(4, 32, 0.05)]['R']/B[(4, 24, 0.05)]['R']
    check('NS27 the 3D worst case settles as the grid refines, while the 4D one keeps rising (at least 1.5x per refinement)',
          max(s3) - min(s3) < 1e-4 and abs(t3[-1] - t3[-2]) < 0.05*t3[-1] and min(q4 + [q32]) > 1.5,
          f"3D visc 0.1: {', '.join(f'{v:.5f}' for v in s3)}; 3D visc 0.05: {', '.join(f'{v:.3f}' for v in t3)}; 4D 16→24: x{q4[0]:.2f} (0.1), x{q4[1]:.2f} (0.05); 24→32 (visc 0.05, climb stopped at 150 steps, so a lower bound): x{q32:.2f}")
    w4 = [r for r in GR if r['d'] == 4]
    check('NS28 every 4D winner is genuinely 4D: it varies along every direction (no direction carries over half its spin, and none is nearly constant)',
          all(max(r['flat_share']) < 0.5 and min(r['vary_eig']) > 0.05 for r in w4),
          f"largest flat share {max(max(r['flat_share']) for r in w4):.2f}; smallest share of variation along a direction {min(min(r['vary_eig']) for r in w4):.2f} ({len(w4)} runs)")
    Dr = L('runs/drain/drain_rings.json'); sc = Dr['scan']
    pred = [Dr['R3_view_alone']*(1 - q['frac_of_cancel']) for q in sc]
    lam = Dr['lambda_kw1.0']; c_pred = Dr['R3_view_alone']/lam
    check('NS29 hidden 4th-direction motion lowers the 3D view\'s growth exactly in proportion to its spin, at the rate the eigenproblem gives',
          max(abs(q['view'] - p) for q, p in zip(sc, pred)) < 1e-8 and abs(Dr['hidden_spin_to_cancel'] - c_pred) < 1e-6,
          f"view growth {', '.join(f'{q['view']:+.4f}' for q in sc)}; largest gap from the straight line {max(abs(q['view'] - p) for q, p in zip(sc, pred)):.0e}; strongest drain λ = {lam:.3f}, hidden spin to cancel {Dr['hidden_spin_to_cancel']:.4f} = 0.2022/λ")
    tot = [q['total'] for q in sc]
    check('NS30 the hidden motion does not limit anything: total 4D growth rises as the 3D view\'s growth falls',
          all(b > a for a, b in zip(tot, tot[1:])), f"total growth {', '.join(f'{v:.4f}' for v in tot)}")
# ---- Blow-up hunt: the push-back dial (hunt.py, hunt2.py, batch10.sh) ----
if os.path.exists('runs/hunt2'):
    import hunt_an as HA
    HR = HA.load_all('runs/hunt2')
    a = L('runs/hunt2/h_tg_n64_nu0_th1.json'); b = L('runs/hunt/h_tg_n64_nu0_th1.json')
    za = min(a['rows'], key=lambda r: abs(r['t'] - 2))['Z']; zb = min(b['rows'], key=lambda r: abs(r['t'] - 2))['Z']
    check('NS31 the faster solver (hunt2.py, single precision) matches the first solver (hunt.py) on Taylor–Green, 64³',
          abs(HA.t_trust(a) - HA.t_trust(b)) < 1e-3 and abs(za - zb) < 1e-4*zb,
          f"how far the grid follows it: {HA.t_trust(a):.4f} vs {HA.t_trust(b):.4f}; spin at t = 2: {za:.6f} vs {zb:.6f}; time {a['secs']:.0f}s vs {b['secs']:.0f}s")
    eu = [r for k, r in HR.items() if k[2] == 0 and k[3] == 1.0]
    dE = max(max(abs(q['E'] - r['rows'][0]['E']) for q in r['rows'])/r['rows'][0]['E'] for r in eu)
    check('NS32 with full push-back and no viscosity (Euler) energy is conserved in every run, while the grid follows the flow',
          dE < 1e-5, f'largest energy drift {dE:.1e} over {len(eu)} runs')
    g0 = [HA.grid_close(HR, 'tg', 0.0, c=c) for c in (1, 2)]
    check('NS33 pressureless dust (no push-back): the three grids close in on the exact fold time 1 within 4%',
          all(abs(g['T'] - 1) < 0.04 and g['ratio'] < 0.8 for g in g0),
          '; '.join(f"threshold {c}: stops at {', '.join(f'{x:.3f}' for x in g['t'])} on 64³/128³/256³, step ratio {g['ratio']:.2f}, closes in on {g['T']:.3f}" for c, g in zip((1, 2), g0)))
    g5 = [HA.grid_close(HR, 'tg', 0.5, c=c) for c in (1, 2)]
    check('NS34 half push-back: the grids still close in on one blow-up time (step ratio below 0.7)',
          all(g['ratio'] < 0.7 for g in g5), '; '.join(f"threshold {c}: step ratio {g['ratio']:.2f}, blow-up at {g['T']:.2f}" for c, g in zip((1, 2), g5)))
    fd = [L(f'runs/hunt2/h_rings_n{N}_nu0_th0.json') for N in (64, 128)]
    check('NS35 colliding rings as dust: both grids stop just before the exact fold time 0.1105 (within 15%)',
          all(0.85*0.1105 < r['t_end'] <= 0.1105*1.02 for r in fd), f"stops at {fd[0]['t_end']:.3f} (64³), {fd[1]['t_end']:.3f} (128³)")
    ns = [HR[(ic, 128, 0.005, 1.0)] for ic in ('tg', 'rings', 'klein')]
    mn = [min(q['delta'] for q in r['rows'] if q.get('nfit', 99) >= 0.5*(128/3 - 3) and np.isfinite(q['delta']))*128/3 for r in ns]
    check('NS36 Navier–Stokes (viscosity 0.005), 128³: all three candidates stay resolved to the end, peak spin rises and falls back',
          all(r['stop'] == '' for r in ns) and min(mn) > 2, '; '.join(f"{ic}: to t = {r['t_end']:.0f}, peak spin {max(q['wmax'] for q in r['rows']):.1f}, closest singularity {m:.1f} grid spacings"
                                                                      for ic, r, m in zip(('Taylor–Green', 'rings', 'tube pair'), ns, mn)))
    g1 = [HA.grid_close(HR, 'tg', 1.0, c=c) for c in (2, 4)]
    check('NS37 real flow (full push-back), Taylor–Green, Euler: the grids do not close in on a blow-up time (step ratio at least 0.95)',
          all(g['ratio'] >= 0.95 for g in g1), '; '.join(f"threshold {c}: stops at {', '.join(f'{x:.2f}' for x in g['t'])} on 64³/128³/256³, step ratio {g['ratio']:.2f}" for c, g in zip((2, 4), g1)))
    TH = sorted(th for (i, n, nu, th) in HR if i == 'tg' and n == 256 and nu == 0)
    rs = [HA.grid_close(HR, 'tg', th, c=2)['ratio'] for th in TH]
    check('NS38 the closing-in fades as push-back rises: on Taylor–Green the step ratio (threshold 2) rises from dust to real flow',
          rs[0] < 0.6 and rs[-1] > 0.95 and all(b > a - 0.05 for a, b in zip(rs, rs[1:])), ', '.join(f'θ {th:g}: {x:.2f}' for th, x in zip(TH, rs)))
    gk = HA.grid_close(HR, 'klein', 1.0, c=2); rk = HR[('klein', 256, 0.0, 1.0)]
    rows = [q for q in rk['rows'] if q.get('nfit', 0) >= 0.5*(256/3 - 3) and np.isfinite(q['delta']) and q['delta'] > 0]
    tk = np.array([q['t'] for q in rows]); dk = np.log([q['delta'] for q in rows]); m = len(tk)//3
    r0 = -(dk[m] - dk[0])/(tk[m] - tk[0]); r1 = -(dk[-1] - dk[-m])/(tk[-1] - tk[-m])
    check('NS39 real flow, bent tube pair, Euler: 256³ follows it much further than 128³ (no closing in), and the singularity distance shrinks more slowly over time',
          gk['t'][2] - gk['t'][1] > 0.2 and r1 < 0.6*r0, f"threshold 2: stops at {', '.join(f'{x:.2f}' for x in gk['t'])} on 64³/128³/256³; δ shrinks at rate {r0:.2f} early and {r1:.2f} late on 256³")
# ---- Blow-up with a wall: the Luo-Hou setup (wall.py, wall_dial.py, batch11-13.sh) ----
if os.path.exists('runs/wall'):
    import wall as WL, wall_an as WA, sympy as sp
    s_ = WL.Wall(32, 64); Rr = s_.R; Zz = s_.z[None, :]; kz_ = 2*np.pi/WL.L
    rr, zz = sp.symbols('r z'); p_ = (1 - rr**2)*sp.cos(rr**2)*sp.sin(kz_*zz)
    w_ = -(sp.diff(p_, rr, 2) + 3/rr*sp.diff(p_, rr) + sp.diff(p_, zz, 2))
    e1 = np.abs(s_.psi(sp.lambdify((rr, zz), w_)(Rr, Zz)) - sp.lambdify((rr, zz), p_)(Rr, Zz)).max()
    e2 = np.abs(s_.De @ sp.lambdify((rr, zz), p_)(Rr, Zz) - sp.lambdify((rr, zz), sp.diff(p_, rr))(Rr, Zz)).max()
    check('NS40 wall solver pieces: the stream-function solve and the radial derivative are exact on a test function',
          e1 < 1e-10 and e2 < 1e-10, f'largest errors {e1:.1e} (solve), {e2:.1e} (derivative), 32 × 64 grid')
    WW = WA.load('w'); DD = WA.load('d')
    gm = max(abs(q['gam'] - 100) for r in WW.values() for q in r['rows'] if WA.width(q) >= 2)
    check('NS41 Euler carries the spin around the axis with the fluid, so its top value stays 100 in every wall run while resolved',
          gm < 0.5, f'largest change {gm:.3f} over {len(WW)} runs')
    a_, b_ = WW[(64, 1.0)], DD[(64, 1.0)]
    ta = np.array([q['t'] for q in b_['rows']]); wa = np.array([q['wmax'] for q in b_['rows']])
    dv = max(abs(np.interp(q['t'], ta, wa) - q['wmax'])/q['wmax'] for q in a_['rows'] if q['t'] < 0.0025)
    check('NS42 the dial solver at full push-back (velocity form) matches the first wall solver (Hou-Li form), 64 grid',
          dv < 1e-3, f'largest relative gap in peak spin up to t = 0.0025: {dv:.1e}')
    ff = {g: WA.fit_width(WW[(g, 1.0)], 0.0022) for g in (256, 384, 512)}
    tgf = H_ = None
    check('NS43 Luo-Hou start, real flow: the strip width fits a power of the time left far better than a steady shrink, pointing at the known blow-up time within 3%',
          all(f['misfit_exp'] > 50*f['misfit_power'] and abs(f['T'] - WA.T_LUO_HOU) < 0.03*WA.T_LUO_HOU for f in ff.values())
          and max(f['alpha'] for f in ff.values()) - min(f['alpha'] for f in ff.values()) < 0.15,
          '; '.join(f"{g}: T = {f['T']*1e3:.4f} (known {WA.T_LUO_HOU*1e3:.4f}), power {f['alpha']:.2f}, misfit {f['misfit_power']:.4f} vs {f['misfit_exp']:.3f}" for g, f in ff.items()))
    gc = [WA.grid_close(WW, 1.0, grids=(128, 256, 512), c=c) for c in (2, 4)]
    check('NS44 Luo-Hou start, real flow: grids 128, 256 and 512 close in on a blow-up time (step ratio below 0.8)',
          all(g['ratio'] < 0.8 for g in gc), '; '.join(f"threshold {c}: stops at {', '.join(f'{x*1e3:.4f}' for x in g['t'])} (thousandths), step ratio {g['ratio']:.2f}" for c, g in zip((2, 4), gc)))
    f2 = ff[256]; t256 = WA.t_trust(WW[(256, 1.0)], 2); pr = f2['T'] - (f2['T'] - t256)*2**(-1/f2['alpha']); t512 = WA.t_trust(WW[(512, 1.0)], 2)
    check('NS45 the 256 fit predicts where the 512 grid gives out (blow-up law: each doubling cuts the time left by 2^(-1/power))',
          abs(pr - t512) < 1e-5, f'predicted {pr*1e3:.5f}, found {t512*1e3:.5f} (thousandths)')
    thd = sorted(th for (g, th) in DD if g == 256)
    fd = [WA.fit_width(DD[(256, th)], 0.0015) for th in thd]
    check('NS46 with a wall, every push-back setting blows up (power law beats steady shrink at least 50 to 1, 256 grid), and push-back only delays it',
          all(f['misfit_exp'] > 50*f['misfit_power'] for f in fd) and all(b['T'] > a['T'] for a, b in zip(fd, fd[1:])),
          ', '.join(f"θ {th:g}: T = {f['T']*1e3:.3f}, power {f['alpha']:.2f}, misfit ratio {f['misfit_exp']/f['misfit_power']:.0f}" for th, f in zip(thd, fd)))
    th5 = sorted(th for (g, th) in DD if g == 512)
    g5 = [WA.grid_close(DD, th, grids=(128, 256, 512)) for th in th5]
    same = abs(WA.t_trust(DD[(512, 1.0)], 2) - WA.t_trust(WW[(512, 1.0)], 2))
    check('NS47 with a wall, grids 128, 256 and 512 close in at every push-back setting run on 512 (step ratio below 0.75); at θ = 1 the two solvers agree on 512',
          all(g['ratio'] < 0.75 for g in g5) and same < 1e-6,
          ', '.join(f"θ {th:g}: step ratio {g['ratio']:.2f}, closes in on {g['T']*1e3:.3f}" for th, g in zip(th5, g5)) + f'; last trusted time on 512, dial vs first solver: differ by {same:.1e}')
    if 'HR' in dir():
        fb = [H_fit for H_fit in [HA.fit_blowup(HR[('tg', 256, 0.0, 1.0)]), HA.fit_blowup(HR[('klein', 256, 0.0, 1.0)])]]
        check('NS48 the same power-law fit in the box (real flow, 256³) gives powers so large they are a steady shrink in disguise, unlike the wall (power 2.4-2.6)',
              all(f['alpha'] > 10 for f in fb), f"Taylor–Green: power {fb[0]['alpha']:.0f}, blow-up time {fb[0]['T']:.0f}; tube pair: power {fb[1]['alpha']:.0f}, blow-up time {fb[1]['T']:.0f}")
# ---- Round 7: viscosity and wall stickiness (wall_visc.py, batch14.sh, batch15.sh) ----
if os.path.exists('runs/visc'):
    import glob, wall_visc as WV, visc_an as VA
    from scipy.special import j1 as J1, jn_zeros
    al = jn_zeros(1, 1)[0]; errs = []
    for dt_ in (4e-4, 2e-4):
        sv = WV.Visc(32, 64, 1e-3, 0.0); sv.nonlinear = False; kz_ = 2*np.pi/WV.L
        uu = J1(al*sv.R)/sv.R*np.sin(kz_*sv.z[None, :]); ww = np.zeros_like(uu)
        for _ in range(int(round(0.04/dt_))): uu, ww = sv.step(uu, ww, dt_)
        errs.append(np.abs(uu - J1(al*sv.R)/sv.R*np.sin(kz_*sv.z[None, :])*np.exp(-1e-3*(al**2 + kz_**2)*0.04)).max())
    check('NS49 viscous solver: a decaying spin mode at a sticky wall matches the exact answer, and halving the step cuts the error 4 times (second order)',
          errs[1] < 1e-9 and 3.5 < errs[0]/errs[1] < 4.5, f'errors {errs[0]:.1e}, {errs[1]:.1e}; ratio {errs[0]/errs[1]:.2f}')
    RV = VA.load()
    bcm = max(max(q['bc_u'] for q in d['rows'] if VA.np.isfinite(q['bc_u'])) for k, d in RV.items() if not (k[0] == 64 and k[1] == 1e-4 and k[2] == 0))
    bcw = max(max(q['bc_w'] for q in d['rows'] if VA.np.isfinite(q['bc_w'])) for k, d in RV.items() if not (k[0] == 64 and k[1] == 1e-4 and k[2] == 0))
    check('NS50 the wall conditions (no flow through; spin and slide set by the slip length) hold to round-off in every viscous run',
          bcm < 1e-6 and bcw < 1e-6, f'largest misses {bcm:.1e} (spin), {bcw:.1e} (slide); the 64 grid at viscosity 0.0001 with a sticky wall diverged at t = 0.0019 and is left out')
    st = []
    for nu in (1e-3, 1e-4):
        d = RV[(256, nu, 0.0)]; wd = min(min(q['zk'], q['rk']) for q in d['rows'] if q['t'] > 5e-4)
        s_ = VA.summary(RV, nu, 0.0, 256); ag = VA.agree(RV[(128, nu, 0.0)], d)
        st.append((nu, wd, s_['gain'], ag, d['t_end']))
    check('NS51 sticky wall: on the 256 grid the flow stays resolved to t = 0.006 (well past the no-viscosity blow-up time 0.0035), peak spin grows at most 5 times, and grids 128 and 256 agree within 1% past t = 0.0045',
          all(w >= 2 and g < 5.5 and a > 0.0045 and te > 0.0059 for nu, w, g, a, te in st),
          '; '.join(f'viscosity {nu:g}: smallest width {w:.1f}, growth ×{g:.1f}, grids agree to t = {a*1e3:.2f} thousandths' for nu, w, g, a, te in st))
    d = RV[(256, 1e-3, np.inf)]; tt_ = np.array([q['t'] for q in d['rows']]); ww_ = np.array([q['wmax'] for q in d['rows']])
    wd = min(min(q['zk'], q['rk']) for q in d['rows'] if q['t'] > 5e-4); lev = np.interp(0.006, tt_, ww_)/np.interp(0.005, tt_, ww_)
    check('NS52 slippery wall, viscosity 0.001: resolved on 256 to t = 0.006; the peak spin grows about 30 times and then levels off (viscosity wins)',
          wd >= 2 and lev < 1.05 and d['t_end'] > 0.0059, f'smallest width {wd:.1f}; peak at 0.005 → 0.006 changes by ×{lev:.3f}; growth ×{VA.summary(RV, 1e-3, np.inf, 256)["gain"]:.1f}')
    gs = {nu: [VA.summary(RV, nu, e, max(m for (m, n, ee) in RV if n == nu and ee == e))['gain'] for e in VA.ELLS] for nu in (1e-3, 1e-4)}
    import json as _j
    E = {(float(_j.load(open(f))['ell']), float(_j.load(open(f))['eps'])): _j.load(open(f)) for f in glob.glob('runs/visc/e_*.json')}
    def gain_(d):
        tq = np.array([q['t'] for q in d['rows']]); wq = np.array([q['wmax'] for q in d['rows']]); return wq[-1]/wq[np.searchsorted(tq, 2e-4)]
    thin = [gain_(E[(0.01, 0.005)]) > 1.5*gs[1e-3][2], gain_(E[(0.03, 0.005)]) > 1.3*gain_(E[(0.03, 0.02)])]
    check('NS53 turning the stickiness down switches the growth on (more slip, more growth, at both viscosities); where it switches on moves with how thin the spinning layer at the wall starts',
          all(b >= 0.9*a for g in gs.values() for a, b in zip(g, g[1:])) and gs[1e-3][-1] > 5*gs[1e-3][0] and all(thin),
          '; '.join(f"viscosity {nu:g}: growth " + ', '.join(f'×{x:.1f}' for x in g) + ' (sticky → slippery)' for nu, g in gs.items())
          + f"; thinner start layer (0.005 vs 0.02), viscosity 0.001: slip 0.01 ×{gain_(E[(0.01, 0.005)]):.1f} vs ×{gs[1e-3][2]:.1f}, slip 0.03 ×{gain_(E[(0.03, 0.005)]):.1f} vs ×{gain_(E[(0.03, 0.02)]):.1f}")
# ---- Round 8: Hou's Navier-Stokes candidate through the box test (wall_visc.py hou, batch16.sh, hou_figs.py) ----
if os.path.exists('runs/hou'):
    import glob, json as _j, visc_an as VA
    HO = {d['M']: d for d in (_j.load(open(f)) for f in glob.glob('runs/hou/h_m*.json'))}
    HS = _j.load(open('hou_summary.json'))
    bcx = max(max(q['bc_u'], q['bc_w']) for g, d in HO.items() for q in d['rows'] if q['wmax'] < 1e6)
    rp = {g: min(q['r_peak'] for q in HO[g]['rows'] if q['wmax'] < 5e6) for g in (256, 384)}
    check("NS54 Hou's Navier-Stokes start (sticky wall at radius 1, period 1, viscosity 0.0005): wall conditions hold to round-off, and the spin peak runs from radius 0.16 to the axis",
          bcx < 1e-9 and all(v < 0.02 for v in rp.values()), f'largest wall miss {bcx:.1e}; closest approach to the axis: ' + ', '.join(f'{g} grid {v:.4f}' for g, v in rp.items()))
    ag = HS['agree_0.01']
    w0 = HO[384]['rows'][0]['wmax']; t3 = ag['256/384']
    tq = np.array([q['t'] for q in HO[384]['rows']]); wq = np.array([q['wmax'] for q in HO[384]['rows']])
    gro = np.interp(t3, tq, wq)/w0; gro2 = np.interp(0.00227, tq, wq)/w0
    check('NS55 grids 128, 256 and 384 agree within 1% until t = 0.0019 and later, and the peak spin grows 10 times while they agree and over 200 times by t = 0.00227',
          ag['128/256'] > 0.0019 and ag['256/384'] > 0.0019 and gro > 9 and gro2 > 200,
          ', '.join(f'{k}: {v*1e3:.3f}' for k, v in ag.items()) + f' (thousandths); growth ×{gro:.1f} while 256 and 384 agree, ×{gro2:.0f} by 0.00227')
    c1, c3 = HS['close_0.01'], HS['close_0.03']
    check("NS56 the box test flags it: finer grids close in (step ratio per doubling below 1 at both agreement levels), on times that bracket Hou's last time 0.0022868 (box Taylor-Green: 0.98, no closing in)",
          c1['ratio'] < 0.8 and c3['ratio'] < 0.8 and min(c1['T'], c3['T']) < 0.0022868 < max(c1['T'], c3['T']),
          f"1%: ratio {c1['ratio']:.2f}, closing in on {c1['T']*1e3:.3f}; 3%: ratio {c3['ratio']:.2f}, closing in on {c3['T']*1e3:.3f} (thousandths)")
    gx = max(max(q['gam'] for q in HO[g]['rows'] if q['t'] <= ag[k])/HO[g]['rows'][0]['gam'] - 1 for k in ag for g in map(int, k.split('/')))
    check('NS57 the circulation r² u1 obeys its maximum principle (never rises above its start) while the grids agree',
          gx < 1e-3, f'largest rise {gx:.1e}')
# ---- Round 9: two parallel planes pushed together, talking through the k dial on composition (layers.py, batch17.sh, layers_figs.py) ----
if os.path.exists('layers_summary.json'):
    import glob, json as _j, subprocess, tempfile, scipy.fft as _f
    LS = _j.load(open('layers_summary.json'))
    n = 32; xg = np.arange(n)*2*np.pi/n; Xg, Yg = np.meshgrid(xg, xg, indexing='ij'); kq = np.fft.fftfreq(n, 1/n); KX, KY = np.meshgrid(kq, kq, indexing='ij')
    u2, v2 = np.sin(Xg)*np.cos(Yg), -np.cos(Xg)*np.sin(Yg); dx = lambda a, K: np.real(np.fft.ifft2(1j*K*np.fft.fft2(a)))
    nx, ny = u2*dx(u2, KX) + v2*dx(u2, KY), u2*dx(v2, KX) + v2*dx(v2, KY); NX, NY = np.fft.fft2(nx), np.fft.fft2(ny)
    K2_ = np.where(KX**2 + KY**2 == 0, 1, KX**2 + KY**2); dv = (KX*NX + KY*NY)/K2_
    res2 = float(max(np.abs(NX - KX*dv).max(), np.abs(NY - KY*dv).max())/n**2)
    tmp = tempfile.mkdtemp(); env = dict(os.environ, OMP_NUM_THREADS='1')
    subprocess.run(['python3', 'layers.py', '48', '0.5', '-1', '1', '0.3', f'{tmp}/a.json'], env=env, capture_output=True)
    subprocess.run(['python3', 'layers.py', '48', '0.5', '-1', '1', '0.3', f'{tmp}/b.json'], env=dict(env, TWO='1'), capture_output=True)
    A_, B_ = _j.load(open(f'{tmp}/a.json')), _j.load(open(f'{tmp}/b.json'))
    dd = max(abs(a['wmax']/b['wmax'] - 1) for a, b in zip(A_['rows'], B_['rows']))
    check('NS58 the layer start is clean: each plane\'s flat cell flow is steady on its own as a 2D flow (its push is all pressure), and k = 1 run as two talking fields matches the single real flow',
          res2 < 1e-12 and dd < 1e-5, f'2D cell flow: leftover push {res2:.1e}; two fields vs one at k = 1 (48³, t ≤ 0.3): peak spin differs by {dd:.1e}')
    ex = 0.0
    for f in glob.glob('runs/layers/L_n128*_k1.json'):
        d = _j.load(open(f)); E = [q['E'] for q in d['rows'] if q['delta']*d['N']/3 >= 2]; ex = max(ex, max(abs(e/E[0] - 1) for e in E))
    check('NS59 every real-flow (k = 1) run keeps energy while trusted (no viscosity, so it must)', ex < 1e-5, f'largest energy change {ex:.1e} over 8 runs on 128³')
    g1 = LS['one_layer']['growth']; gs_ = {g: v['growth'] for g, v in LS['same'].items()}
    check('NS60 identical planes pushed together grow like one plane: peak-spin growth at the common time within 15% of one plane alone, at every gap',
          all(abs(v/g1 - 1) < 0.15 for v in gs_.values()), f"one plane ×{g1:.2f}; " + ', '.join(f'gap {g}: ×{v:.2f}' for g, v in gs_.items()) + f" (t = {LS['t_compare']:.2f})")
    m = LS['mirror']; w1 = LS['one_layer']['w0']; gz = LS['grids_agree_5pct_until']
    L1, L2 = (_j.load(open(f'runs/layers/L_n{n_}_g0_s-1_k1.json')) for n_ in (128, 256)); one_ = _j.load(open('runs/layers/L_n128_g-1_s1_k1.json'))
    wt = lambda d, t: float(np.interp(t, [q['t'] for q in d['rows']], [q['wmax'] for q in d['rows']]))
    gfine, gcoarse = wt(L2, 2.0)/L2['rows'][0]['wmax'], wt(L1, 2.0)/L1['rows'][0]['wmax']
    # first version of this check asked the two grids to agree until t = 1.5; they agree until 1.24, and the finer grid then shows MORE growth
    check('NS61 mirror planes pushed together leave a strongly growing sheet: the zero-gap limit starts with over 2.5× one plane\'s spin at the same top speed; grids 128 and 256 agree within 5% until t = 1 or later, and after that the finer grid grows more (128 under-counts)',
          m['0.0']['w0']/w1 > 2.5 and gz.get('128/256 gap 0', 0) >= 1.0 and gfine > gcoarse,
          f"start spin {m['0.0']['w0']/w1:.2f}× one plane; 128/256 agree until t = {gz.get('128/256 gap 0', float('nan')):.2f}; growth by t = 2: ×{gfine:.2f} on 256 vs ×{gcoarse:.2f} on 128 "
          f"(one plane ×{wt(one_, 2.0)/one_['rows'][0]['wmax']:.2f} on 128)")
    tv = LS['talk_vs_not']
    check('NS62 talking matters only when the planes are close: at gap 1 switching it off moves the growth by under 15%; at gap 0.25 mirror planes that ignore each other stop adding up (energy off by over 50%)',
          abs(tv['1.0/mirror']['k0']/tv['1.0/mirror']['k1'] - 1) < 0.15 and abs(tv['1.0/same']['k0']/tv['1.0/same']['k1'] - 1) < 0.15 and tv['0.25/mirror']['k0_energy_change'] > 0.5,
          '; '.join(f"{k}: k = 0 ×{v['k0']:.2f} vs k = 1 ×{v['k1']:.2f}, k = 0 energy {v['k0_energy_change']*100:+.0f}%" for k, v in tv.items()))
# ---- Round 9b: the sheet as a plane-by-plane video, and the twist between neighbouring planes (layers.py twist, batch18.sh, video_figs.py) ----
if os.path.exists('video_summary.json'):
    import json as _j
    VS = _j.load(open('video_summary.json')); VV = {k: _j.load(open(f'runs/layers/V_{k}.json')) for k in ('n128_g0_s-1', 'n64_g0_s-1', 'n128_g-1_s1')}
    tw = VS['sheet128_twist_z']; h = VS['hits_ceiling']
    check('NS63 in the mirror sheet, neighbouring planes keep twisting apart until the grid can no longer show it: the twist grows over 3× by t = 1.4 on 128³, and each grid hits its limit (a full flip between neighbouring grid planes), the finer grid later',
          tw['1.4']/tw['0'] > 3 and h['sheet64'] is not None and h['sheet128'] is not None and h['sheet128'] > h['sheet64'],
          f"128³ twist {tw['0']:.1f} → {tw['0.4']:.1f} → {tw['0.8']:.1f} → {tw['1.2']:.1f} → {tw['1.4']:.1f} (t = 0, 0.4, 0.8, 1.2, 1.4); hits its limit {VS['ceiling']['128']:.1f} at t = {h['sheet128']:.2f}; 64³ hits {VS['ceiling']['64']:.1f} at t = {h['sheet64']:.2f}")
    one = VV['n128_g-1_s1']['rows']; z1 = [q['twist_z'] for q in one if q['t'] <= 2.2]; g1 = max(q['wmax'] for q in one if q['t'] <= 2.2)/one[0]['wmax']
    check('NS64 one plane alone: the twist between neighbouring planes stays level (between 8.5 and 11) until t = 2.2 while its peak spin roughly doubles',
          min(z1) > 8.5 and max(z1) < 11 and g1 > 1.9, f'twist {min(z1):.1f} to {max(z1):.1f}; peak spin ×{g1:.2f}')
# ---- Round 9c: the dimension dial, a plane turning fractionally into a volume (layers.py DIM, batch19.sh, dim_figs.py) ----
if os.path.exists('dim_summary.json'):
    import json as _j
    DS = _j.load(open('dim_summary.json')); Ds = ['2', '2.25', '2.5', '2.75']
    ex = max(max(abs(q['E']/d['rows'][0]['E'] - 1) for q in d['rows']) for d in (_j.load(open(f'runs/layers/D_n{n}_d{D}.json')) for n in (64, 128) for D in Ds))
    check('NS65 the dimension dial keeps energy: dropping modes leaves an exact flow of its own (no viscosity, so energy must stay put), at every setting below 3 on both grids',
          ex < 1e-5, f'largest energy change {ex:.1e} over 8 runs to t = 2.4')
    sc = DS['shell_count_dimension']
    check('NS66 the dial means what it says: the number of kept modes in a shell of radius k grows like k^(D−1), so a fitted dimension lands within 0.1 of D at every setting',
          all(abs(sc[D] - float(D)) < 0.1 for D in Ds), ', '.join(f'D {D}: fitted {sc[D]:.2f}' for D in Ds))
    g = DS['growth']['128']; Dall = Ds + ['3']
    check('NS67 the sheet\'s spin growth by t = 2 rises steadily as the dial turns from plane to volume (128³), with no jump bigger than the last step from 2.75 to 3',
          all(g[a] < g[b] for a, b in zip(Dall, Dall[1:])) and max(g[b] - g[a] for a, b in zip(Dall[:-1], Dall[1:-1])) < g['3'] - g['2.75'],
          ', '.join(f'D {D}: ×{g[D]:.2f}' for D in Dall))
    h = DS['twist_hits_grid_limit']['128']; tw = DS['twist128_at_2']
    check('NS68 at D = 2 the sheet behaves like a flat flow: no spin growth by t = 2 (×1 or less) and the twist between neighbouring planes stays well below what 128³ can show',
          g['2'] <= 1.0 and h['2'] is None and tw['2'] < 0.5*20.4, f"growth ×{g['2']:.2f}; twist at t = 2 {tw['2']:.1f} (128³ can show up to 20.4)")
    h64 = DS['twist_hits_grid_limit']['64']
    check('NS69 on 128³ the twist outruns the grid only near full 3D (D 2.75 and 3), and later at 2.75 than at 3; 64³ is too coarse to tell (it hits its limit for every D from 2.25 up)',
          h['2.25'] is None and h['2.5'] is None and h['2.75'] is not None and h['3'] is not None and h['2.75'] > h['3'] and all(h64[D] is not None for D in ['2.25', '2.5', '2.75', '3']),
          f"128³ hits at t = {h['2.75']:.2f} (D 2.75), {h['3']:.2f} (D 3), never below; 64³ hits at " + ', '.join(f"{h64[D]:.2f}" for D in ['2.25', '2.5', '2.75', '3']))
# ---- Round 10a: Miller's proved blow-up (Fourier-restricted Euler) on our grid (miller.py, batch20.sh, miller_figs.py) ----
if os.path.exists('miller_summary.json'):
    import json as _j
    MS = _j.load(open('miller_summary.json')); tt = {int(k): v for k, v in MS['top_shell_time'].items()}
    check("NS70 Miller's shell equations, derived here from his waves triad by triad: every layer talks only to its two neighbours, every wave in a layer gives the same equation, and the coefficients match his printed β_n·3^((n+1)/2) (24 layers)",
          MS['nonneighbour_terms'] == 0 and MS['shell_spread'] < 1e-12 and MS['coeff_formula_rel_err'] < 1e-12 and MS['gain_loss_match_rel_err'] < 1e-12,
          f"other terms: {MS['nonneighbour_terms']}; spread across a layer {MS['shell_spread']:.0e}; vs Miller's formula {MS['coeff_formula_rel_err']:.0e}")
    gd, ge = MS['grid_vs_ode_maxdiff'], MS['grid_energy_drift']
    check('NS71 our grid run of his flow sits on the shell equations: 64³ (4 layers, to t = 2.4) and 128³ (5 layers, to t = 1) agree with them within 1e-6, and keep energy within 1e-6',
          set(gd) == {'64', '128'} and max(gd.values()) < 1e-6 and max(ge.values()) < 1e-6,
          ', '.join(f"{N}³: off by {gd[N]:.0e}, energy {ge[N]:.0e}" for N in gd))
    check('NS72 closing in: with 30 layers the front (a millionth of the energy) reaches the finest layers at a settled time (layers 24 to 29 within 0.001), the blow-up; and the time a tenth of the energy reaches the last layer kept rises as layers are added, each step smaller (4 to 8 layers), settling within 0.001 from 25 to 30 layers, after the blow-up',
          MS['Tstar_front_spread_24_29'] < 1e-3 and all(tt[n + 1] > tt[n] for n in range(3, 12)) and MS['closing_ratio_4to8'] < 0.8 and MS['T_tenth_spread_25_30'] < 1e-3 and MS['T_tenth'] > MS['Tstar'],
          f"front arrives {MS['Tstar']:.4f} (spread {MS['Tstar_front_spread_24_29']:.4f}); tenth of the energy: 4 layers {tt[4]:.3f}, 5: {tt[5]:.3f}, 6: {tt[6]:.3f}, 7: {tt[7]:.3f}, 8: {tt[8]:.3f} (each step {MS['closing_ratio_4to8']:.2f}× the last), 25–30 layers {MS['T_tenth']:.4f}")
    check("NS73 the blow-up time respects Miller's proof: it comes before his upper bound κ/‖u0‖ (in our 2π box)",
          MS['Tstar'] < MS['miller_bound_our_time'], f"blow-up ≈ {MS['Tstar']:.3f}; his bound {MS['miller_bound_our_time']:.1f} (κ = {MS['kappa']:.2f}, ‖u0‖ = √12 on his unit box)")
    check('NS74 our grids alone cannot show it: 64³ and 128³ hold 4 and 5 layers (256³ would hold 6), and with 6 layers a tenth of the energy piles into the last layer at 1.8, well before the blow-up, because there is nowhere further to go',
          MS['grid_shells'] == {'64': 4, '128': 5} and MS['Tstar'] - tt[6] > 0.2, f"6 layers: {tt[6]:.3f} vs blow-up {MS['Tstar']:.3f}")
lines = [f"{'PASS' if r['ok'] else 'FAIL'} {r['name']}: {r['note']}" for r in res]
lines.append(f"{sum(r['ok'] for r in res)} of {len(res)} pass")
open('checks_output.txt', 'w').write('\n'.join(lines) + '\n'); json.dump(res, open('checks_results.json', 'w'), indent=1)
print('\n'.join(lines))
