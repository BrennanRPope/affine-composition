# DRAFT. Round 10a figure and summary: Miller's restricted Euler, shell equations vs our grid.
# Reads runs/miller/coeffs24.json and runs/miller/grid_n{64,128}.json; writes figures/fig24-miller-end.png, miller_summary.json.
import json, os, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from scipy.integrate import solve_ivp
import miller

C = json.load(open('runs/miller/coeffs24.json'))
A_exact = [C['coeffs'][l][0][f'{l},{l+1}'] for l in range(C['nshell'] - 1)]
A_form = lambda n: np.sqrt(0.5)*3**((n + 1)/2)/np.sqrt(1 + 0.5*0.75**n)   # Miller's beta_n 3^((n+1)/2), in our units
form_err = max(abs(-a/A_form(n) - 1) for n, a in enumerate(A_exact))
gain_err = max(abs(C['coeffs'][l + 1][0][f'{l},{l}']/(-A_exact[l]) - 1) for l in range(len(A_exact)))
other = sum(len(q) != (1 if l in (0, C['nshell'] - 1) else 2) for l, pq in enumerate(C['coeffs']) for q in pq)
spread = max(max(abs(q[k]/pq[0][k] - 1) for q in pq for k in pq[0]) for pq in C['coeffs'])

def ode(ns, T, dense=False):
    A = np.array([A_form(n) for n in range(ns)])
    def f(t, p):
        g = np.zeros(ns); g[1:] += A[:-1]*p[:-1]**2; g[:-1] -= A[:-1]*p[:-1]*p[1:]; return g
    p0 = np.zeros(ns); p0[0] = 1
    return solve_ivp(f, (0, T), p0, rtol=1e-11, atol=1e-14, method='DOP853', dense_output=dense, max_step=0.002)

def first_hold(s, n, frac=0.1):
    e = s.y[n]**2/(s.y**2).sum(0); i = np.argmax(e >= frac)
    return float(s.t[i]) if e.max() >= frac else None

# truncated systems: when does the top shell first hold 10% of the energy?
ns_list = list(range(3, 31)); top_t = {}
for ns in ns_list:
    s = ode(ns, 2.6); top_t[ns] = first_hold(s, ns - 1)
big = ode(30, 2.25); Tn = [first_hold(big, n, 1e-6) for n in range(30)]   # front: layer first holds a millionth of the energy
Tn_ok = [(n, t) for n, t in enumerate(Tn) if t is not None]
Tstar = float(Tn[29]); Tstar_spread = float(Tn[29] - Tn[24])            # blow-up: the front reaches the finest layers
late = [top_t[n] for n in range(25, 31)]; Ttenth = float(np.mean(late)); Tspread = float(max(late) - min(late))  # a tenth of the energy has gone down
d = [top_t[n + 1] - top_t[n] for n in (4, 5, 6, 7)]; ratio = float(np.mean([d[i + 1]/d[i] for i in range(3)]))

# grid vs shell equations
G = {N: json.load(open(f'runs/miller/grid_n{N}.json')) for N in (64, 128) if os.path.exists(f'runs/miller/grid_n{N}.json')}
gdiff, gE = {}, {}
for N, g in G.items():
    ns = g['shells']; s = ode(ns, g['T'], dense=True)
    gdiff[N] = max(float(np.abs(np.array(r['psi']) - s.sol(r['t'])).max()) for r in g['rows'])
    gE[N] = max(abs(r['E']/g['rows'][0]['E'] - 1) for r in g['rows'])

# Miller's proved bound on the blow-up time, put in our units: his box is [0,1]^3, so his time = ours / 2π;
# ||u0|| in L2 over his box = sqrt(mean |u0|^2) = sqrt(12) for psi_0 = 1 (6 modes, u = -2 psi sum v sin).
rs = np.linspace(1/3 + 1e-7, np.sqrt(2)/(np.sqrt(2) + 1.5) - 1e-7, 400001)
kap = 3*np.sqrt(2)/np.pi*np.min(rs/((np.sqrt(2) - (np.sqrt(2) + 1.5)*rs)*(np.sqrt(3*rs) - 1)))
bound = 2*np.pi*kap/np.sqrt(12)

summ = {'coeff_formula_rel_err': form_err, 'gain_loss_match_rel_err': gain_err, 'nonneighbour_terms': other, 'shell_spread': spread,
        'top_shell_time': top_t, 'shell_first_10pct': Tn, 'Tstar': Tstar, 'Tstar_front_spread_24_29': Tstar_spread, 'T_tenth': Ttenth, 'T_tenth_spread_25_30': Tspread, 'closing_ratio_4to8': ratio, 'grid_vs_ode_maxdiff': gdiff,
        'grid_energy_drift': gE, 'grid_shells': {N: g['shells'] for N, g in G.items()}, 'miller_bound_our_time': bound, 'kappa': kap}

# ---- figure ----
fig = plt.figure(figsize=(18, 10.5)); gs = GridSpec(2, 3, figure=fig, wspace=0.28, hspace=0.32, width_ratios=[1, 1.15, 1.15])
ax = fig.add_subplot(gs[0, 0], projection='3d')
cols = plt.cm.plasma(np.linspace(0, 0.85, 6))
for n in range(6):
    K = np.array(miller.shell(n), float); K = np.vstack([K, -K])
    ax.scatter(K[:, 0], K[:, 1], K[:, 2], color=cols[n], s=18, label=f'layer {n}' + (' (64³ holds 0–3)' if n == 3 else ' (128³ holds 0–4)' if n == 4 else ' (256³ holds 0–5)' if n == 5 else ''))
ax.plot([-90, 90], [-90, 90], [-90, 90], color='0.6', lw=0.8, ls=':')
ax.set_title("Miller's waves: a few per layer,\nhugging the (1,1,1) diagonal, doubling in size", fontsize=10)
ax.set_xlabel('kx', fontsize=8); ax.set_ylabel('ky', fontsize=8); ax.set_zlabel('kz', fontsize=8); ax.tick_params(labelsize=7); ax.legend(fontsize=7, loc='upper left')
ax = fig.add_subplot(gs[0, 1:])
s = ode(30, 2.25, dense=True); tg = np.linspace(0, 2.25, 900); P = s.sol(tg); e = P**2/(P**2).sum(0)
im = ax.imshow(np.log10(np.maximum(e, 1e-12)), origin='lower', aspect='auto', extent=(0, 2.25, -0.5, 29.5), cmap='magma', vmin=-8, vmax=0)
ax.plot([t for _, t in Tn_ok], [n for n, _ in Tn_ok], 'c.', ms=4, label='front: layer first holds a millionth of the energy')
ax.axvline(Tstar, color='c', ls='--', lw=1); ax.text(Tstar - 0.02, 27, f'blow-up ≈ {Tstar:.2f}: the front reaches the finest layers', color='c', ha='right', fontsize=9)
ax.set_xlabel('time'); ax.set_ylabel('layer (each one twice as fine)'); ax.set_title('the shell equations with 30 layers: energy runs down the layers, faster and faster, and reaches the bottom in finite time', fontsize=10)
cb = fig.colorbar(im, ax=ax, pad=0.01); cb.set_label('log10 share of the energy', fontsize=8); ax.legend(fontsize=8, loc='lower right')
ax = fig.add_subplot(gs[1, 0])
for N, g in G.items():
    t = [r['t'] for r in g['rows']]; ps = np.array([r['psi'] for r in g['rows']])
    so = ode(g['shells'], g['T'], dense=True); tt_ = np.linspace(0, g['T'], 400)
    for n in range(g['shells']):
        ax.plot(t[::3], ps[::3, n], 'o' if N == 128 else 'x', ms=3.5, mfc='none', color=cols[n])
        ax.plot(tt_, so.sol(tt_)[n], color=cols[n], lw=1, ls=':' if N == 128 else '-', label=f'layer {n}' if N == 64 else None)
ax.set_xlim(0, 2.4); ax.set_xlabel('time'); ax.set_ylabel('layer amplitude ψ')
ax.set_title('our grid sits on the shell equations\n× 64³ (to t = 2.4) on solid lines (4 layers); o 128³ (to t = 1) on dotted (5)', fontsize=10); ax.legend(fontsize=7, ncol=2)
ax = fig.add_subplot(gs[1, 1])
x = [n for n in ns_list if top_t[n] is not None]; ax.plot(x, [top_t[n] for n in x], 'o-', color='#08519c', ms=4)
for n, lab in ((4, '64³'), (5, '128³'), (6, '256³'), (7, '512³')):
    ax.annotate(lab, (n, top_t[n]), textcoords='offset points', xytext=(6, -12), fontsize=8)
ax.axhline(Ttenth, color='c', ls='--', lw=1, label=f'with endless layers: {Ttenth:.2f}'); ax.axhline(Tstar, color='0.5', ls=':', lw=1, label=f'blow-up {Tstar:.2f} (front arrives)')
ax.set_xlabel('layers kept'); ax.set_ylabel('time a tenth of the energy reaches the last layer'); ax.set_title('closing in: each grid doubling adds one layer,\nand the time settles as layers are added', fontsize=10); ax.legend(fontsize=8)
ax = fig.add_subplot(gs[1, 2]); ax.axis('off')
txt = (f"What this shows (DRAFT)\n\n"
       f"• Shell equations derived here from the waves, triad by triad,\n  match Miller's printed ones to {form_err:.0e} (24 layers);\n  every layer talks only to its two neighbours.\n\n"
       f"• Our grid run of his flow matches those equations to\n  {max(gdiff.values()) if gdiff else float('nan'):.0e}, with energy kept to {max(gE.values()) if gE else float('nan'):.0e}.\n\n"
       f"• With 30 layers the front reaches the finest layers at t ≈ {Tstar:.2f}\n  (the blow-up); a tenth of the energy has gone down by {Ttenth:.2f}.\n  Miller's proof says before t = {bound:.0f} (in our units); it is loose.\n\n"
       f"• Our grids hold 4 (64³), 5 (128³), 6 (256³) layers, so\n  they show the start of the run-down, not the blow-up itself.\n  That is the end of the map we can trust: the shell equations.")
ax.text(0, 1, txt, va='top', fontsize=9.5, family='DejaVu Sans')
fig.text(0.01, 0.005, "DRAFT · Miller (2023), Fourier-restricted Euler, arXiv 2307.03434, in our 2π box. Start: all energy in layer 0 (ψ0 = 1). "
         "Layer n keeps the permutations of Miller's wave(s); each wave moves only along (1,1,1) with its part along the wave removed.", fontsize=7.5, color='0.35')
plt.savefig('figures/fig24-miller-end.png', dpi=105, bbox_inches='tight'); plt.close()
json.dump(summ, open('miller_summary.json', 'w'), indent=1); print(json.dumps({k: v for k, v in summ.items() if k not in ('top_shell_time', 'shell_first_10pct')}, indent=1))
print('top', {k: round(v, 4) for k, v in top_t.items() if v}); print('Tn', [round(t, 4) if t else None for t in Tn])
