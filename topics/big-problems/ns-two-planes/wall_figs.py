"""DRAFT. Pictures for the wall runs: python3 wall_figs.py -> figures/fig17, fig18 (and wall_summary.json)"""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import wall_an as A, hunt_an as H

W = A.load('w'); D = A.load('d')
col = {64: '#c6dbef', 128: '#9ecae1', 256: '#4292c6', 384: '#2171b5', 512: '#08306b'}
TH = sorted({th for (g, th) in D})
summ = {'real_flow': {}, 'dial': {}}

# ---------- figure 17: the proved blow-up, seen by the same test ----------
fig, axs = plt.subplots(1, 3, figsize=(16, 4.8))
ax = axs[0]
for g in sorted(g for g, th in W):
    r = W[(g, 1.0)]; rows = [q for q in r['rows'] if np.isfinite(A.width(q)) and q['t'] > 5e-4]
    t = np.array([q['t'] for q in rows]); w = np.array([A.width(q) for q in rows])
    ax.semilogy(t*1e3, w, color=col[g], label=f'{g} × {2*g}')
f = A.fit_width(W[(512, 1.0)], 0.0022); summ['real_flow']['fit512'] = f
tt = np.linspace(2.2e-3, f['t_end'], 100)
r = W[(512, 1.0)]; rows = [q for q in r['rows'] if q['t'] > 0.0022 and np.isfinite(A.width(q)) and A.width(q) > 2]
t0 = np.array([q['t'] for q in rows]); w0 = np.array([A.width(q) for q in rows])
amp = np.exp(np.mean(np.log(w0) - f['alpha']*np.log(f['T'] - t0)))
tl = np.linspace(2.2e-3, f['T']*0.9999, 300)
ax.semilogy(tl*1e3, amp*(f['T'] - tl)**f['alpha'], 'k--', lw=1, label=f"fit: (T − t)^{f['alpha']:.2f}, T = {f['T']*1e3:.3f}")
ax.axvline(A.T_LUO_HOU*1e3, color='#c0392b', ls=':', label=f'Luo–Hou blow-up time {A.T_LUO_HOU*1e3:.4f}')
ax.axhline(2, color='0.5', lw=0.6); ax.text(0.45, 1.5, 'below 2: past what the grid can follow', fontsize=7.5, color='0.4')
ax.set_ylim(0.5, 60); ax.set_xlabel('time (thousandths)'); ax.set_ylabel('strip width × usable spectrum')
ax.set_title('Luo–Hou start, real flow: the strip width\nfalls to zero like a power of the time left', fontsize=10); ax.legend(fontsize=7, loc='upper left')

ax = axs[1]
gs = sorted(g for g, th in W)
for c, mk in ((2, 'o'), (4, 's')):
    ts = [A.t_trust(W[(g, 1.0)], c) for g in gs]
    ax.plot(gs, np.array(ts)*1e3, mk + '-', color='#2171b5' if c == 2 else '#6baed6', label=f'last trusted time (threshold {c})')
    summ['real_flow'][f't_trust_c{c}'] = dict(zip(map(str, gs), ts))
g2 = A.grid_close(W, 1.0, grids=(128, 256, 512)); summ['real_flow']['close_128_256_512'] = g2
f256 = A.fit_width(W[(256, 1.0)], 0.0022)
pred = f256['T'] - (f256['T'] - A.t_trust(W[(256, 1.0)], 2))*2**(-1/f256['alpha'])
summ['real_flow']['predicted_512_from_256'] = pred
ax.plot([512], [pred*1e3], marker='x', ms=12, mew=2, color='#c0392b', ls='none', label=f'512 predicted from the 256 fit: {pred*1e3:.4f}')
ax.axhline(A.T_LUO_HOU*1e3, color='#c0392b', ls=':'); ax.text(70, A.T_LUO_HOU*1e3 - 0.03, 'Luo–Hou blow-up time', fontsize=7.5, color='#c0392b')
ax.set_xscale('log', base=2); ax.set_xticks(gs); ax.set_xticklabels([str(g) for g in gs])
ax.set_xlabel('points across the radius (twice as many along the axis)'); ax.set_ylabel('time (thousandths)')
ax.set_title(f"finer grids close in on the blow-up\n(128 → 256 → 512: step ratio {g2['ratio']:.2f})", fontsize=10); ax.legend(fontsize=7.5, loc='lower right')

ax = axs[2]
HR = H.load_all('runs/hunt2')
for lab, rows, kmax, c_ in [('Taylor–Green in the box (256³)', [q for q in HR[('tg', 256, 0.0, 1.0)]['rows'] if q.get('nfit', 0) >= 0.5*(256/3 - 3) and q['delta'] > 0], 256/3, '#7f7f7f'),
                            ('Luo–Hou with a wall (512)', [q for q in W[(512, 1.0)]['rows'] if np.isfinite(A.width(q)) and q['t'] > 5e-4], None, '#08306b')]:
    t = np.array([q['t'] for q in rows]); w = np.array([q['delta']*kmax if kmax else A.width(q) for q in rows])
    ok = w > 2; t, w = t[ok], w[ok]
    ax.semilogy((t - t[0])/(t[-1] - t[0]), w/w[0], color=c_, label=lab)
ax.set_xlabel('time, rescaled: 0 = spectrum starts to fill, 1 = grid gives out'); ax.set_ylabel('strip width ÷ its starting value')
ax.set_title('same test, two answers: steady shrink (box) vs.\na plunge that speeds up (wall)', fontsize=10); ax.legend(fontsize=7.5, loc='lower left')
fig.text(0.01, 0.01, 'DRAFT · Euler (no viscosity) in a cylinder with a wall; start from Luo and Hou (2014). Strip width = distance to the nearest complex singularity, in the direction the grid resolves worst.', fontsize=7.5, color='0.35')
plt.tight_layout(rect=(0, 0.04, 1, 1)); plt.savefig('figures/fig17-wall-blow-up.png', dpi=130); plt.close()

# ---------- figure 18: the push-back dial with a wall vs in the box ----------
fig, axs = plt.subplots(1, 3, figsize=(16, 4.8))
ax = axs[0]
fits = {}
for g in (256, 512):
    pts = []
    for th in TH:
        if (g, th) in D:
            try:
                f = A.fit_width(D[(g, th)], 0.0015); fits[(g, th)] = f; pts.append((th, f['T']))
            except Exception:
                pass
    if pts: ax.plot([p[0] for p in pts], [p[1]*1e3 for p in pts], 'o-', color=col[g], label=f'wall: blow-up time from the power-law fit ({g} grid)')
cl = []
for th in TH:
    if all((g, th) in D for g in (128, 256, 512)):
        gc = A.grid_close(D, th, grids=(128, 256, 512)); summ['dial'][f'close_theta{th}'] = gc
        if gc['ratio'] < 1: cl.append((th, gc['T']))
if cl: ax.plot([p[0] for p in cl], [p[1]*1e3 for p in cl], 's', color='#c0392b', mfc='none', ms=9, mew=2, label='wall: time the 128/256/512 grids close in on')
ax.axhline(A.T_LUO_HOU*1e3, color='#c0392b', ls=':', lw=0.8, label='Luo–Hou blow-up time (real flow)')
ax.set_xlabel('push-back θ   (0 = dust in a container;  1 = real flow)'); ax.set_ylabel('blow-up time (thousandths)')
ax.set_title('with a wall, every setting blows up;\npush-back only delays it', fontsize=10); ax.legend(fontsize=7, loc='upper left')
summ['dial']['fits'] = {f'{g} theta={th}': f for (g, th), f in fits.items()}

ax = axs[1]
for g in (256, 512):
    pts = [(th, fits[(g, th)]['alpha']) for th in TH if (g, th) in fits]
    if pts: ax.plot([p[0] for p in pts], [p[1] for p in pts], 'o-', color=col[g], label=f'{g} grid')
ax.set_xlabel('push-back θ'); ax.set_ylabel('power α in  width ~ (T − t)^α')
ax.set_title('how fast the singularity closes in\n(steeper with more push-back)', fontsize=10); ax.legend(fontsize=7.5)

ax = axs[2]
rr = []
for th in TH:
    if all((g, th) in D for g in (128, 256, 512)):
        rr.append((th, A.grid_close(D, th, grids=(128, 256, 512))['ratio']))
if rr: ax.plot([p[0] for p in rr], [p[1] for p in rr], 'o-', color='#08306b', label='wall (Luo–Hou start), grids 128/256/512')
HB = H.load_all('runs/hunt2')
tb = sorted(th for (i, n, nu, th) in HB if i == 'tg' and n == 256 and nu == 0)
ax.plot(tb, [H.grid_close(HB, 'tg', th)['ratio'] for th in tb], 'o--', color='#7f7f7f', label='box (Taylor–Green), grids 64³/128³/256³')
ax.axhline(1, color='#2e86c1', ls='--', lw=0.8); ax.text(0.01, 1.02, 'same step each time: no blow-up in reach', fontsize=7.5, color='#2e86c1')
ax.set_ylim(0, 1.4); ax.set_xlim(-0.03, 1.03); ax.set_xlabel('push-back θ'); ax.set_ylabel('(finest step) ÷ (previous step)')
ax.set_title('do the grids close in? (below 1 = yes)', fontsize=10); ax.legend(fontsize=7.5, loc='lower right')
fig.text(0.01, 0.01, 'DRAFT · Euler. With a wall the wall\'s own push is always on; θ scales only the push-back against squeezing inside the fluid.', fontsize=7.5, color='0.35')
plt.tight_layout(rect=(0, 0.04, 1, 1)); plt.savefig('figures/fig18-wall-dial.png', dpi=130); plt.close()
json.dump(summ, open('wall_summary.json', 'w'), indent=1, default=float)
print('ok')
