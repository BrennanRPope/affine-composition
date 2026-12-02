"""Draws figures/oc1_old_and_new.png from results.json, runs_results.json and the earlier runs' saved data.
Drawn with Pillow (no plotting library needed)."""
import json, math
import numpy as np
from PIL import Image, ImageDraw, ImageFont
OLD = '../../../../../6__big-problems/6_2_9__granularity-dial/6_2_9_3__particles-on-dial/6_2_9_3_1__with-momentum/runs_results.json'
old = json.load(open(OLD)); res = json.load(open('results.json')); R7 = json.load(open('runs_results.json'))
F = '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'; FB = '/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'
def font(s, b=False): return ImageFont.truetype(FB if b else F, s)
W, H = 2200, 1500
img = Image.new('RGB', (W, H), 'white'); d = ImageDraw.Draw(img)
INK, GREY, LIGHT = (40, 46, 54), (120, 128, 138), (205, 211, 219)
OLDC = [(31, 63, 115), (214, 120, 30), (170, 40, 40)]    # loss 0, 0.02, 0.2
NEWC = (30, 130, 90)

class Ax:
    def __init__(s, x0, y0, w, h, xr, yr, xlog=False, ylog=False):
        s.x0, s.y0, s.w, s.h, s.xr, s.yr, s.xlog, s.ylog = x0, y0, w, h, xr, yr, xlog, ylog
    def _f(s, v, r, log):
        if log: v, r = math.log10(v), (math.log10(r[0]), math.log10(r[1]))
        return (v - r[0]) / (r[1] - r[0])
    def px(s, x, y): return (s.x0 + s._f(x, s.xr, s.xlog) * s.w, s.y0 + s.h - s._f(y, s.yr, s.ylog) * s.h)
    def frame(s, xt, yt, xl, yl, title):
        d.line([(s.x0, s.y0 + s.h), (s.x0 + s.w, s.y0 + s.h)], fill=INK, width=2)
        d.line([(s.x0, s.y0), (s.x0, s.y0 + s.h)], fill=INK, width=2)
        for v, lab in xt:
            x, _ = s.px(v, s.yr[0]); d.line([(x, s.y0 + s.h), (x, s.y0 + s.h + 8)], fill=INK, width=2)
            d.text((x, s.y0 + s.h + 12), lab, font=font(22), fill=INK, anchor='ma')
        for v, lab in yt:
            _, y = s.px(s.xr[0], v); d.line([(s.x0 - 8, y), (s.x0, y)], fill=INK, width=2)
            d.text((s.x0 - 12, y), lab, font=font(22), fill=INK, anchor='rm')
        d.text((s.x0 + s.w / 2, s.y0 + s.h + 46), xl, font=font(23), fill=INK, anchor='ma')
        tmp = Image.new('RGBA', (s.h, 34), (255, 255, 255, 0)); ImageDraw.Draw(tmp).text((s.h / 2, 0), yl, font=font(23), fill=INK, anchor='ma')
        img.paste(tmp.rotate(90, expand=True), (int(s.x0 - 112), int(s.y0)), tmp.rotate(90, expand=True))
        d.text((s.x0 - 110, s.y0 - 62), title, font=font(26, True), fill=INK)
    def line(s, xs, ys, col, w=4, dash=False, dots=True):
        pts = [s.px(x, y) for x, y in zip(xs, ys)]
        if dash:
            for (a, b), (c, e) in zip(pts, pts[1:]):
                n = max(1, int(math.hypot(c - a, e - b) / 14))
                for i in range(0, n, 2):
                    d.line([(a + (c - a) * i / n, b + (e - b) * i / n), (a + (c - a) * (i + 1) / n, b + (e - b) * (i + 1) / n)], fill=col, width=w)
        else:
            d.line(pts, fill=col, width=w)
        if dots:
            for x, y in pts: d.ellipse([x - 7, y - 7, x + 7, y + 7], fill=col)
    def hline(s, y, col, lab=None, side='r'):
        s.line([s.xr[0], s.xr[1]], [y, y], col, w=3, dash=True, dots=False)
        if lab:
            x, yy = s.px(s.xr[1] if side == 'r' else s.xr[0], y)
            d.text((x - 6 if side == 'r' else x + 6, yy - 6), lab, font=font(21), fill=GREY, anchor='rb' if side == 'r' else 'lb')

d.text((W / 2, 22), "Earlier clock-net runs (2D, Dec 1 to 2) beside today's critical-point work (3D): one temperature axis ties them together",
       font=font(32, True), fill=INK, anchor='ma')
d.text((W / 2, 68), "Frozen and boiling were the two sides of the 2D net's own critical point; today's lossless 3D net never freezes, but no kept turn lasts there either",
       font=font(25), fill=GREY, anchor='ma')
times = old['times']
def gas(g, key): return [np.mean([old['gas'][g][s][key][str(t)] for s in old['gas'][g]]) for t in times]
labels = {'0.0': 'no loss', '0.02': 'loss 0.02', '0.2': 'loss 0.2'}
# 1. heat
a = Ax(200, 200, 820, 450, (4, 3000), (0, 1.8), xlog=True)
a.frame([(5, '5'), (50, '50'), (500, '500')], [(0, '0'), (0.5, '0.5'), (1, '1.0'), (1.5, '1.5')], 'time (log scale)',
        'heat (mean squared rate)', "1. Earlier 2D runs, read with today's thermometer")
a.hline(0.893, GREY, "2D net's critical point, 0.893")
a.hline(1.523, NEWC, "today's 2D no-shared-zero start settles at 1.523", side='l')
for g, c in zip(labels, OLDC): a.line(times, [max(h, 0) for h in gas(g, 'heat')], c)
for i, (g, c) in enumerate(zip(labels, OLDC)):
    d.rectangle([760, 300 + 34 * i, 784, 316 + 34 * i], fill=c); d.text((794, 308 + 34 * i), labels[g], font=font(22), fill=INK, anchor='lm')
# 2. counts
b = Ax(1300, 200, 820, 450, (4, 3000), (10, 12000), xlog=True, ylog=True)
b.frame([(5, '5'), (50, '50'), (500, '500')], [(10, '10'), (100, '100'), (1000, '1 000'), (10000, '10 000')], 'time (log scale)',
        'kept turns in the 225² net', '2. Their kept turns: boil, sweep, freeze')
for g, c in zip(labels, OLDC): b.line(times, gas(g, 'n'), c)
x, y = b.px(500, 7190); d.text((x, y - 14), 'no loss: about 7 200, made and unmade forever', font=font(21), fill=OLDC[0], anchor='mb')
x, y = b.px(400, 104.5); d.text((x, y - 12), 'loss 0.2: 104 stuck', font=font(21), fill=OLDC[2], anchor='mb')
x, y = b.px(400, 19.5); d.text((x, y + 12), 'loss 0.02: swept out as the heat passed 0.893, 20 stuck', font=font(21), fill=OLDC[1], anchor='ma')
# 3. persistence
c3 = Ax(200, 900, 820, 450, (0.8, 130), (0, 1.05), xlog=True)
c3.frame([(1, '1'), (5, '5'), (20, '20'), (100, '100')], [(0, '0'), (0.25, '0.25'), (0.5, '0.5'), (0.75, '0.75'), (1, '1')],
         'time after t = 300 (log scale)', 'share of kept turns still in place', "3. Today's lossless 3D net: never frozen, nothing lasts")
c3.hline(1.0, GREY, 'a frozen net would stay here')
lags = R7['lags']
for r, col, lab in ((R7['runs'][0], NEWC, 'no shared zero (heat 2.17, 0.98 of the point)'),
                    (R7['runs'][1], (120, 180, 60), 'turns over half a turn (heat 1.54, 0.70)')):
    c3.line(lags, [r[f'keep_{g}'] for g in lags], col)
    c3.hline(r['density'] / 2, col)
d.rectangle([520, 1000, 544, 1016], fill=NEWC); d.text((554, 1008), 'no shared zero (heat 2.17)', font=font(22), fill=INK, anchor='lm')
d.rectangle([520, 1034, 544, 1050], fill=(120, 180, 60)); d.text((554, 1042), 'turns over half a turn (heat 1.54)', font=font(22), fill=INK, anchor='lm')
d.text((554, 1076), 'dashed lines: chance level', font=font(21), fill=GREY, anchor='lm')
d.text((554, 1108), 'with loss 0.2: no kept turns left at all', font=font(21), fill=OLDC[2], anchor='lm')
# 4. map
m = Ax(1300, 900, 820, 450, (-0.05, 1.85), (0, 10.6))
m.frame([(0, '0'), (0.5, '0.5'), (1, '1'), (1.5, '1.5')], [], "heat ÷ that net's own critical point",
        '', '4. Every run on one axis')
x1, _ = m.px(1, 0); d.line([(x1, 900), (x1, 1350)], fill=LIGHT, width=3)
d.text((x1, 905), 'critical point', font=font(20), fill=GREY, anchor='ma')
for i, (name, xv, kind) in enumerate(res['O6']):
    y = m.y0 + 40 + i * 41; x, _ = m.px(xv, 0)
    col = OLDC[0] if kind == 'old' else NEWC
    if kind == 'old' and xv == 0: col = OLDC[2]
    d.ellipse([x - 9, y - 9, x + 9, y + 9], fill=col)
    if xv < 1.2: d.text((x + 16, y), name, font=font(20), fill=INK, anchor='lm')
    else: d.text((x - 16, y), name, font=font(20), fill=INK, anchor='rm')
d.text((W / 2, H - 40), "Panels 1, 2: saved runs of 6.2.9.3.1 (4 seeds each). Panel 3: runs.py here. Panel 4: checks.py here (O6). Critical points: 2D 0.893 (Hasenbusch 2005), "
       "3D 2.2018 (Campostrini et al. 2001), random nets measured on 4.4.29.34.2.1.", font=font(19), fill=GREY, anchor='ma')
img.save('figures/oc1_old_and_new.png')
