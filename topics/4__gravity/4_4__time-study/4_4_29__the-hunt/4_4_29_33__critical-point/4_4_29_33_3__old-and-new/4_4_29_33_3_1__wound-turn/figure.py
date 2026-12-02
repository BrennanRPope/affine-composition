"""Draws figures/wt1_wound_turn.png from runs_results.json and control_results.json. Pillow only."""
import json, math
from PIL import Image, ImageDraw, ImageFont
R = {(r['d'], r['heat0']): r['rows'] for r in json.load(open('runs_results.json'))['runs']}
C = json.load(open('control_results.json'))
F = '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'; FB = '/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'
def font(s, b=False): return ImageFont.truetype(FB if b else F, s)
W, H = 2200, 900
img = Image.new('RGB', (W, H), 'white'); d = ImageDraw.Draw(img)
INK, GREY = (40, 46, 54), (120, 128, 138)
COL = {0.0: (31, 63, 115), 0.5: (214, 120, 30), 1.0: (170, 40, 40), 1.5: (150, 150, 150)}
class Ax:
    def __init__(s, x0, y0, w, h, xr, yr): s.x0, s.y0, s.w, s.h, s.xr, s.yr = x0, y0, w, h, xr, yr
    def px(s, x, y): return (s.x0 + (x - s.xr[0]) / (s.xr[1] - s.xr[0]) * s.w, s.y0 + s.h - (y - s.yr[0]) / (s.yr[1] - s.yr[0]) * s.h)
    def frame(s, xt, yt, xl, yl, title):
        d.line([(s.x0, s.y0 + s.h), (s.x0 + s.w, s.y0 + s.h)], fill=INK, width=2); d.line([(s.x0, s.y0), (s.x0, s.y0 + s.h)], fill=INK, width=2)
        for v in xt:
            x, _ = s.px(v, s.yr[0]); d.line([(x, s.y0 + s.h), (x, s.y0 + s.h + 8)], fill=INK, width=2)
            d.text((x, s.y0 + s.h + 12), str(v), font=font(22), fill=INK, anchor='ma')
        for v in yt:
            _, y = s.px(s.xr[0], v); d.line([(s.x0 - 8, y), (s.x0, y)], fill=INK, width=2)
            d.text((s.x0 - 12, y), str(v), font=font(22), fill=INK, anchor='rm')
        d.text((s.x0 + s.w / 2, s.y0 + s.h + 46), xl, font=font(23), fill=INK, anchor='ma')
        tmp = Image.new('RGBA', (s.h, 34), (255, 255, 255, 0)); ImageDraw.Draw(tmp).text((s.h / 2, 0), yl, font=font(23), fill=INK, anchor='ma')
        r = tmp.rotate(90, expand=True); img.paste(r, (int(s.x0 - 100), int(s.y0)), r)
        d.text((s.x0 - 90, s.y0 - 56), title, font=font(26, True), fill=INK)
    def line(s, xs, ys, col, w=4, dash=False):
        pts = [s.px(x, y) for x, y in zip(xs, ys)]
        if not dash: d.line(pts, fill=col, width=w); return
        for (a, b), (c, e) in zip(pts, pts[1:]):
            n = max(1, int(math.hypot(c - a, e - b) / 12))
            for i in range(0, n, 2): d.line([(a + (c - a) * i / n, b + (e - b) * i / n), (a + (c - a) * (i + 1) / n, b + (e - b) * (i + 1) / n)], fill=col, width=w)
d.text((W / 2, 20), "A pair of kept turns wound round a 96 x 96 x 8 box: the cold net holds them 16 apart, any warmth lets them meet",
       font=font(31, True), fill=INK, anchor='ma')
d.text((W / 2, 64), "Distance between the two lines (width of the band where the winding is 1), median over the 8 slices; lossless net, heat set by the start",
       font=font(24), fill=GREY, anchor='ma')
a = Ax(170, 180, 860, 520, (0, 300), (0, 26))
a.frame([0, 50, 100, 150, 200, 250, 300], [0, 4, 8, 12, 16, 20, 24], 'time', 'distance between the lines (cells)', '1. Pair 16 apart, past the 12-cell floor')
a.line([0, 300], [12, 12], GREY, w=3, dash=True); nz = [r for r in C['1.5']]; a.line([r['t'] for r in nz], [r['width'] for r in nz], (190, 190, 190), w=3, dash=True)
lab = {0.0: 'no heat: stuck', 0.5: 'heat 0.5: met at t = 80', 1.0: 'heat 1.0: met at t = 50', 1.5: 'heat 1.5: unreadable (noise)'}
for i, h in enumerate((0.0, 0.5, 1.0, 1.5)):
    rows = [r for r in R[(16, h)] if r['t'] <= 300]
    a.line([r['t'] for r in rows], [r['width'] for r in rows], COL[h], w=5 if h < 1.5 else 3)
    d.rectangle([640, 190 + 34 * i, 664, 206 + 34 * i], fill=COL[h]); d.text((674, 198 + 34 * i), lab[h], font=font(22), fill=INK, anchor='lm')
for i, (col, txt) in enumerate(((GREY, 'cold floor: 12 and up stay stuck'), ((190, 190, 190), 'no pair at all, heat 1.5: same noise'))):
    yy = 198 + 34 * (4 + i); d.line([(640, yy), (652, yy)], fill=col, width=3); d.line([(658, yy), (664, yy)], fill=col, width=3)
    d.text((674, yy), txt, font=font(22), fill=INK, anchor='lm')
b = Ax(1270, 180, 860, 520, (0, 900), (0, 52))
b.frame([0, 150, 300, 450, 600, 750, 900], [0, 12, 24, 36, 48], 'time', 'distance between the lines (cells)', '2. Balanced pair, half the box apart, heat 1.0')
rows = [r for r in R[(48, 1.0)] if r['t'] <= 900]
b.line([r['t'] for r in rows], [r['width'] for r in rows], COL[1.0], w=5)
x, y = b.px(580, 44); d.text((x, y), 'the pulls cancel at the start, yet they close in', font=font(21), fill=INK, anchor='mm')
x, y = b.px(600, 6); d.text((x + 10, y), 'met near t = 570', font=font(21), fill=COL[1.0], anchor='lm')
d.text((W / 2, 820), "Warmth unsticks the lines (the freeze of C75 is a cold-net effect), but nothing keeps an opposite pair apart: every warm pair met.",
       font=font(25, True), fill=INK, anchor='ma')
img.save('figures/wt1_wound_turn.png', optimize=True)
