"""Draws figures/st1_swapping_threads.png from the runs' saved results. Pillow only."""
import json, math
from PIL import Image, ImageDraw, ImageFont
def load(fn): return {(r['d'], r['heat0']): r['rows'] for r in json.load(open(fn))['runs']}
B = load('../runs_results.json'); S = load('runs_slide.json'); R = load('runs_roll.json'); LG = load('runs_long.json')
F = '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'; FB = '/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'
def font(s, b=False): return ImageFont.truetype(FB if b else F, s)
W, H = 2200, 1560
img = Image.new('RGB', (W, H), 'white'); d = ImageDraw.Draw(img)
INK, GREY = (40, 46, 54), (120, 128, 138)
CB, CS, CR = (130, 136, 146), (31, 100, 170), (200, 90, 30)       # baseline, sliding, rolling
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
    def line(s, rows, key, col, w=5, tmax=None):
        rows = [r for r in rows if tmax is None or r['t'] <= tmax]
        d.line([s.px(r['t'], key(r)) for r in rows], fill=col, width=w)
def legend(x, y, items):
    for i, (c, t) in enumerate(items):
        d.rectangle([x, y + 34 * i, x + 24, y + 16 + 34 * i], fill=c); d.text((x + 34, y + 8 + 34 * i), t, font=font(22), fill=INK, anchor='lm')
d.text((W / 2, 20), "Tangles that gain and lose threads as they move: rolling drags, sliding barely matters, and every pair still meets",
       font=font(31, True), fill=INK, anchor='ma')
d.text((W / 2, 64), "Pair of kept turns wound round a 96 x 96 x 8 lossless box (4.4.29.33.3.1); a thread is a link with its sync cut; when threads form and break is a hand-added rule",
       font=font(23), fill=GREY, anchor='ma')
# 1. the rule, drawn
d.text((80, 124), "1. The rule (hand-added): a core picks up the 4 links round it", font=font(26, True), fill=INK)
cell = 46
def sketch(ox, oy, label, trail):
    d.text((ox, oy - 8), label, font=font(22, True), fill=INK, anchor='lb')
    for i in range(9):
        for j in range(5):
            x, y = ox + i * cell, oy + j * cell; d.ellipse([x - 4, y - 4, x + 4, y + 4], fill=(170, 176, 186))
    for i in range(8):
        for j in range(5): d.line([(ox + i * cell, oy + j * cell), (ox + (i + 1) * cell, oy + j * cell)], fill=(215, 219, 225), width=2)
    for i in range(9):
        for j in range(4): d.line([(ox + i * cell, oy + j * cell), (ox + i * cell, oy + (j + 1) * cell)], fill=(215, 219, 225), width=2)
    def ringl(i, j, col, w):
        a, b = (ox + i * cell, oy + j * cell), (ox + (i + 1) * cell, oy + (j + 1) * cell)
        for p, q in (((a[0], a[1]), (b[0], a[1])), ((a[0], b[1]), (b[0], b[1])), ((a[0], a[1]), (a[0], b[1])), ((b[0], a[1]), (b[0], b[1]))):
            d.line([p, q], fill=col, width=w)
    for i in trail: ringl(i, 2, (240, 180, 130) if trail is not None else CS, 7)
    x, y = ox + 6 * cell, oy + 2 * cell; d.rectangle([x + 6, y + 6, x + cell - 6, y + cell - 6], fill=(60, 60, 60))
    ringl(6, 2, CR if trail else CS, 8)
    d.line([(ox + 1 * cell, oy + 5.6 * cell), (ox + 7 * cell, oy + 5.6 * cell)], fill=GREY, width=3)
    d.polygon([(ox + 7 * cell, oy + 5.6 * cell), (ox + 7 * cell - 14, oy + 5.6 * cell - 8), (ox + 7 * cell - 14, oy + 5.6 * cell + 8)], fill=GREY)
    d.text((ox + 4 * cell, oy + 5.9 * cell), 'core moving right', font=font(20), fill=GREY, anchor='ma')
sketch(120, 230, "sliding: threads move as a block", [])
sketch(620, 230, "rolling: picked up ahead, dropped behind", [5])
for i, t in enumerate(("A thread is a link that carries no sync (the axioms, C98). The axioms say meetings make threads",
                       "and outside trades break them, but a clock net has no records, so which links are threads",
                       "at each moment is a rule put in by hand.")):
    d.text((80, 550 + 28 * i), t, font=font(20), fill=GREY)
# 2. 16 apart
a = Ax(1270, 190, 830, 380, (0, 300), (0, 18))
a.frame([0, 50, 100, 150, 200, 250, 300], [0, 4, 8, 12, 16], 'time', 'distance between the lines', '2. Pair 16 apart, heat 1.0')
for rows, c in ((B[(16, 1.0)], CB), (S[(16, 1.0)], CS), (R[(16, 1.0)], CR)): a.line(rows, lambda r: r['width'], c, tmax=300)
legend(1800, 210, ((CB, 'no threads: met at 50'), (CS, 'sliding: met at 80'), (CR, 'rolling: met at 120')))
# 3. balanced
b = Ax(200, 800, 830, 500, (0, 1700), (0, 52))
b.frame([0, 300, 600, 900, 1200, 1500], [0, 12, 24, 36, 48], 'time', 'distance between the lines', '3. Balanced pair, half the box apart, heat 1.0')
for rows, c in ((B[(48, 1.0)], CB), (S[(48, 1.0)], CS), (LG[(48, 1.0)], CR)): b.line(rows, lambda r: r['width'], c, tmax=1700)
legend(700, 820, ((CB, 'no threads: met near 570'), (CS, 'sliding: met near 580'), (CR, 'rolling: met near 1 500')))
# 4. threads per core face
c4 = Ax(1270, 800, 830, 500, (0, 1600), (0, 14))
c4.frame([0, 400, 800, 1200, 1600], [0, 4, 8, 12], 'time', 'threads per pierced face', '4. Threads each tangle carries, while the pair lives')
for rows, c in ((S[(48, 1.0)], CS), (LG[(48, 1.0)], CR)):
    tm = next(r['t'] for r in rows if r['paired'] < 0.5)
    c4.line([r for r in rows if r['cores'] > 0 and r['t'] < tm], lambda r: r['threads'] / r['cores'], c, w=3)
x, y = c4.px(800, 13.0); d.text((x, y), 'rolling: about 8 while the pair lives (its trail), wandering by about 1', font=font(21), fill=CR, anchor='mm')
x, y = c4.px(400, 1.0); d.text((x, y), 'sliding: about 4, the ring itself', font=font(21), fill=CS, anchor='mm')
d.text((W / 2, 1450), "Rolling makes each tangle drag a trail of cut links, which holds it back: the pairs live 2 to 3 times longer. But nothing stops the pull between them,",
       font=font(24, True), fill=INK, anchor='ma')
d.text((W / 2, 1488), "so every pair still meets. The rule also leaks energy (rolling: 6% over 3 000 time units), so the warm net slowly cools.",
       font=font(24, True), fill=INK, anchor='ma')
img.save('figures/st1_swapping_threads.png', optimize=True)
