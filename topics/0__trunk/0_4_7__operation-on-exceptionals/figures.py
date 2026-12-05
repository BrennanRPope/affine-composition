"""Figures for 0.4.7, drawn with Pillow (no matplotlib). Imports checks.py for its numbers.

python3 figures.py  ->  figures/1-magic-square-map.png ... figures/6-e8-by-stacking.png
"""
import contextlib
import io
import os

import numpy as np
from PIL import Image, ImageDraw, ImageFont

with contextlib.redirect_stdout(io.StringIO()):
    import checks as C
    import checks_e8 as C8

FD = "/usr/share/fonts/truetype/dejavu/"
F = lambda s, b=False: ImageFont.truetype(FD + ("DejaVuSans-Bold.ttf" if b else "DejaVuSans.ttf"), s)
os.makedirs("figures", exist_ok=True)
INK, GREY, GREEN, AMBER, RED, BLUE, PALE = "#222222", "#888888", "#2e8b57", "#d99a22", "#c0392b", "#2f6db5", "#f4f4f4"


def canvas(w, h, title, sub=""):
    im = Image.new("RGB", (w, h), "white")
    d = ImageDraw.Draw(im)
    d.text((24, 16), title, fill=INK, font=F(26, True))
    if sub:
        d.text((24, 52), sub, fill=GREY, font=F(17))
    return im, d


def ctext(d, xy, s, f, fill=INK):
    x, y = xy
    w = d.textlength(s, font=f)
    d.text((x - w / 2, y), s, fill=fill, font=f)


# 1. the magic square, coloured by how the law reached each cell
names = [["so(3)", "su(3)", "sp(3)", "F4"], ["sl3(R)", "sl3(C)", "su*(6)", "E6"],
         ["C3", "A5", "D6", "E7"], ["F4", "E6", "E7", "E8"]]
dims = C.want
im, d = canvas(1100, 860, "Where the law reaches on the Freudenthal-Tits magic square",
               "columns: the law's own ladder R, C, H, O;  rows: what the matrices' symmetries do")
x0, y0, cw, ch = 250, 160, 200, 120
for j, lab in enumerate(["R", "C", "H", "O"]):
    ctext(d, (x0 + cw * j + cw / 2, y0 - 50), lab, F(26, True))
lad = ["groups", "groups", "groups", "partly"]
for j, s in enumerate(lad):
    ctext(d, (x0 + cw * j + cw / 2, y0 - 22), f"1x1 law {s}", F(14), GREEN if s == "groups" else AMBER)
rowlab = [("turns", "fix the identity"), ("wall keepers", "keep N(m) = 0"),
          ("conformal", "add the law's undo"), ("stacked", "law on J + law on a line")]
for i in range(4):
    d.text((24, y0 + ch * i + 34), rowlab[i][0], fill=INK, font=F(20, True))
    d.text((24, y0 + ch * i + 62), rowlab[i][1], fill=GREY, font=F(15))
    for j in range(4):
        col = [GREEN, GREEN, GREEN, BLUE][i]
        r = [x0 + cw * j + 6, y0 + ch * i + 6, x0 + cw * (j + 1) - 6, y0 + ch * (i + 1) - 6]
        d.rounded_rectangle(r, 14, fill=col)
        ctext(d, (r[0] + (cw - 12) / 2, r[1] + 22), names[i][j], F(24, True), "white")
        ctext(d, (r[0] + (cw - 12) / 2, r[1] + 58), f"dim {dims[i][j]}", F(17), "white")

ky = y0 + ch * 4 + 30
for k, (col, s) in enumerate([(GREEN, "computed here from the law: its wall (D1-D4) and its moves plus its undo (G3)"),
                              (BLUE, "round 2: the law stacked twice, closed by Jacobi (checks_e8 H5-H7)")]):
    d.rounded_rectangle([x0 - 220, ky + 34 * k, x0 - 190, ky + 34 * k + 24], 6, fill=col)
    d.text((x0 - 178, ky + 34 * k + 2), s, fill=INK, font=F(17))
im.save("figures/1-magic-square-map.png")

# 2. where the law groups, level by level
im, d = canvas(1100, 620, "Where the law still groups", "size of the miss a o (b o c) - (a o b) o c, random values, k = 0.7")
levels = ["1x1 (number dial)", "3x3, any three values", "3x3, powers of one value", "3x3, one frame (diagonal)"]
miss = np.zeros((4, 4))
for j, n in enumerate((1, 2, 4, 8)):
    u = C.rng.normal(size=(3, n))
    if n == 1:
        miss[0, j] = 0.0
    else:
        def cd(p, q):
            return p + q + C.K * C.cd_mult(p, q)
        miss[0, j] = np.abs(cd(cd(u[0], u[1]), u[2]) - cd(u[0], cd(u[1], u[2]))).max()
    miss[1, j] = C.misses[n]
    J = C.ALB[n]
    p = C.rng.normal(size=J["d"]); p2 = C.jp(J, p, p); p3 = C.jp(J, p2, p)
    miss[2, j] = np.abs(C.circ(J, C.circ(J, p, p2), p3) - C.circ(J, p, C.circ(J, p2, p3))).max()
    miss[3, j] = 0.0
x0, y0, cw, ch = 330, 130, 180, 90
for j, lab in enumerate(["R", "C", "H", "O"]):
    ctext(d, (x0 + cw * j + cw / 2, y0 - 36), lab, F(24, True))
for i in range(4):
    d.text((24, y0 + ch * i + 30), levels[i], fill=INK, font=F(18))
    for j in range(4):
        m = miss[i, j]
        ok = m < 1e-8
        r = [x0 + cw * j + 5, y0 + ch * i + 5, x0 + cw * (j + 1) - 5, y0 + ch * (i + 1) - 5]
        d.rounded_rectangle(r, 12, fill=GREEN if ok else RED)
        ctext(d, (r[0] + (cw - 10) / 2, r[1] + 16), "groups" if ok else "misses", F(19, True), "white")
        ctext(d, (r[0] + (cw - 10) / 2, r[1] + 46), "0" if ok else f"{m:.2f}", F(15), "white")
d.text((24, y0 + ch * 4 + 24), "1x1 O: the miss is k^2 x the associator (pq)r - p(qr), the object G2 keeps (E2).", fill=INK, font=F(17))
d.text((24, y0 + ch * 4 + 52), "3x3: the miss is k^2 [L_c, L_a] b, and [L_c, L_a] is a derivation: an F4 turn applied to b (B3, B4).", fill=INK, font=F(17))
im.save("figures/2-where-the-law-groups.png")

# 3. the wall: N(1 + kX) for three random Albert values
im, d = canvas(1100, 640, "The wall on the Albert algebra is three sheets",
               "N(1 + kX) is a cubic in k with three real roots k = -1/lambda (the eigenvalues of X)")
px0, py0, pw, ph = 90, 110, 960, 440
KM = 5.0
ks = np.linspace(-KM, KM, 800)
cols = [BLUE, RED, GREEN]
rr = np.random.default_rng(7)
d.line([px0, py0 + ph / 2, px0 + pw, py0 + ph / 2], fill=GREY, width=2)
d.line([px0 + pw / 2, py0, px0 + pw / 2, py0 + ph], fill="#cccccc", width=1)
picked = []
while len(picked) < 3:                    # values whose three wall settings all fit on the plot
    X = rr.normal(size=27) * 0.3
    X2 = C.jp(C.A, X, X)
    coef = [C.norm(C.A, X), ((X @ C.A["tr"])**2 - X2 @ C.A["tr"]) / 2, X @ C.A["tr"], 1.0]
    if np.all(np.abs(np.roots(coef)) < KM - 0.3):
        picked.append(coef)
for c, coef in zip(cols, picked):
    vals = np.arcsinh(3 * np.polyval(coef, ks)) / np.arcsinh(3 * 40)      # squashed, sign kept
    pts = [(px0 + (k + KM) / (2 * KM) * pw, py0 + ph / 2 - v * ph / 2) for k, v in zip(ks, vals)]
    d.line(pts, fill=c, width=3)
    for rt in np.roots(coef).real:
        xx = px0 + (rt + KM) / (2 * KM) * pw
        d.ellipse([xx - 7, py0 + ph / 2 - 7, xx + 7, py0 + ph / 2 + 7], outline=c, width=3)
for k in range(-5, 6):
    ctext(d, (px0 + (k + KM) / (2 * KM) * pw, py0 + ph + 8), f"{k}", F(15), GREY)
d.text((px0 + pw + 12, py0 + ph / 2 - 10), "k", fill=GREY, font=F(15, True))
d.text((px0 + 4, py0), "N(1 + kX), squashed", fill=GREY, font=F(15))
d.text((px0, py0 + ph + 40), "Each value X hits the wall at three dial settings, never fewer: Albert matrices have three real eigenvalues (C2).",
       fill=INK, font=F(17))
d.text((px0, py0 + ph + 64), "Same shape as the matrix level (det(I + kA) = 0), with N, Freudenthal's cubic norm, in place of det.", fill=INK, font=F(17))
im.save("figures/3-wall-three-sheets.png")

# 4. compact turns vs boosts: the wall keepers' real forms
im, d = canvas(1100, 680, "Turns and boosts: what keeps the wall", "bar = dimension; dark = compact (turns), light = noncompact (boosts)")
rows = [("2x2 R", 1, 2, "so(1,2)"), ("2x2 C", 3, 3, "so(1,3)"), ("2x2 H", 10, 5, "so(1,5)"), ("2x2 O", 36, 9, "so(1,9)")]
rows += [(f"3x3 {C.NAME[n]}", C.CHAR[n][1], C.CHAR[n][0], ["sl3(R)", "sl3(C)", "su*(6)", "E6(-26)"][i]) for i, n in enumerate((1, 2, 4, 8))]
bx, by, sc = 200, 100, 7.0
for i, (lab, comp, nonc, nm) in enumerate(rows):
    y = by + i * 58 + (14 if i >= 4 else 0)
    d.text((24, y + 8), lab, fill=INK, font=F(18, True))
    d.rectangle([bx, y, bx + comp * sc, y + 40], fill=BLUE)
    d.rectangle([bx + comp * sc, y, bx + (comp + nonc) * sc, y + 40], fill="#9fc0e6")
    d.text((bx + (comp + nonc) * sc + 12, y + 8), f"{nm}:  {comp} turns + {nonc} boosts", fill=INK, font=F(17))
d.text((24, by + 8 * 58 + 28), "Boosts on the 3x3 level are the law's own multiplications x -> a.x with tr a = 0 (D6);", fill=INK, font=F(17))
d.text((24, by + 8 * 58 + 52), "the law's lift 1 + k L_a misses the wall's symmetry, exp(k L_a) keeps it (D7). F4 is the 52 turns.", fill=INK, font=F(17))
im.save("figures/4-turns-and-boosts.png")

# 5. what E7 adds: the conformal count
im, d = canvas(1100, 470, "The law's undo is the piece E7 needs",
               "conformal algebra = translations + structure (slope) + inversions  (Kantor-Koecher-Tits)")
cases = [("line R: sl2", 1, 1, 1), ("2x2 O: so(10,2)", 10, 46, 10), ("Albert: E7", 27, 79, 27)]
for i, (lab, t, s, inv) in enumerate(cases):
    y = 120 + i * 100
    d.text((24, y + 10), lab, fill=INK, font=F(19, True))
    x, sc = 280, 5.4
    for w, col, txt in [(t, GREEN, f"b: {t}"), (s, "#5fae7f", f"m: {s}"), (inv, AMBER, f"undo: {inv}")]:
        d.rectangle([x, y, x + max(w * sc, 110), y + 44], fill=col)
        d.text((x + 6, y + 50), txt, fill=INK, font=F(15))
        x += max(w * sc, 110) + 4
d.text((24, 420), "Green: y = mx + b (intercept b = translations, slope m = structure). Amber: the law's undo, a -> -a/(1 + ka) (G3).",
       fill=INK, font=F(17))
im.save("figures/5-what-e7-adds.png")
print("wrote figures/1-6")

# 6. E8 by stacking the law twice
im, d = canvas(1200, 760, "E8 by stacking the law twice",
               "the law's moves on J act on the wall's cubic polynomials (56); the law on a line acts on 2; Jacobi joins them")
bx = [(60, "the law's moves on J", "shift, multiply, undo", "E7", "133", GREEN),
      (420, "the law on a line", "shift, multiply, undo", "sl2", "3", GREEN),
      (780, "cubic polynomials x 2", "1, <a,x>, <b,x#>, N(x)", "56 x 2", "112", BLUE)]
for x, t1, t2, nm, dm, col in bx:
    d.rounded_rectangle([x, 110, x + 340, 300], 18, fill=col)
    ctext(d, (x + 170, 124), t1, F(20, True), "white")
    ctext(d, (x + 170, 154), t2, F(16), "white")
    ctext(d, (x + 170, 196), nm, F(40, True), "white")
    ctext(d, (x + 170, 252), "dim " + dm, F(18), "white")
for x in (400, 760):
    ctext(d, (x + 10, 180), "+", F(44, True))
ctext(d, (600, 320), "= 248 = E8(-24): Jacobi holds to 1e-14, invariant form 112 noncompact, 136 compact", F(19, True))
# the series
y = 400
d.text((60, y), "Same stack down the column of number systems (each a pass):", fill=INK, font=F(19, True))
rows = [("R, N = x^3", "4", "sl2", "G2", 14, 2), ("h3(R)", "14", "sp6", "F4", 52, 4), ("h3(C)", "20", "su(3,3)", "E6", 78, 2),
        ("h3(H)", "32", "so*(12)", "E7", 133, -5), ("h3(O)", "56", "E7", "E8", 248, -24)]
hd = ["values J", "cubic polys", "law's moves on J", "stacked", "dim", "nc - c"]
xs = [60, 240, 420, 640, 800, 920]
for x, h in zip(xs, hd):
    d.text((x, y + 40), h, fill=GREY, font=F(16))
for i, r in enumerate(rows):
    yy = y + 72 + 34 * i
    for x, v in zip(xs, r):
        d.text((x, yy), str(v), fill=BLUE if v == r[3] else INK, font=F(18, v == r[3]))
yy = y + 72 + 34 * 5 + 16
d.text((60, yy), "Control: the law on a line acting on binary quintics (6 x 2) has no Jacobi solution "
       f"(best miss {C8.ok_quintic[0]:.2f}): the closure is not automatic.", fill=RED, font=F(17))
im.save("figures/6-e8-by-stacking.png")
