"""Pictures for the law's history page. Standard library only: writes SVG.

Run from this folder:  python3 figures.py
PNG copies (used by the page) were made with LibreOffice:
  soffice --headless --convert-to png --outdir figures figures/*.svg
"""
import os

OUT = "figures"
os.makedirs(OUT, exist_ok=True)

FAM = {  # lane order, colour
    "Probability, logic, measures": "#2f6fb3",
    "Money and growth":            "#3a9a5b",
    "Physics":                     "#c0392b",
    "Algebra and topology":        "#7d4fb0",
    "Entropy and information":     "#e08a2e",
    "Functional equations, analysis": "#1a8a8a",
}
LANES = list(FAM)

# (year, lane, two-line label, confirmed?)  confirmed = a source read for this page or a repo page that read it
EVENTS = [  # (year, lane, label, confirmed?, level 0-2, text anchor)
    (1654, 0, ("Pascal & Fermat", "'at least one'  k = -1"), True, 0, "start"),
    (1660, 1, ("compound growth", "(centuries old)  k = 1"), False, 0, "start"),
    (1827, 3, ("Chasles: 'homothety'", "the geometric picture"), True, 0, "start"),
    (1842, 2, ("Doppler; later 1+z", "shifts stack  k = 1"), False, 0, "start"),
    (1905, 2, ("Gullstrand lenses", "k = -gap (date unchecked)"), False, 1, "start"),
    (1943, 3, ("Perlis 1942, Jacobson 1945", "circle composition  k = ±1"), False, 1, "start"),
    (1946, 3, ("Bochner: formal groups", "x+y+xy is one"), False, 2, "start"),
    (1948, 5, ("Aczel: associativity", "law = addition in disguise"), True, 0, "start"),
    (1959, 5, ("Golab & Schinzel", "solution: the lift 1+cx"), True, 1, "start"),
    (1965, 5, ("Popa groups", "x+y+rho·xy, a dial"), True, 2, "start"),
    (1967, 4, ("Havrda & Charvat", "structural entropy"), True, 0, "start"),
    (1969, 3, ("Quillen: K-theory's", "formal group law"), False, 0, "start"),
    (1974, 0, ("Sugeno lambda-measure", "k = lambda"), True, 0, "start"),
    (1975, 0, ("MYCIN certainty", "factors  k = -1"), True, 1, "start"),
    (1988, 4, ("Tsallis entropy", "k = 1 - q"), True, 1, "end"),
    (1991, 3, ("Coleman & McGuinness", "all rational laws: k, d"), True, 1, "start"),
    (1992, 2, ("kappa-Poincare 1991-94", "k = -1/kappa, wall = max p"), True, 1, "end"),
    (1996, 3, ("Chick's thesis", "'circle composition'"), True, 2, "start"),
    (2000, 2, ("2000: Nesterov-Sabinin;", "Amelino-Camelia's DSR"), True, 0, "start"),
    (2000, 4, ("Abe, Dec 2000: most general", "composable entropy"), True, 2, "end"),
    (2003, 4, ("Nivanen-Le Mehaute-Wang;", "Borges: q-sum, q-calculus"), True, 0, "start"),
    (2011, 4, ("Tempesta", "group entropies"), True, 1, "start"),
    (2011, 2, ("relative locality", "composition = geometry"), True, 2, "end"),
    (2014, 5, ("Ostaszewski, Bingham:", "Popa groups in reg. variation"), True, 0, "end"),
    (2021, 3, ("Mathlib", "PreQuasiregular"), False, 0, "end"),
    (2026, 1, ("this repo: one dial k", "across every field"), True, 0, "end"),
]

W, LEFT, RIGHT, TOP, LANE_H = 1500, 230, 40, 70, 128
H = TOP + LANE_H * len(LANES) + 70
X0, X1 = LEFT, W - RIGHT
BREAK = 1900


def xmap(y):
    """1640-1900 squeezed into the first 22% of the axis, 1900-2030 spread over the rest."""
    if y <= BREAK:
        return X0 + (y - 1640) / (BREAK - 1640) * 0.22 * (X1 - X0)
    return X0 + 0.22 * (X1 - X0) + (y - BREAK) / (2030 - BREAK) * 0.78 * (X1 - X0)


def esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def svg_open(w, h):
    return [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" '
            'font-family="DejaVu Sans, Helvetica, Arial, sans-serif">',
            f'<rect width="{w}" height="{h}" fill="white"/>']


def timeline():
    s = svg_open(W, H)
    s.append(f'<text x="20" y="32" font-size="20" font-weight="bold">Figure 1. Where a + b + k·ab turned up, and when</text>')
    s.append(f'<text x="20" y="54" font-size="13" fill="#555">Filled dot: checked for this page (source read here or by an earlier repo page). '
             'Hollow dot: standard attribution not re-read. Scale squeezed before 1900.</text>')
    axis_y = TOP + LANE_H * len(LANES) + 10
    for i, lane in enumerate(LANES):
        y = TOP + i * LANE_H
        s.append(f'<rect x="0" y="{y}" width="{W}" height="{LANE_H}" fill="{"#f7f7f7" if i % 2 else "white"}"/>')
        s.append(f'<text x="14" y="{y + LANE_H/2 + 5}" font-size="14" font-weight="bold" fill="{FAM[lane]}">{esc(lane)}</text>')
    s.append(f'<line x1="{X0}" y1="{axis_y}" x2="{X1}" y2="{axis_y}" stroke="#333"/>')
    for yr in [1650, 1700, 1800, 1900, 1925, 1950, 1975, 2000, 2025]:
        x = xmap(yr)
        s.append(f'<line x1="{x}" y1="{TOP}" x2="{x}" y2="{axis_y + 6}" stroke="#ddd"/>')
        s.append(f'<text x="{x}" y="{axis_y + 24}" font-size="13" text-anchor="middle">{yr}</text>')
    bx = xmap(BREAK)
    s.append(f'<text x="{bx}" y="{axis_y + 44}" font-size="11" text-anchor="middle" fill="#888">scale changes here</text>')
    for yr, lane, (l1, l2), ok, lev, anchor in EVENTS:
        x = xmap(yr)
        yb = TOP + lane * LANE_H
        ly = yb + 22 + lev * 32
        col = FAM[LANES[lane]]
        dot_y = yb + LANE_H - 10
        s.append(f'<line x1="{x}" y1="{dot_y}" x2="{x}" y2="{ly + 8}" stroke="{col}" stroke-width="0.8" opacity="0.6"/>')
        fill = col if ok else "white"
        s.append(f'<circle cx="{x}" cy="{dot_y}" r="6" fill="{fill}" stroke="{col}" stroke-width="2"/>')
        dx = -4 if anchor == "end" else 4
        s.append(f'<text x="{x + dx}" y="{ly}" font-size="12" text-anchor="{anchor}" font-weight="bold">{esc(l1)}</text>')
        s.append(f'<text x="{x + dx}" y="{ly + 14}" font-size="11.5" text-anchor="{anchor}" fill="#444">{esc(l2)}</text>')
    s.append("</svg>")
    open(f"{OUT}/fig1-timeline.svg", "w").write("\n".join(s))


def kline():
    w, h = 1300, 470
    s = svg_open(w, h)
    s.append('<text x="20" y="32" font-size="20" font-weight="bold">Figure 2. Each field sits at its own k on one dial</text>')
    s.append('<text x="20" y="54" font-size="13" fill="#555">Points: fields that use one fixed k. Bars: fields that already carry k as a dial of their own. '
             'The wall for each k sits at -1/k.</text>')
    k0, k1 = -2.2, 2.2
    L, R, ay = 80, w - 60, 250

    def X(k):
        return L + (k - k0) / (k1 - k0) * (R - L)
    s.append(f'<line x1="{L}" y1="{ay}" x2="{R}" y2="{ay}" stroke="#333" stroke-width="2"/>')
    for k in [-2, -1, 0, 1, 2]:
        s.append(f'<line x1="{X(k)}" y1="{ay - 6}" x2="{X(k)}" y2="{ay + 6}" stroke="#333"/>')
        s.append(f'<text x="{X(k)}" y="{ay + 26}" font-size="15" text-anchor="middle">k = {k}</text>')
    pts = [
        (-1, "#2f6fb3", ["at least one (1654)", "MYCIN certainty (1975)", "probabilistic sum, noisy-OR", "ring theory's a + b - ab"]),
        (0, "#555", ["plain addition", "(every k after a ruler change)"]),
        (1, "#3a9a5b", ["compound growth, discounts", "Doppler / redshift 1+z", "circle composition x + y + xy", "multiplicative formal group"]),
    ]
    for k, col, lines in pts:
        x = X(k)
        s.append(f'<circle cx="{x}" cy="{ay}" r="8" fill="{col}"/>')
        for j, t in enumerate(lines):
            s.append(f'<text x="{x}" y="{ay - 30 - 17 * (len(lines) - 1 - j)}" font-size="13" text-anchor="middle" fill="{col}">{esc(t)}</text>')
    bars = [
        (-2.2, 1.0, 300, "#e08a2e", "Tsallis k = 1 - q (q > 0 gives k < 1; q = 1 is Shannon, k = 0); Abe's lambda (Dec 2000)"),
        (-1.0, 2.2, 330, "#2f6fb3", "Sugeno lambda-measure, lambda > -1 (1974); Sugeno-Weber connective"),
        (-2.2, 2.2, 360, "#1a8a8a", "Popa groups x + y + rho·xy, any rho (1965); Coleman-McGuinness c (1991)"),
        (-0.35, -0.02, 390, "#c0392b", "kappa-Poincare k = -1/kappa: tiny, negative; wall = maximum momentum"),
        (-2.2, -0.05, 420, "#c0392b", "two thin lenses: k = -(gap between them)"),
    ]
    for a, b, y, col, t in bars:
        s.append(f'<line x1="{X(a)}" y1="{y}" x2="{X(b)}" y2="{y}" stroke="{col}" stroke-width="7" stroke-linecap="round" opacity="0.75"/>')
        s.append(f'<text x="{X(-2.2)}" y="{y - 7}" font-size="12.5" fill="#222">{esc(t)}</text>')
    s.append("</svg>")
    open(f"{OUT}/fig2-k-on-one-dial.svg", "w").write("\n".join(s))


if __name__ == "__main__":
    timeline()
    kline()
    print("wrote", sorted(os.listdir(OUT)))
