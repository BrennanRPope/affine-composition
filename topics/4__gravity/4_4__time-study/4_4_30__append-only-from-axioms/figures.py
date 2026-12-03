# Picture for page 4.4.30. Run: python3 figures.py  (standard library only; writes plain SVG)
import math

GREEN, BLUE, ORANGE, MAG, GREY, INK = "#2e8b57", "#1f6fb4", "#e07b00", "#b0308a", "#888888", "#222222"
W, H = 1500, 520
out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" '
       f'font-family="Helvetica, Arial, sans-serif">',
       f'<rect width="{W}" height="{H}" fill="white"/>',
       '<defs><marker id="ar" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto">'
       '<path d="M0,0 L10,5 L0,10 z" fill="context-stroke"/></marker></defs>']


def text(x, y, s, size=15, color=INK, anchor="middle", weight="normal"):
    out.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" text-anchor="{anchor}" '
               f'font-weight="{weight}">{s}</text>')


def box(x, y, w, h, color, opacity=0.25, label=None):
    out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="6" fill="{color}" fill-opacity="{opacity}" '
               f'stroke="{color}"/>')
    if label:
        text(x + w / 2, y + h / 2 + 5, label, 14)


def arrow(x1, y1, x2, y2, color=GREY, width=1.6, dash=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    out.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{width}"{d} '
               f'marker-end="url(#ar)"/>')


# ---------- panel 1: keep the last two, lose nothing ----------
text(250, 40, "1. Keep only the last two entries, lose nothing", 18, weight="bold")
text(250, 64, "axiom 5: next = cur + μ·(cur − prev) + pull(cur)", 14, GREY)
xs = [40 + i * 72 for i in range(6)]
for i, x in enumerate(xs):
    kept = i >= 4
    box(x, 110, 58, 46, GREEN if kept else BLUE, 0.45 if kept else 0.15, f"L{i}")
for i in range(5, 1, -1):
    out.append(f'<path d="M{xs[i] + 29},{168} C{xs[i] + 10},{205} {xs[i - 2] + 48},{205} {xs[i - 2] + 29},{168}" '
               f'fill="none" stroke="{GREEN}" stroke-width="1.5" marker-end="url(#ar)"/>')
text(250, 232, "μ ≠ 0: the last two fix the one before, and so on back:", 14, GREEN)
text(250, 252, "an overwriting store keeps what an append-only log keeps", 14, GREEN)
# the wall
box(60, 300, 120, 40, ORANGE, 0.2, "past A")
box(60, 370, 120, 40, ORANGE, 0.2, "past B")
box(330, 335, 120, 40, ORANGE, 0.45, "same next")
arrow(182, 320, 326, 350, ORANGE)
arrow(182, 390, 326, 360, ORANGE)
text(250, 445, "μ = 0 (plain sync, x = 1) is the wall:", 14, ORANGE)
text(250, 465, "two pasts write one next, and the record is lost", 14, ORANGE)

# ---------- panel 2: read-back cost ----------
X0, Y0, PW, PH = 590, 420, 360, 300
text(X0 + PW / 2, 40, "2. How hard the past is to read back", 18, weight="bold")
text(X0 + PW / 2, 64, "32 clocks; every step squeezes the record by μ per clock", 14, GREY)
out.append(f'<line x1="{X0}" y1="{Y0}" x2="{X0 + PW}" y2="{Y0}" stroke="{INK}"/>')
out.append(f'<line x1="{X0}" y1="{Y0}" x2="{X0}" y2="{Y0 - PH}" stroke="{INK}"/>')
nmax, bmax = 40, 200
for n in (0, 10, 20, 30, 40):
    x = X0 + PW * n / nmax
    out.append(f'<line x1="{x}" y1="{Y0}" x2="{x}" y2="{Y0 + 5}" stroke="{INK}"/>')
    text(x, Y0 + 22, str(n), 13)
for b in (0, 50, 100, 150, 200):
    y = Y0 - PH * b / bmax
    out.append(f'<line x1="{X0 - 5}" y1="{y}" x2="{X0}" y2="{y}" stroke="{INK}"/>')
    text(X0 - 9, y + 4, str(b), 13, anchor="end")
text(X0 + PW / 2, Y0 + 46, "steps written", 14)
out.append(f'<text x="{X0 - 48}" y="{Y0 - PH / 2}" font-size="14" fill="{INK}" text-anchor="middle" '
           f'transform="rotate(-90 {X0 - 48} {Y0 - PH / 2})">bits to undo the squeeze</text>')
for mu, col in ((0.9, MAG), (0.95, BLUE), (1.0, GREEN)):
    pts = []
    for n in range(0, nmax + 1):
        bits = n * 32 * math.log2(1 / mu)
        pts.append(f"{X0 + PW * n / nmax:.1f},{Y0 - PH * bits / bmax:.1f}")
    out.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2.5"/>')
    endb = nmax * 32 * math.log2(1 / mu)
    text(X0 + PW + 8, Y0 - PH * endb / bmax + 5, f"μ = {mu:g}", 14, col, anchor="start")
text(X0 + PW / 2, 470, "μ = 1 (no loss): nothing grows; μ &lt; 1: ln(1/μ) more per clock per step", 14, GREY)

# ---------- panel 3: the film backward ----------
text(1240, 40, "3. Run the film backward", 18, weight="bold")
text(1240, 64, "reading back is itself an axiom-5 write", 14, GREY)
box(1060, 120, 150, 50, MAG, 0.2, "dial μ &lt; 1")
box(1270, 120, 150, 50, BLUE, 0.2, "dial 1/μ &gt; 1")
arrow(1060, 200, 1210, 200, MAG, 2.5)
arrow(1420, 240, 1270, 240, BLUE, 2.5)
text(1135, 225, "squeezes", 14, MAG)
text(1345, 265, "stretches", 14, BLUE)
text(1240, 320, "Same rule, either way: which side", 15)
text(1240, 342, "has μ &lt; 1 is one bit the axioms", 15)
text(1240, 364, "don't set (as 4.4.20 found).", 15)
text(1240, 410, "So C25's arrow is the memory dial's", 15, ORANGE)
text(1240, 432, "side of 1: moved, not derived.", 15, ORANGE)

out.append("</svg>")
open("figures/append_only.svg", "w").write("\n".join(out))
print("wrote figures/append_only.svg")
