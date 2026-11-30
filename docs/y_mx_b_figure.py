"""Draw docs/y-mx-b.svg, the picture at the top of README.md (standard library only).

Left: two lines composed in both orders. The slopes multiply either way; the shift depends on the order.
Right: lines through one centre (here -1, the wall -1/k at k = 1) commute, and the composite's intercept is
a + b + k*ab. Run: python3 docs/y_mx_b_figure.py
"""
from pathlib import Path

W, H, PW = 940, 430, 420           # canvas, panel width
X0, X1, Y0, Y1 = -1.6, 1.4, -6.5, 6.5

def panel(ox, title, lines, centre=None, note=""):
    top, ph = 70, 300
    sx = lambda x: ox + (x - X0) / (X1 - X0) * PW
    sy = lambda y: top + (Y1 - y) / (Y1 - Y0) * ph
    out = [f'<text x="{ox + PW/2}" y="40" text-anchor="middle" font-size="20" font-weight="bold" fill="#222">{title}</text>',
           f'<rect x="{ox}" y="{top}" width="{PW}" height="{ph}" fill="#fafbfc" stroke="#d0d7de"/>',
           f'<line x1="{sx(X0)}" y1="{sy(0)}" x2="{sx(X1)}" y2="{sy(0)}" stroke="#8c959f"/>',
           f'<line x1="{sx(0)}" y1="{top}" x2="{sx(0)}" y2="{top+ph}" stroke="#8c959f"/>',
           f'<line x1="{sx(X0)}" y1="{sy(X0)}" x2="{sx(X1)}" y2="{sy(X1)}" stroke="#8c959f" stroke-dasharray="2 4"/>']
    out.append(f'<text x="{sx(X1)-4}" y="{sy(X1)+16}" text-anchor="end" font-size="13" fill="#57606a">y = x</text>')
    for i, (m, b, colour, dash, label) in enumerate(lines):
        # clip the line to the box
        xa = max(X0, (Y0 - b) / m); xb = min(X1, (Y1 - b) / m)
        d = ' stroke-dasharray="8 5"' if dash else ''
        out.append(f'<line x1="{sx(xa):.1f}" y1="{sy(m*xa+b):.1f}" x2="{sx(xb):.1f}" y2="{sy(m*xb+b):.1f}" stroke="{colour}" stroke-width="3"{d}/>')
    for i, (m, b, colour, dash, label) in enumerate(lines):
        col, row = i % 2, i // 2
        lx, ly = ox + col * PW / 2, top + ph + 26 + row * 22
        d = ' stroke-dasharray="8 5"' if dash else ''
        out.append(f'<line x1="{lx}" y1="{ly-5}" x2="{lx+24}" y2="{ly-5}" stroke="{colour}" stroke-width="3"{d}/>')
        out.append(f'<text x="{lx+30}" y="{ly}" font-size="15" fill="#222">{label}</text>')
    if centre is not None:
        out.append(f'<circle cx="{sx(centre)}" cy="{sy(centre)}" r="6" fill="#222"/>')
        out.append(f'<text x="{sx(centre)+10}" y="{sy(centre)+22}" font-size="14" fill="#222">centre −1</text>')
    if note:
        out.append(f'<text x="{ox + PW/2}" y="60" text-anchor="middle" font-size="14" fill="#57606a">{note}</text>')
    return out

BLUE, ORANGE, GREEN, PURPLE = "#0969da", "#d1700a", "#1a7f37", "#8250df"
left = panel(40, "Order matters", [
    (2, 1, BLUE, False, "y = 2x + 1"),
    (3, -1, ORANGE, False, "y = 3x − 1"),
    (6, 2, GREEN, True, "first 2x + 1: y = 6x + 2"),
    (6, -1, PURPLE, True, "first 3x − 1: y = 6x − 1"),
], note="same slope 6 either way, different shift")
right = panel(480, "Same centre: order doesn't matter", [
    (2, 1, BLUE, False, "y = 2x + 1   (b = 1)"),
    (3, 2, ORANGE, False, "y = 3x + 2   (b = 2)"),
    (6, 5, GREEN, True, "either order: y = 6x + 5"),
], centre=-1, note="1 + 2 + 1·1·2 = 5, the law at k = 1")
svg = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="Helvetica, Arial, sans-serif">',
       f'<rect x="0" y="0" width="{W}" height="{H}" fill="#ffffff"/>', *left, *right, '</svg>']
Path(__file__).with_name("y-mx-b.svg").write_text("\n".join(svg) + "\n")
print("wrote docs/y-mx-b.svg")
