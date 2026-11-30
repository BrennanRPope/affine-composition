"""A tiny drawing helper: every call draws twice, as SVG and as PNG (Pillow, built-in font)."""
import numpy as np
from PIL import Image, ImageDraw, ImageFont

RED, BLUE, INK, GREY = "#c8402a", "#2a5fc8", "#222222", "#888888"
SC = 2  # PNG pixels per SVG unit


class Canvas:
    def __init__(self, w, h):
        self.w, self.h, self.parts = w, h, []
        self.img = Image.new("RGB", (w*SC, h*SC), "white"); self.d = ImageDraw.Draw(self.img)

    def text(self, x, y, s, size=14, anchor="middle", color=INK, weight="normal"):
        e = s.replace("&", "&amp;").replace("<", "&lt;")
        self.parts.append(f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{anchor}" fill="{color}" font-weight="{weight}">{e}</text>')
        f = ImageFont.load_default(size=size*SC)
        a = {"middle": "ms", "start": "ls", "end": "rs"}[anchor]
        s = (s.replace("−", "-").replace("β", "beta").replace("×", "x").replace("√", "sqrt").replace("σ", "s")
             .replace("²", "^2").replace("≈", "~"))   # the built-in font lacks these
        self.d.text((x*SC, y*SC), s, fill=color, font=f, anchor=a, stroke_width=1 if weight == "bold" else 0, stroke_fill=color)

    def circle(self, cx, cy, r, fill, stroke=None):
        self.parts.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r}" fill="{fill}"' + (f' stroke="{stroke}"' if stroke else "") + "/>")
        self.d.ellipse([(cx - r)*SC, (cy - r)*SC, (cx + r)*SC, (cy + r)*SC], fill=None if fill == "none" else fill, outline=stroke, width=SC)

    def line(self, x1, y1, x2, y2, color=GREY, width=1, dash=False):
        self.parts.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{color}" stroke-width="{width}"' + (' stroke-dasharray="4 4"' if dash else "") + "/>")
        if not dash:
            self.d.line([x1*SC, y1*SC, x2*SC, y2*SC], fill=color, width=width*SC); return
        n = int(np.hypot(x2 - x1, y2 - y1)//8)
        for i in range(n):
            t0, t1 = i/n, (i + 0.5)/n
            self.d.line([(x1 + (x2 - x1)*t0)*SC, (y1 + (y2 - y1)*t0)*SC, (x1 + (x2 - x1)*t1)*SC, (y1 + (y2 - y1)*t1)*SC], fill=color, width=width*SC)

    def rect(self, x, y, w, h, fill="none", stroke=None):
        self.parts.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" fill="{fill}"' + (f' stroke="{stroke}"' if stroke else "") + "/>")
        self.d.rectangle([x*SC, y*SC, (x + w)*SC, (y + h)*SC], fill=None if fill == "none" else fill, outline=stroke, width=SC)

    def polyline(self, pts, color, width=2):
        self.parts.append('<polyline points="' + " ".join(f"{a:.1f},{b:.1f}" for a, b in pts) + f'" fill="none" stroke="{color}" stroke-width="{width}"/>')
        self.d.line([(a*SC, b*SC) for a, b in pts], fill=color, width=int(width*SC))

    def save(self, stem):
        open(stem + ".svg", "w").write(f'<svg xmlns="http://www.w3.org/2000/svg" width="{self.w}" height="{self.h}" viewBox="0 0 {self.w} {self.h}" '
                                       f'font-family="Helvetica, Arial, sans-serif"><rect width="{self.w}" height="{self.h}" fill="white"/>{"".join(self.parts)}</svg>')
        self.img.save(stem + ".png")


