# ==============================================================================
#  Part 3: conceptual diagram of the model
# ------------------------------------------------------------------------------
#  Run from the project root:   python3 "code/part 3/part3_diagram.py"
#  Output:  results/part 3 figures/part3_conceptual_diagram.pdf
#
#  Python standard library only, and no converter: the script writes the PDF
#  itself (vector graphics; text in Liberation Sans, or the metric-identical
#  Arimo / Arial, embedded as font subsets). It reproduces the final version of
#  Fig. 1 (the layout finished in Canva): one drawing unit = 1 pt, the page is
#  1440 x 810 pt (16:9) like that version, and every coordinate below is in pt
#  from the top-left corner. Set TRIM = True to crop the empty page margin.
# ==============================================================================

import math
import os
import struct
import sys
import zlib

W, H = 1440, 810
TRIM = False        # True: crop the empty page margin around the drawing (same drawing)
OUT_DIR = os.path.join("results", "part 3 figures")
OUT_FILE = os.path.join(OUT_DIR, "part3_conceptual_diagram.pdf")

# ---- colours -------------------------------------------------------------------
INK = "#1a1a1a"        # panel titles, fragments and arrows of the neutral step
INK2 = "#1f1f1f"       # response curves, axes and their labels
BLACK = "#000000"
GREY = "#666666"       # parameter lines in panel 2
MUTE = "#575757"       # axis titles, guide lines, figure references
LINE = "#9a9a9a"       # panel outlines, "another fragment"
FLOW = "#4d4d4d"       # arrows between panels
EXP = {1: "#1260a8", 2: "#c8560b", 3: "#1a7f4e"}     # Exp 1-3, top row
EXP_R = {1: "#2d5fa3", 2: "#ba5d26", 3: "#3d7d52"}   # Exp 1-3, responses row
# species colours; a digit or letter in the layouts below picks one of them
SPECIES = {"0": "#8C510A", "1": "#BF812D", "2": "#DFC27D", "3": "#80CDC1",
           "4": "#35978F", "5": "#01665E", "6": "#762A83", "7": "#9970AB",
           "8": "#C2A5CF", "9": "#543005", "a": "#5AAE61", "b": "#B2182B"}

# ---- fonts -----------------------------------------------------------------------
FAMILIES = [    # regular, bold, italic, bold italic; the first family found complete is used
    ("LiberationSans-Regular.ttf", "LiberationSans-Bold.ttf",
     "LiberationSans-Italic.ttf", "LiberationSans-BoldItalic.ttf"),
    ("Arimo-Regular.ttf", "Arimo-Bold.ttf", "Arimo-Italic.ttf", "Arimo-BoldItalic.ttf"),
    ("arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"),                      # Windows
    ("Arial.ttf", "Arial Bold.ttf", "Arial Italic.ttf", "Arial Bold Italic.ttf"),   # macOS
]


def find_fonts():
    """paths of the four styles; looks next to this script, then in the system fonts"""
    home = os.path.expanduser("~")
    dirs = [os.path.dirname(os.path.abspath(globals().get("__file__", "."))),
            os.path.join(os.environ.get("WINDIR", r"C:\Windows"), "Fonts"),
            os.path.join(os.environ.get("LOCALAPPDATA", home), "Microsoft", "Windows", "Fonts"),
            "/System/Library/Fonts", "/Library/Fonts", os.path.join(home, "Library", "Fonts"),
            "/usr/share/fonts", "/usr/local/share/fonts",
            os.path.join(home, ".fonts"), os.path.join(home, ".local", "share", "fonts")]
    files = {}
    for d in dirs:
        for root, _, names in os.walk(d):
            for name in names:
                files.setdefault(name.lower(), os.path.join(root, name))
    for family in FAMILIES:
        paths = [files.get(name.lower()) for name in family]
        if all(paths):
            return paths
    sys.exit("No TrueType files of Liberation Sans, Arimo or Arial (all four styles) were "
             "found. Put LiberationSans-Regular/-Bold/-Italic/-BoldItalic.ttf next to this "
             "script and run it again.")


class TrueType:
    """a TrueType font file: character map, glyph widths, and a subset to embed"""

    def __init__(self, path, tag):
        data = open(path, "rb").read()
        self.tag, self.used = tag, {0: ""}               # glyph id -> character
        self.tables = {}
        for i in range(struct.unpack(">H", data[4:6])[0]):
            name, _, off, size = struct.unpack(">4sIII", data[12 + 16 * i:28 + 16 * i])
            self.tables[name.decode("latin-1")] = data[off:off + size]
        head, hhea = self.tables["head"], self.tables["hhea"]
        self.upem = struct.unpack(">H", head[18:20])[0]
        self.bbox = struct.unpack(">4h", head[36:44])
        self.long_loca = struct.unpack(">h", head[50:52])[0] == 1
        self.ascent, self.descent = struct.unpack(">2h", hhea[4:8])
        self.n_glyphs = struct.unpack(">H", self.tables["maxp"][4:6])[0]
        n_metrics = struct.unpack(">H", hhea[34:36])[0]
        adv = struct.unpack(f">{2 * n_metrics}H", self.tables["hmtx"][:4 * n_metrics])[::2]
        self.adv = list(adv) + [adv[-1]] * (self.n_glyphs - n_metrics)
        self.italic = struct.unpack(">i", self.tables["post"][4:8])[0] / 65536
        os2 = self.tables.get("OS/2", b"")
        self.cap = struct.unpack(">h", os2[88:90])[0] if len(os2) >= 90 else 0.7 * self.ascent
        self.cmap = self._cmap()
        self.name = self._ps_name()

    def _cmap(self):
        t = self.tables["cmap"]
        for i in range(struct.unpack(">H", t[2:4])[0]):
            platform, encoding, off = struct.unpack(">HHI", t[4 + 8 * i:12 + 8 * i])
            if (platform, encoding) in ((3, 1), (0, 3)) and t[off:off + 2] == b"\0\4":
                break
        else:
            sys.exit("font without a Unicode character map")
        seg = struct.unpack(">H", t[off + 6:off + 8])[0] // 2
        a = off + 14
        ends = struct.unpack(f">{seg}H", t[a:a + 2 * seg])
        starts = struct.unpack(f">{seg}H", t[a + 2 * seg + 2:a + 4 * seg + 2])
        deltas = struct.unpack(f">{seg}h", t[a + 4 * seg + 2:a + 6 * seg + 2])
        r0 = a + 6 * seg + 2
        ranges = struct.unpack(f">{seg}H", t[r0:r0 + 2 * seg])
        cmap = {}
        for k in range(seg):
            for c in range(starts[k], min(ends[k], 0xFFFE) + 1):
                if ranges[k] == 0:
                    cmap[c] = (c + deltas[k]) & 0xFFFF
                else:
                    p = r0 + 2 * k + ranges[k] + 2 * (c - starts[k])
                    g = struct.unpack(">H", t[p:p + 2])[0]
                    cmap[c] = (g + deltas[k]) & 0xFFFF if g else 0
        return cmap

    def _ps_name(self):
        t = self.tables["name"]
        count, strings = struct.unpack(">HH", t[2:6])
        for i in range(count):
            platform, _, _, name_id, size, off = struct.unpack(">6H", t[6 + 12 * i:18 + 12 * i])
            if name_id == 6:
                raw = t[strings + off:strings + off + size]
                name = raw.decode("utf-16-be" if platform in (0, 3) else "latin-1")
                return "".join(ch for ch in name if ch.isalnum() or ch == "-")
        return "Sans"

    def glyph(self, ch):
        g = self.cmap.get(ord(ch), 0)
        if g == 0:
            sys.exit(f"character {ch!r} is missing from the font {self.name}")
        self.used[g] = ch
        return g

    def subset(self):
        """the font file with every glyph not used emptied (glyph ids unchanged)"""
        glyf, loca, n = self.tables["glyf"], self.tables["loca"], self.n_glyphs
        offsets = (struct.unpack(f">{n + 1}I", loca[:4 * n + 4]) if self.long_loca
                   else [2 * v for v in struct.unpack(f">{n + 1}H", loca[:2 * n + 2])])
        keep, todo = set(), list(self.used)
        while todo:                                       # parts of composite glyphs too
            g = todo.pop()
            if g in keep or g >= n:
                continue
            keep.add(g)
            d = glyf[offsets[g]:offsets[g + 1]]
            if len(d) > 10 and struct.unpack(">h", d[:2])[0] < 0:
                p, more = 10, True
                while more:
                    flags, part = struct.unpack(">HH", d[p:p + 4])
                    todo.append(part)
                    p += 4 + (4 if flags & 1 else 2)
                    p += 8 if flags & 0x80 else 4 if flags & 0x40 else 2 if flags & 8 else 0
                    more = flags & 0x20
        new_glyf, new_loca = bytearray(), []
        for g in range(n):
            new_loca.append(len(new_glyf))
            if g in keep:
                new_glyf += glyf[offsets[g]:offsets[g + 1]]
                new_glyf += bytes(-len(new_glyf) % 4)
        new_loca.append(len(new_glyf))
        head = bytearray(self.tables["head"])
        head[8:12], head[50:52] = bytes(4), struct.pack(">h", 1)     # long offsets
        tables = {"head": bytes(head), "glyf": bytes(new_glyf),
                  "loca": struct.pack(f">{n + 1}I", *new_loca)}
        for name in ("hhea", "maxp", "hmtx", "cmap", "cvt ", "fpgm", "prep"):
            if name in self.tables:
                tables[name] = self.tables[name]
        return sfnt(tables)


def sfnt(tables):
    """assemble a TrueType file from its tables"""
    names = sorted(tables)
    n, k = len(names), 2 ** int(math.log2(len(names)))
    out = bytearray(struct.pack(">IHHHH", 0x00010000, n, 16 * k, int(math.log2(k)), 16 * (n - k)))
    body = bytearray()
    for name in names:
        d = tables[name]
        padded = d + bytes(-len(d) % 4)
        check = sum(struct.unpack(f">{len(padded) // 4}I", padded)) & 0xFFFFFFFF
        out += struct.pack(">4sIII", name.encode("latin-1"), check, 12 + 16 * n + len(body), len(d))
        body += padded
    return bytes(out + body)


FONTS = dict(zip(("r", "b", "i", "bi"),
                 (TrueType(path, f"F{i + 1}") for i, path in enumerate(find_fonts()))))

# ---- drawing helpers (PDF operators, in pt from the top-left corner) -----------------
ops = [f"1 0 0 -1 0 {H} cm"]                              # y axis pointing down


def P(*v):
    return " ".join(f"{a:.2f}" for a in v)


def rgb(col):
    return " ".join(f"{int(col[i:i + 2], 16) / 255:.4f}" for i in (1, 3, 5))


def pen(col, sw, cap="butt", join="miter", dash=None, offset=0):
    d = f" [{dash.replace(',', ' ')}] {offset} d" if dash else ""
    return (f"{rgb(col)} RG {sw} w {('butt', 'round').index(cap)} J "
            f"{('miter', 'round').index(join)} j{d}")


def circle_path(cx, cy, r):
    k = 0.5523 * r
    return (f"{P(cx + r, cy)} m {P(cx + r, cy + k, cx + k, cy + r, cx, cy + r)} c "
            f"{P(cx - k, cy + r, cx - r, cy + k, cx - r, cy)} c "
            f"{P(cx - r, cy - k, cx - k, cy - r, cx, cy - r)} c "
            f"{P(cx + k, cy - r, cx + r, cy - k, cx + r, cy)} c h")


def rrect_path(x, y, w, h, r):
    """rounded rectangle from (x + r, y), clockwise (where dashes start)"""
    k = 0.4477 * r
    return (f"{P(x + r, y)} m {P(x + w - r, y)} l {P(x + w - k, y, x + w, y + k, x + w, y + r)} c "
            f"{P(x + w, y + h - r)} l {P(x + w, y + h - k, x + w - k, y + h, x + w - r, y + h)} c "
            f"{P(x + r, y + h)} l {P(x + k, y + h, x, y + h - k, x, y + h - r)} c "
            f"{P(x, y + r)} l {P(x, y + k, x + k, y, x + r, y)} c h")


def box(x, y, w, h, r, stroke, sw, fill="#ffffff", dash=None, offset=0):
    """rounded rectangle; (x, y, w, h) runs through the middle of the outline"""
    path = rrect_path(x, y, w, h, r)
    paint = f"{rgb(fill)} rg {path} B" if fill else f"{path} S"
    ops.append(f"q {pen(stroke, sw, dash=dash, offset=offset)} {paint} Q")


def dot(cx, cy, r, col):
    ops.append(f"q {rgb(col)} rg {circle_path(cx, cy, r)} f Q")


def ring(cx, cy, r, col, sw, fill=None):
    path = circle_path(cx, cy, r)
    paint = f"{rgb(fill)} rg {path} B" if fill else f"{path} S"
    ops.append(f"q {pen(col, sw)} {paint} Q")


def polyline(pts, col, sw, cap="butt", join="miter", dash=None):
    path = " ".join(f"{P(x, y)} {'l' if i else 'm'}" for i, (x, y) in enumerate(pts))
    ops.append(f"q {pen(col, sw, cap, join, dash)} {path} S Q")


def line(x1, y1, x2, y2, col, sw, dash=None, cap="butt"):
    polyline([(x1, y1), (x2, y2)], col, sw, cap=cap, dash=dash)


def qcurve(p0, c, p1, col, sw, cap="butt", dash=None):
    """quadratic Bezier curve p0 -> p1 with control point c"""
    c1 = [a + 2 / 3 * (b - a) for a, b in zip(p0, c)]
    c2 = [a + 2 / 3 * (b - a) for a, b in zip(p1, c)]
    ops.append(f"q {pen(col, sw, cap, dash=dash)} {P(*p0)} m {P(*c1, *c2, *p1)} c S Q")


def head(tx, ty, ux, uy, length, half, col, rounded=0):
    """triangular arrowhead, tip at (tx, ty), pointing along (ux, uy);
    rounded > 0 rounds its corners with a stroke of that width"""
    n = math.hypot(ux, uy)
    ux, uy = ux / n, uy / n
    bx, by = tx - length * ux, ty - length * uy
    px, py = -uy * half, ux * half
    path = f"{P(tx, ty)} m {P(bx + px, by + py)} l {P(bx - px, by - py)} l h"
    stroke = f"{pen(col, rounded, join='round')} " if rounded else ""
    ops.append(f"q {rgb(col)} rg {stroke}{path} {'B' if rounded else 'f'} Q")


def arrow(x1, y1, x2, y2, col, sw, length, half, rounded=False):
    """straight arrow from (x1, y1) to the tip (x2, y2)"""
    n = math.hypot(x2 - x1, y2 - y1)
    ux, uy = (x2 - x1) / n, (y2 - y1) / n
    bx, by = x2 - (length - 0.3) * ux, y2 - (length - 0.3) * uy
    line(x1, y1, bx, by, col, sw, cap="round" if rounded else "butt")
    head(x2, y2, ux, uy, length, half, col, sw if rounded else 0)


def curved_arrow(p0, c, p1, tip, base, col, sw, half, dash=None):
    """quadratic curve p0 -> p1 (control c), ending under a rounded head
    whose tip and base centre are given"""
    qcurve(p0, c, p1, col, sw, cap="round", dash=dash)
    ux, uy = tip[0] - base[0], tip[1] - base[1]
    head(tip[0], tip[1], ux, uy, math.hypot(ux, uy), half, col, sw)


def text(x, y, s, size, style="r", col=INK, rotate=False, spacing=0):
    """one run of text, (x, y) = start of its baseline; style r, b, i or bi;
    spacing = extra space after each character (pt), as set in Canva"""
    font = FONTS[style]
    codes = "".join(f"{font.glyph(ch):04X}" for ch in s)
    matrix = "0 -1 -1 0" if rotate else "1 0 0 -1"
    ops.append(f"q {rgb(col)} rg BT /{font.tag} {size} Tf {spacing} Tc "
               f"{matrix} {x} {y} Tm <{codes}> Tj ET Q")


# subscript zero of theta_0 as set in Canva (Noto Sans outline, 1000 units per em)
SUB_ZERO = ("m 174 -138 c 122.7 -138 84 -118.8 58 -80.5 c 32 -42.2 19 13 19 85 "
            "c 19 155.7 31.3 210.2 56 248.5 c 80.7 286.8 120 306 174 306 "
            "c 225.3 306 264.2 287 290.5 249 c 316.8 211 330 156.3 330 85 "
            "c 330 14.3 317.7 -40.5 293 -79.5 c 268.3 -118.5 228.7 -138 174 -138 h "
            "m 174 -75 c 230 -75 258 -21.7 258 85 c 258 191 230 244 174 244 "
            "c 144.7 244 123.7 230.8 111 204.5 c 98.3 178.2 92 138 92 84 "
            "c 92 30.7 98.3 -9.2 111 -35.5 c 123.7 -61.8 144.7 -75 174 -75 h")


def sub_zero(x, y, size, col):
    s, out, tok, i = size / 1000, [], SUB_ZERO.split(), 0
    while i < len(tok):
        n = {"m": 2, "c": 6, "h": 0}[tok[i]]
        v = [float(t) for t in tok[i + 1:i + 1 + n]]
        out.append(" ".join([P(x + v[k] * s, y - v[k + 1] * s) for k in range(0, n, 2)] + [tok[i]]))
        i += n + 1
    ops.append(f"q {rgb(col)} rg {' '.join(out)} f Q")


def richness(x, p):
    """a falling logistic curve: y0 at the start, yinf at the end, mid-point xm"""
    y0, yinf, xm, s = p
    return yinf + (y0 - yinf) / (1 + math.exp((x - xm) / s))


def curve(ox, p, col, sw, dash=None, n=146):
    """response curve over the mini-plot whose y axis is at x = ox"""
    q = (p[0], p[1], ox + p[2], p[3])
    xs = [ox + 3.45 + i * (286.2 / (n - 1)) for i in range(n)]
    polyline([(x, richness(x, q)) for x in xs], col, sw, cap="round", join="round", dash=dash)


def fragment_dots(xs, ys, rows, r):
    """one individual per character of `rows` (see SPECIES); '.' = no individual"""
    for j, row in enumerate(rows):
        for i, k in enumerate(row):
            if k in SPECIES:
                dot(xs[i], ys[j], r, SPECIES[k])


# ---- row A: the model, panels 1-3 --------------------------------------------------
PY, PH = 21.99, 436.83                                  # top and height of panels 1-3
for x, w in [(137.20, 268.49), (451.07, 540.77), (1037.21, 268.50)]:
    box(x, PY, w, PH, 9.9, LINE, 2.1)
arrow(411.46, 240.39, 442.23, 240.39, FLOW, 2.88, 8.43, 4.2, rounded=True)    # 1 -> 2
arrow(998.71, 240.39, 1029.48, 240.39, FLOW, 2.88, 8.43, 4.2, rounded=True)   # 2 -> 3
arrow(1169.48, 466.45, 1169.48, 497.16, FLOW, 2.88, 8.43, 4.2, rounded=True)  # 3 -> 4

# 1. before loss: 13 x 7 individuals, one colour = one species
GRID = ["6841454010450",
        "0415304624300",
        "5511000619452",
        "0767701b89660",
        "0145137a34148",
        "0066702404402",
        "2401642156010"]
fragment_dots([168.205 + i * 17.2065 for i in range(13)],
              [133.383 + j * 19.8222 for j in range(7)], GRID, 5.41)
text(193.35, 65.46, "1. Before loss", 22.31, "b", INK)
text(169.84, 296.74, "J", 18.38, "i", BLACK)
text(179.05, 299.74, "0", 11.02, "r", BLACK)
text(190.33, 296.74, "= 5,000 individuals", 18.38, "r", BLACK, spacing=0.0184)
text(169.84, 320.74, "θ", 18.38, "r", BLACK)
sub_zero(180.08, 320.74, 18.38, BLACK)
text(191.65, 320.74, "= 10 or 40", 18.38, "r", BLACK, spacing=0.0184)
text(169.84, 344.74, "one colour = one species", 18.38, "r", BLACK, spacing=0.0184)
text(169.84, 392.74, "sampled at neutral", 18.38, "r", BLACK, spacing=0.0184)
text(169.84, 416.74, "equilibrium (coalescent)", 18.38, "r", BLACK, spacing=0.0184)

# 2. habitat loss: one box per experiment
for (y, h), k in zip([(101.29, 119.68), (237.03, 95.52), (348.60, 95.54)], (1, 2, 3)):
    box(466.20, y, 510.51, h, 6.7, EXP[k], 3.15)
# Exp 1: one remnant of increasing size
for x, y, s in [(479.43, 163.01, 21.75), (506.85, 151.68, 33.09), (545.61, 137.52, 47.27)]:
    box(x, y, s, s, 3.06, EXP[1], 2.63)
dot(490.31, 173.88, 3.48, SPECIES["0"])
fragment_dots([517.88, 528.91], [162.70, 173.71], ["04", "10"], 3.48)
fragment_dots([557.43, 569.24, 581.06], [149.32, 161.12, 172.92], ["041", "060", "401"], 3.48)
# Exp 2: k isolated fragments; Exp 3: the same fragments linked by dispersal
for i in range(4):
    x = 479.43 + i * 29.307
    box(x, 272.51, 24.58, 24.58, 3.0, EXP[2], 3.15)
    box(x, 387.89, 24.55, 24.55, 3.0, EXP[3], 3.15)
    dot(x + 12.29, 284.78, 5.09, SPECIES["00b1"[i]])
    dot(x + 12.29, 400.14, 5.09, SPECIES["0"])
    if i < 3:                                            # dispersal links
        m = x + 26.9
        qcurve((m - 6.13, 384.27), (m, 377.13), (m + 6.13, 384.27), EXP[3], 3.15, cap="round")
text(505.90, 63.76, "2. Habitat loss", 22.31, "b", INK)
text(701.86, 61.35, "J", 18.38, "i", BLACK)
text(716.15, 61.35, "individuals kept at random", 18.38, "r", BLACK)
text(605.96, 132.53, "Exp 1", 19.28, "b", EXP[1])
text(662.75, 132.53, "Habitat amount", 19.28, "b", INK)
text(605.96, 156.53, "How fast is the debt paid?", 19.28, "r", INK)
text(605.96, 179.78, "one remnant: θ", 18.38, "r", GREY)
sub_zero(729.56, 179.78, 18.38, GREY)
text(741.10, 179.78, "= 10, 40.", 18.38, "r", GREY)
text(605.96, 203.03, "J", 18.38, "i", GREY)
text(620.26, 203.03, "= 100, 200, 500, 1000, 2000", 18.38, "r", GREY)
text(605.96, 268.62, "Exp 2", 19.28, "b", EXP[2])
text(662.75, 268.62, "Fragmentation per se", 19.28, "b", INK)
text(605.96, 292.62, "Does splitting the remnant matter?", 19.28, "r", INK)
text(605.96, 315.12, "J", 17.37, "i", GREY)
text(619.47, 315.12, "= 500 in", 17.37, "r", GREY)
text(686.59, 315.12, "k", 17.37, "i", GREY)
text(700.10, 315.12, "= 1-100 isolated fragments (m=0)", 17.37, "r", GREY)
text(605.96, 380.35, "Exp 3", 19.28, "b", EXP[3])
text(662.75, 380.35, "Connectivity", 19.28, "b", INK)
text(605.96, 404.35, "Can dispersal offset splitting?", 19.28, "r", INK)
text(605.96, 426.85, "J", 18.38, "i", GREY)
text(620.26, 426.85, "= 500;", 18.38, "r", GREY)
text(676.97, 426.85, "k", 18.38, "i", GREY)
text(691.26, 426.85, "= 10, 50; dispersal", 18.38, "r", GREY)
text(847.04, 426.85, "m", 18.38, "i", GREY)
text(867.47, 426.85, "= 0-1", 18.38, "r", GREY)

# 3. one neutral death-birth step
box(1052.34, 101.30, 117.23, 109.49, 6.66, INK, 2.63)                  # same fragment
box(1180.91, 101.30, 109.67, 109.49, 6.66, LINE, 2.63,                 # another one
    dash="7.89,5.26", offset=12.24)                                      # (dash phase as drawn)
fragment_dots([1075.03, 1110.95, 1146.88], [123.94, 156.04, 188.13],
              ["41.", "0.b", "000"], 5.41)
fragment_dots([1201.71, 1235.75, 1269.78], [123.94, 156.04, 188.13],
              ["1b1", "410", "101"], 5.41)
ring(1111.0, 156.0, 8.92, INK, 2.11, fill="#ffffff")                    # the death
line(1104.9, 149.9, 1117.1, 162.1, INK, 2.13)
line(1117.1, 149.9, 1104.9, 162.1, INK, 2.13)
ring(1146.88, 188.13, 11.95, INK, 2.13)                                 # parents
ring(1201.71, 156.04, 11.95, INK, 2.13)
curved_arrow((1138.33, 184.34), (1126.63, 181.39), (1121.42, 171.41),     # same fragment
             (1120.65, 165.23), (1121.14, 171.55), INK, 2.37, 3.12)
curved_arrow((1193.33, 152.32), (1159.51, 128.43), (1127.94, 146.53),     # another one
             (1122.67, 149.87), (1127.81, 146.32), INK, 2.37, 3.12, dash="7.1,4.7")
line(1058.72, 252.31, 1095.13, 252.31, INK, 2.38)                       # key to arrows
line(1059.91, 276.86, 1090.64, 276.86, INK, 2.38, dash="7.1,4.7")
text(1092.43, 63.76, "3. Neutral step", 22.31, "b", INK)
text(1100.85, 255.20, "same fragment (prob. 1 - m)", 14.37, "r", INK)
text(1100.85, 280.88, "another fragment (prob. m)", 14.37, "r", INK)
text(1065.43, 330.12, "x dies and is replaced by", 18.38, "r", BLACK)
text(1065.43, 355.62, "the offspring of a parent", 18.38, "r", BLACK)
text(1065.43, 403.62, "1 generation =", 18.38, "r", BLACK)
text(1188.55, 403.62, "J", 18.38, "i", BLACK)
text(1197.74, 403.62, "/2 steps", 18.38, "r", BLACK)
text(1065.43, 429.12, "no speciation after loss", 18.38, "r", BLACK)

# ---- row B: 4. responses, one mini-plot per experiment -----------------------------
box(135.99, 508.03, 1167.70, 266.40, 12.9, LINE, 2.0)
text(423.41, 539.32, "4. Responses", 22.31, "b", INK)
text(585.96, 537.82, "replicate mean ± 95% CI;", 18.14, "r", INK2)
text(794.43, 537.82, "m", 18.14, "i", INK2)
text(814.57, 537.82, "= 0 vs coalescent theory", 18.14, "r", INK2)
# key
line(179.86, 563.90, 211.50, 563.90, INK2, 2.88)
line(468.15, 563.90, 498.37, 563.90, INK2, 2.31, dash="7.2,4.31")
line(989.6, 563.90, 1007.8, 563.90, MUTE, 2.01)
head(981.05, 563.90, -1, 0, 8.9, 4.4, MUTE)
head(1016.34, 563.90, 1, 0, 8.9, 4.4, MUTE)
text(216.72, 567.12, "γ (landscape species richness)", 15.14, "r", INK2)
text(503.09, 567.12, "α (mean species richness per fragment)", 15.14, "r", BLACK)
text(783.46, 567.16, "t½ (half-life of species loss)", 15.49, "r", INK2)
text(1026.98, 567.12, "compared across", 15.14, "r", INK2)
text(1147.22, 567.12, "J", 15.14, "i", INK2)
text(1154.79, 567.12, ",", 15.14, "r", INK2)
text(1163.21, 567.12, "k", 15.14, "i", INK2)
text(1174.98, 567.12, "or", 15.14, "r", INK2)
text(1192.65, 567.12, "m", 15.14, "i", INK2)

OY, TOP = 727.18, 626.93                  # x axis (y) and top of the y axis
# curves: (y at the start, y at the end, mid-point x from the y axis, steepness)
GAMMA = {1: (636.02, 724.21, 144.91, 31.88), 2: (636.51, 699.11, 144.86, 28.96),
         3: (634.80, 693.12, 179.58, 29.04)}
ALPHA = {2: (662.67, 720.20, 78.23, 24.68), 3: (664.58, 711.14, 121.59, 26.08)}
FIG = {1: (441.50, 612.47, "Fig.4b"), 2: (830.55, 611.48, "Fig.4d"),
       3: (1217.90, 613.15, "Fig.4f")}


def t_half_mark(k, cx, cy, ox, across=False):
    """open circle at t1/2 on a curve, guide line(s) to the axes, <- t1/2 -> label"""
    if across:
        line(ox, cy, cx, cy, MUTE, 1.58, dash="2.87,2.87")
    line(cx, cy, cx, OY, MUTE, 1.58, dash="2.87,2.87")
    ring(cx, cy, 4.63, INK2, 1.74, fill="#ffffff")
    arrow(cx - 14.95, 741.47, cx - 30.85, 741.47, EXP_R[k], 2.33, 10.3, 5.15)
    arrow(cx + 14.95, 741.47, cx + 30.85, 741.47, EXP_R[k], 2.33, 10.3, 5.15)


for k, bx in zip((1, 2, 3), (153.26, 537.64, 922.17)):
    ox = bx + 38.82                                      # y axis of this mini-plot
    box(bx, 585.39, 364.27, 174.73, 8.6, EXP_R[k], 2.88, fill=None)
    polyline([(ox, TOP), (ox, OY), (ox + 289.47, OY)], INK2, 1.8)
    g = (GAMMA[k][0], GAMMA[k][1], ox + GAMMA[k][2], GAMMA[k][3])
    if k == 1:                                           # gamma = alpha
        curve(ox, GAMMA[1], INK2, 2.88)
        t_half_mark(1, 339.58, richness(339.58, g), ox, across=True)
    else:
        a = (ALPHA[k][0], ALPHA[k][1], ox + ALPHA[k][2], ALPHA[k][3])
        curve(ox, ALPHA[k], INK2, 2.3, dash="7.2,4.3")
        curve(ox, GAMMA[k], INK2, 2.88)
    if k == 2:                                           # t1/2 of alpha and of gamma
        for cx, p in [(662.74, a), (749.77, g)]:
            t_half_mark(2, cx, richness(cx, p), ox)
    if k == 3:                                           # gamma and alpha at t = 100
        cx = 1115.9
        yg, ya = richness(cx, g), richness(cx, a)
        line(cx, yg, cx, OY, MUTE, 1.58, dash="2.87,2.87")
        for y in (yg, ya):
            dot(cx, y, 5.6, "#ffffff")
            dot(cx, y, 4.15, EXP_R[3])
            arrow(cx, y - 5.4, cx, y - 20.2, EXP_R[3], 1.87, 8.3, 4.0)
            arrow(cx, y + 5.4, cx, y + 20.2, EXP_R[3], 1.87, 8.3, 4.0)
    x, y, s = FIG[k]
    text(x, y, s, 20.14, "r", MUTE)

TS = 0.128                                # letter spacing of the mini-plot titles
text(167.42, 614.51, "Exp", 21.58, "b", EXP_R[1], spacing=TS)
text(213.51, 614.51, "1", 21.58, "b", EXP_R[1])
text(237.89, 614.51, "t½", 21.58, "b", INK2, spacing=TS)
text(269.47, 614.51, "vs", 21.58, "b", INK2, spacing=TS)
text(299.85, 614.51, "J", 21.58, "bi", INK2)
text(552.13, 611.86, "Exp 2", 21.58, "b", EXP_R[2], spacing=TS)
text(622.60, 611.86, "t½ vs", 21.58, "b", INK2, spacing=TS)
text(684.54, 611.86, "k", 21.58, "bi", INK2)
text(936.77, 611.86, "Exp 3", 21.58, "b", EXP_R[3], spacing=TS)
text(1007.24, 611.86, "γ, α vs", 21.58, "b", INK2, spacing=TS)
text(1081.51, 611.86, "m", 21.58, "bi", INK2)
for x in (179.65, 564.14, 948.77):
    text(x, 717.62, "richness", 20.14, "r", MUTE, rotate=True)
for x in (445.89, 831.30, 1214.71):
    text(x, 749.37, "log time", 17.14, "r", MUTE)
text(432.80, 712.74, "γ = α", 20.14, "r", INK2)
text(872.04, 698.12, "γ", 14.57, "r", INK2)
text(872.04, 726.62, "α", 14.57, "r", INK2)
text(1256.53, 692.15, "γ", 15.58, "r", INK2)
text(1256.53, 719.15, "α", 15.58, "r", INK2)
text(328.48, 748.17, "t½", 20.14, "r", EXP_R[1])
text(651.70, 748.17, "t½", 20.14, "r", EXP_R[2])
text(738.73, 748.17, "t½", 20.14, "r", EXP_R[2])
text(1085.07, 748.17, "t = 100", 20.14, "r", EXP_R[3])


# ---- write the PDF -------------------------------------------------------------------
def stream(data, extra=""):
    return (f"<< /Filter /FlateDecode /Length {len(data)}{extra} >>\nstream\n".encode()
            + data + b"\nendstream")


def to_unicode(font):
    """character map that lets PDF readers copy and search the text"""
    pairs = sorted((g, ch) for g, ch in font.used.items() if ch)
    body = []
    for i in range(0, len(pairs), 100):
        chunk = pairs[i:i + 100]
        body += [f"{len(chunk)} beginbfchar"] + [f"<{g:04X}> <{ord(c):04X}>" for g, c in chunk]
        body.append("endbfchar")
    return ("/CIDInit /ProcSet findresource begin 12 dict begin begincmap\n"
            "/CIDSystemInfo << /Registry (Adobe) /Ordering (UCS) /Supplement 0 >> def\n"
            "/CMapName /Adobe-Identity-UCS def /CMapType 2 def\n"
            "1 begincodespacerange <0000> <FFFF> endcodespacerange\n" + "\n".join(body) +
            "\nendcmap CMapName currentdict /CMap defineresource pop end end")


def write_pdf(path):
    vx, vy, vw, vh = (129, 14.9, 1183.8, 766.5) if TRIM else (0, 0, W, H)
    fonts = list(FONTS.values())
    refs = " ".join(f"/{f.tag} {6 + 5 * i} 0 R" for i, f in enumerate(fonts))
    objs = [b"<< /Type /Catalog /Pages 2 0 R >>",
            b"<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
            (f"<< /Type /Page /Parent 2 0 R /MediaBox [{P(vx, H - vy - vh, vx + vw, H - vy)}] "
             f"/Resources << /Font << {refs} >> >> /Contents 4 0 R >>").encode(),
            stream(zlib.compress("\n".join(ops).encode("latin-1"))),
            b"<< /Title (Part 3 conceptual diagram) /Creator (part3_diagram.py) >>"]
    for i, f in enumerate(fonts):                         # objects 6 + 5i ... 10 + 5i
        n, name, k = 6 + 5 * i, f"{'ABCD'[i]}AAAAA+{f.name}", 1000 / f.upem
        program = f.subset()
        widths = " ".join(f"{g} [{f.adv[g] * k:.3f}]" for g in sorted(f.used))
        objs += [
            (f"<< /Type /Font /Subtype /Type0 /BaseFont /{name} /Encoding /Identity-H "
             f"/DescendantFonts [{n + 1} 0 R] /ToUnicode {n + 4} 0 R >>").encode(),
            (f"<< /Type /Font /Subtype /CIDFontType2 /BaseFont /{name} /CIDSystemInfo "
             f"<< /Registry (Adobe) /Ordering (Identity) /Supplement 0 >> "
             f"/FontDescriptor {n + 2} 0 R /W [{widths}] /CIDToGIDMap /Identity >>").encode(),
            (f"<< /Type /FontDescriptor /FontName /{name} /Flags {96 if f.italic else 32} "
             f"/FontBBox [{' '.join(str(round(v * k)) for v in f.bbox)}] "
             f"/ItalicAngle {f.italic:.1f} /Ascent {round(f.ascent * k)} "
             f"/Descent {round(f.descent * k)} /CapHeight {round(f.cap * k)} /StemV 80 "
             f"/FontFile2 {n + 3} 0 R >>").encode(),
            stream(zlib.compress(program), f" /Length1 {len(program)}"),
            stream(zlib.compress(to_unicode(f).encode()))]
    out, offsets = bytearray(b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n"), []
    for i, body in enumerate(objs, 1):
        offsets.append(len(out))
        out += f"{i} 0 obj\n".encode() + body + b"\nendobj\n"
    xref = len(out)
    out += f"xref\n0 {len(objs) + 1}\n0000000000 65535 f \n".encode()
    out += "".join(f"{o:010d} 00000 n \n" for o in offsets).encode()
    out += (f"trailer\n<< /Size {len(objs) + 1} /Root 1 0 R /Info 5 0 R >>\n"
            f"startxref\n{xref}\n%%EOF\n").encode()
    with open(path, "wb") as fh:
        fh.write(out)


os.makedirs(OUT_DIR, exist_ok=True)
write_pdf(OUT_FILE)
print("Diagram saved to", OUT_FILE)