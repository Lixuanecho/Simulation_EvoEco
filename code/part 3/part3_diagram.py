# ==============================================================================
#  Part 3: conceptual diagram (Fig. 1) of the model and workflow
# ------------------------------------------------------------------------------
#  Run from the project root:   python3 "code/part 3/part3_diagram.py"
#  Output:  results/part 3 figures/part3_conceptual_diagram.svg
#  Then convert (librsvg), e.g.
#    rsvg-convert -f pdf -o "results/part 3 figures/part3_conceptual_diagram.pdf" \
#                 "results/part 3 figures/part3_conceptual_diagram.svg"
#  or open the SVG in Inkscape / PowerPoint and export.
#
#  Python standard library only. The drawing is 16 cm wide (the text width of
#  an A4 page with 2.5 cm margins); one drawing unit = 0.5 pt, so a font size of
#  15 units prints at 7.5 pt. Insert at 100% width; do not scale.
# ==============================================================================

import os
import random

W, H = 907, 444                       # drawing units (1 unit = 0.5 pt)
BL, OR, GR = "#08519C", "#D94801", "#0F7337"   # Exp 1-3, as in the results figure
INK, MUTE, LINE = "#1f1f1f", "#575757", "#9a9a9a"
SPECIES = ["#8C510A", "#BF812D", "#DFC27D", "#80CDC1", "#35978F", "#01665E",
           "#762A83", "#9970AB", "#C2A5CF", "#E08214", "#5AAE61", "#B2182B"]
rng = random.Random(4)
weights = [1 / i ** 1.15 for i in range(1, 13)]   # many rare species, few common
svg = []


# ---- drawing helpers -----------------------------------------------------------
def text(x, y, s, size=15, weight="normal", anchor="start", col=INK, style="normal"):
    svg.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" '
               f'font-style="{style}" text-anchor="{anchor}" fill="{col}">{s}</text>')


def box(x, y, w, h, stroke=LINE, fill="#ffffff", r=9, sw=1.4, dash=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" '
               f'fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{d}/>')


def arrow(x1, y1, x2, y2, col=MUTE, sw=2.0):
    svg.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{col}" '
               f'stroke-width="{sw}" marker-end="url(#head)"/>')


def dot(cx, cy, r, col):
    svg.append(f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="{col}"/>')


def species():
    return SPECIES[rng.choices(range(12), weights=weights)[0]]


def fragments(x, y, n, col, linked=False, size=15, gap=6):
    """A row of n small habitat fragments, each holding one individual."""
    for i in range(n):
        xi = x + i * (size + gap)
        box(xi, y, size, size, stroke=col, sw=1.8, r=2.5)
        dot(xi + size / 2, y + size / 2, 3.6, species())
        if linked and i < n - 1:          # dispersal links between fragments
            a, b = xi + size - 2, xi + size + gap + 2
            svg.append(f'<path d="M{a},{y + 1} Q{(a + b) / 2},{y - 11} {b},{y + 1}" '
                       f'fill="none" stroke="{col}" stroke-width="1.4"/>')


svg.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="16cm" '
           f'height="{H * 0.5 / 28.3465:.2f}cm" viewBox="0 0 {W} {H}" '
           f'font-family="Helvetica, Arial, FreeSans, sans-serif">')
svg.append('<defs><marker id="head" viewBox="0 0 10 10" refX="9" refY="5" '
           'markerWidth="5" markerHeight="5" orient="auto-start-reverse">'
           f'<path d="M0,0 L10,5 L0,10 z" fill="{MUTE}"/></marker></defs>')
svg.append(f'<rect width="{W}" height="{H}" fill="#ffffff"/>')

# ---- row A: the model, left to right ------------------------------------------
y0, bw, gap = 8, 203, 28
bx = [8 + i * (bw + gap) for i in range(4)]
for x in bx:
    box(x, y0, bw, 262)
for i in range(3):
    arrow(bx[i] + bw + 3, y0 + 131, bx[i + 1] - 4, y0 + 131)

# 1. pre-loss landscape
x = bx[0]
text(x + 12, y0 + 26, "1  Before loss", 18, "bold")
for i in range(13):
    for j in range(7):
        dot(x + 26.5 + i * 12.5, y0 + 46 + j * 12.5, 4.1, species())
text(x + 12, y0 + 150, "J₀ = 5,000 individuals")
text(x + 12, y0 + 169, "θ₀ = 10 or 40")
text(x + 12, y0 + 193, "neutral equilibrium from", 14, col=MUTE)
text(x + 12, y0 + 211, "Part 2 coalescence", 14, col=MUTE)
text(x + 12, y0 + 246, "1 colour = 1 species", 14, col=MUTE, style="italic")

# 2. habitat loss: the three landscape layouts
x = bx[1]
text(x + 12, y0 + 26, "2  Habitat loss", 18, "bold")
box(x + 22, y0 + 46, 46, 46, stroke=BL, sw=2.2, r=3)
for i in range(3):
    for j in range(3):
        dot(x + 32 + i * 13, y0 + 56 + j * 13, 4.1, species())
text(x + 96, y0 + 64, "Exp 1", 15, "bold")
text(x + 96, y0 + 82, "one remnant", 14)
fragments(x + 10, y0 + 126, 4, OR)
text(x + 96, y0 + 122, "Exp 2", 15, "bold")
text(x + 96, y0 + 140, "k isolated", 14)
text(x + 96, y0 + 157, "fragments", 14)
fragments(x + 10, y0 + 196, 4, GR, linked=True)
text(x + 96, y0 + 192, "Exp 3", 15, "bold")
text(x + 96, y0 + 210, "k fragments", 14)
text(x + 96, y0 + 227, "+ dispersal m", 14)
text(x + 12, y0 + 252, "J individuals kept at random", 14, col=MUTE)

# 3. one neutral death-birth step
x = bx[2]
text(x + 12, y0 + 26, "3  Neutral step", 18, "bold")
box(x + 10, y0 + 42, 96, 76, stroke=OR, sw=2.0, r=5)              # same fragment
box(x + 120, y0 + 42, 72, 76, stroke=LINE, sw=1.5, r=5, dash="5,3")  # another one
for i in range(3):
    for j in range(3):
        if (i, j) not in [(1, 1), (2, 0)]:      # (1, 1) dies; (2, 0) left clear for the arrow
            dot(x + 28 + i * 30, y0 + 58 + j * 22, 6.5, species())
for i in range(3):
    for j in range(3):
        dot(x + 136 + i * 20, y0 + 58 + j * 22, 6.0, species())
dx, dy = x + 58, y0 + 80                                            # the death
svg.append(f'<circle cx="{dx}" cy="{dy}" r="7" fill="#ffffff" stroke="{INK}" stroke-width="1.6"/>')
svg.append(f'<path d="M{dx - 4.5},{dy - 4.5} L{dx + 4.5},{dy + 4.5} M{dx + 4.5},{dy - 4.5} '
           f'L{dx - 4.5},{dy + 4.5}" stroke="{INK}" stroke-width="1.8"/>')
svg.append(f'<circle cx="{x + 88}" cy="{y0 + 102}" r="9.5" fill="none" stroke="{INK}" stroke-width="1.3"/>')
svg.append(f'<path d="M{x + 81},{y0 + 96} Q{x + 72},{y0 + 92} {dx + 8},{dy + 6}" fill="none" '
           f'stroke="{INK}" stroke-width="1.5" marker-end="url(#head)"/>')
svg.append(f'<circle cx="{x + 156}" cy="{y0 + 80}" r="9" fill="none" stroke="{INK}" stroke-width="1.3"/>')
svg.append(f'<path d="M{x + 147},{y0 + 76} Q{x + 105},{y0 + 52} {dx + 8},{dy - 5}" fill="none" '
           f'stroke="{INK}" stroke-width="1.5" stroke-dasharray="4,2.5" marker-end="url(#head)"/>')
# key to the two arrows: where the parent comes from, with its probability
svg.append(f'<path d="M{x + 12},{y0 + 133} L{x + 34},{y0 + 133}" stroke="{INK}" stroke-width="1.5"/>')
svg.append(f'<path d="M{x + 12},{y0 + 151} L{x + 34},{y0 + 151}" stroke="{INK}" stroke-width="1.5" '
           f'stroke-dasharray="4,2.5"/>')
text(x + 40, y0 + 137, "same fragment (1 − m)", 14)
text(x + 40, y0 + 155, "another fragment (m)", 14)
text(x + 12, y0 + 184, "× dies and is replaced by")
text(x + 12, y0 + 202, "the offspring of a parent")
text(x + 12, y0 + 226, "1 generation = J/2 steps", 14, col=MUTE)
text(x + 12, y0 + 244, "no speciation after loss", 14, col=MUTE)

# 4. responses
x = bx[3]
text(x + 12, y0 + 26, "4  Responses", 18, "bold")
ox, oy = x + 22, y0 + 128                                          # mini-plot origin
svg.append(f'<path d="M{ox},{y0 + 42} L{ox},{oy} L{x + 192},{oy}" fill="none" stroke="{INK}" stroke-width="1.3"/>')
svg.append(f'<path d="M{ox + 2},{y0 + 50} C{ox + 48},{y0 + 52} {ox + 72},{y0 + 78} {ox + 92},{y0 + 90} '
           f'S{ox + 128},{y0 + 98} {x + 190},{y0 + 98}" fill="none" stroke="{INK}" stroke-width="2.2"/>')
svg.append(f'<path d="M{ox + 2},{y0 + 50} C{ox + 22},{y0 + 92} {ox + 42},{y0 + 118} {x + 190},{y0 + 122}" '
           f'fill="none" stroke="{INK}" stroke-width="1.6" stroke-dasharray="5,3"/>')
half = (y0 + 50 + oy) / 2
svg.append(f'<path d="M{ox},{half} L{ox + 90},{half} L{ox + 90},{oy}" fill="none" stroke="{MUTE}" '
           f'stroke-width="1.1" stroke-dasharray="2,2"/>')
text(ox + 90, oy + 15, "t½", 14, anchor="middle", col=MUTE)
text(x + 190, oy + 15, "log time", 14, anchor="end", col=MUTE)
text(x + 186, y0 + 92, "γ", 15, anchor="end")
text(x + 186, y0 + 116, "α", 15, anchor="end")
text(x + 12, y0 + 166, "γ  landscape richness", 14)
text(x + 12, y0 + 184, "α  mean per fragment", 14)
text(x + 12, y0 + 202, "t½  time to lose half", 14)
text(x + 12, y0 + 230, "vs coalescent theory", 14, col=MUTE)

# ---- row B: the iterative path through the three experiments --------------------
y1 = y0 + 262 + 14
BW, xs = 186, [8, 272, 536]
steps = [(BL, "Exp 1  Habitat amount", "How fast is debt paid?", "J = 100–2,000"),
         (OR, "Exp 2  Fragmentation", "Does splitting matter?", "J = 500, k = 1–100"),
         (GR, "Exp 3  Connectivity", "Can dispersal rescue?", "k = 10, 50; m = 0–1")]
for x, (col, l1, l2, l3) in zip(xs, steps):
    box(x, y1, BW, 88, stroke=col, sw=2.2, r=10)
    text(x + 12, y1 + 26, l1, 15, "bold")
    text(x + 12, y1 + 49, l2, 14)
    text(x + 12, y1 + 71, l3, 14, col=MUTE)
for i, label in enumerate(["J = 500", "k = 10, 50"]):   # what each experiment passed on
    a, b = xs[i] + BW + 3, xs[i + 1] - 4
    arrow(a, y1 + 52, b, y1 + 52)
    text((a + b) / 2, y1 + 40, label, 14, anchor="middle")
arrow(xs[2] + BW + 3, y1 + 44, 744, y1 + 44)
box(748, y1, 156, 88, stroke=INK, sw=1.6, r=10, fill="#f6f6f6")
text(760, y1 + 26, "Answer", 15, "bold")
text(760, y1 + 49, "γ and α half-lives", 14)
text(760, y1 + 71, "→ Fig. 2", 14, col=MUTE)

# ---- row C: high-throughput computing ---------------------------------------------
y2 = y1 + 88 + 12
box(8, y2, 896, 52, stroke="#cfcfcf", fill="#f3f3f3", r=8)
text(22, y2 + 21, "High-throughput computing", 15, "bold")
text(232, y2 + 21, "one PBS array per experiment: 50 jobs × 4 replicates = 200 replicates per scenario", 14)
text(22, y2 + 41, "local test before each submission  ·  raw .rda  →  summary .rda  →  Fig. 2", 14,
     col=MUTE)

svg.append("</svg>")
out_dir = os.path.join("results", "part 3 figures")
os.makedirs(out_dir, exist_ok=True)
out_file = os.path.join(out_dir, "part3_conceptual_diagram.svg")
with open(out_file, "w", encoding="utf-8") as f:
    f.write("\n".join(svg))
print("Diagram saved to", out_file)
