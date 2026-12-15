"""Original SVG artwork for GenomeAlign Studio (generated, no external images)."""

from __future__ import annotations

import math
from functools import lru_cache

FOREST = "#142820"
MOSS = "#304B3C"
SAGE = "#C4E6AD"
IVORY = "#F5F3E9"
GOLD = "#B99762"
LEAF = "#5E8B6E"


def _strand_segments(cx, amplitude, period, phase, y0, y1, step=3):
    """Splits a helix strand into front/back runs for a depth effect."""
    segments, current, front = [], [], None
    y = y0
    while y <= y1:
        angle = 2 * math.pi * (y - y0) / period + phase
        x = cx + amplitude * math.sin(angle)
        is_front = math.cos(angle) >= 0
        if front is None:
            front = is_front
        if is_front != front and current:
            current.append((x, y))
            segments.append((front, current))
            current = [(x, y)]
            front = is_front
        else:
            current.append((x, y))
        y += step
    if current:
        segments.append((front, current))
    return segments


def _path(points):
    head, *rest = points
    return f"M{head[0]:.1f},{head[1]:.1f} " + " ".join(f"L{x:.1f},{y:.1f}" for x, y in rest)


@lru_cache(maxsize=None)
def helix_svg(width=520, height=600, cx=260, amplitude=96, period=300, y0=40, y1=560,
              rungs=26, background=True) -> str:
    pairs = ["AT", "CG", "GC", "TA", "CG", "AT", "GC", "TA"]
    pair_colors = {"A": SAGE, "T": "#E6F2DC", "C": GOLD, "G": "#E2CFA8"}
    parts = [f'<svg viewBox="0 0 {width} {height}" xmlns="http://www.w3.org/2000/svg" '
             f'role="img" aria-label="Stylised DNA double helix">']
    if background:
        parts.append(
            f'<defs><radialGradient id="glow" cx="50%" cy="45%" r="60%">'
            f'<stop offset="0%" stop-color="{MOSS}"/><stop offset="100%" stop-color="{FOREST}"/>'
            f'</radialGradient></defs>'
            f'<path d="M72,24 C190,-6 380,8 470,64 C540,108 528,250 508,350 '
            f'C488,452 520,540 430,580 C330,622 170,600 92,560 C14,520 0,420 12,300 '
            f'C24,180 -10,48 72,24 Z" fill="url(#glow)"/>')
        for i in range(9):
            for j in range(11):
                x, y = 60 + i * 50, 60 + j * 50
                parts.append(f'<circle cx="{x}" cy="{y}" r="1.4" fill="{SAGE}" opacity="0.16"/>')
    # Back strands first, then rungs, then front strands.
    strands = [(_strand_segments(cx, amplitude, period, 0.0, y0, y1), SAGE),
               (_strand_segments(cx, amplitude, period, math.pi, y0, y1), GOLD)]
    for segments, colour in strands:
        for front, points in segments:
            if not front and len(points) > 1:
                parts.append(f'<path d="{_path(points)}" stroke="{colour}" stroke-width="5" '
                             f'fill="none" stroke-linecap="round" opacity="0.38"/>')
    for k in range(rungs):
        y = y0 + 10 + k * (y1 - y0 - 20) / (rungs - 1)
        angle = 2 * math.pi * (y - y0) / period
        xa = cx + amplitude * math.sin(angle)
        xb = cx + amplitude * math.sin(angle + math.pi)
        depth = 0.45 + 0.55 * abs(math.cos(angle))
        left, right = pairs[k % len(pairs)]
        mid = (xa + xb) / 2
        parts.append(f'<line x1="{xa:.1f}" y1="{y:.1f}" x2="{mid:.1f}" y2="{y:.1f}" '
                     f'stroke="{pair_colors[left]}" stroke-width="4" stroke-linecap="round" '
                     f'opacity="{depth:.2f}"/>')
        parts.append(f'<line x1="{mid:.1f}" y1="{y:.1f}" x2="{xb:.1f}" y2="{y:.1f}" '
                     f'stroke="{pair_colors[right]}" stroke-width="4" stroke-linecap="round" '
                     f'opacity="{depth:.2f}"/>')
    for segments, colour in strands:
        for front, points in segments:
            if front and len(points) > 1:
                parts.append(f'<path d="{_path(points)}" stroke="{colour}" stroke-width="7" '
                             f'fill="none" stroke-linecap="round"/>')
    if background:
        labels = [("A", 70, 150), ("T", 452, 120), ("C", 84, 430), ("G", 440, 470), ("N", 470, 300)]
        for letter, x, y in labels:
            parts.append(f'<text x="{x}" y="{y}" font-family="JetBrains Mono, monospace" '
                         f'font-size="22" font-weight="600" fill="{SAGE}" opacity="0.55">{letter}</text>')
    parts.append("</svg>")
    return "".join(parts)


LOGO_MARK = (
    f'<svg viewBox="0 0 40 40" width="34" height="34" xmlns="http://www.w3.org/2000/svg" aria-hidden="true">'
    f'<rect width="40" height="40" rx="12" fill="{FOREST}"/>'
    f'<path d="M13 8 C27 14 27 26 13 32" stroke="{SAGE}" stroke-width="3" fill="none" stroke-linecap="round"/>'
    f'<path d="M27 8 C13 14 13 26 27 32" stroke="{GOLD}" stroke-width="3" fill="none" stroke-linecap="round"/>'
    f'<path d="M16 13 H24 M15 20 H25 M16 27 H24" stroke="{IVORY}" stroke-width="2" stroke-linecap="round" opacity=".85"/>'
    f'</svg>'
)


def _icon(body: str, size: int = 28) -> str:
    return (f'<svg viewBox="0 0 24 24" width="{size}" height="{size}" fill="none" stroke="currentColor" '
            f'stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round" '
            f'xmlns="http://www.w3.org/2000/svg" aria-hidden="true">{body}</svg>')


ICONS = {
    "search": _icon('<circle cx="10.5" cy="10.5" r="6.5"/><path d="M15.5 15.5 21 21"/>'
                    '<path d="M8 7.5c3 1 3 5 0 6M13 7.5c-3 1-3 5 0 6"/>'),
    "pairwise": _icon('<path d="M3 7h18M3 17h18"/><path d="M6 7v10M10 7v10M14 7v4M18 7v10"/>'
                      '<path d="M14 14v3"/>'),
    "library": _icon('<path d="M4 5h16M4 10h16M4 15h10M4 20h7"/><circle cx="18.5" cy="17.5" r="2.5"/>'),
    "performance": _icon('<path d="M4 20V10M9.5 20V4M15 20v-7M20.5 20V7"/>'),
    "about": _icon('<path d="M12 7v0M11 11h1v6h1"/><circle cx="12" cy="12" r="9"/>'),
    "cpu": _icon('<rect x="6" y="6" width="12" height="12" rx="2"/><path d="M9 2v3M15 2v3M9 19v3M15 19v3'
                 'M2 9h3M2 15h3M19 9h3M19 15h3"/>'),
    "arrow": _icon('<path d="M5 12h14M13 6l6 6-6 6"/>', 18),
}


def organic_blob(colour: str = SAGE, opacity: float = 0.5, width: int = 420) -> str:
    return (f'<svg viewBox="0 0 420 300" width="{width}" xmlns="http://www.w3.org/2000/svg" aria-hidden="true">'
            f'<path d="M64 40 C140 -10 300 0 372 58 C430 106 418 196 360 246 C292 304 152 312 82 262 '
            f'C14 214 -4 88 64 40 Z" fill="{colour}" opacity="{opacity}"/></svg>')


# ----------------------------------------------------------------- diagrams

def wavefront_diagram(n: int = 8, cell: int = 34) -> str:
    """Anti-diagonal dependencies: cells of one colour band are independent."""
    size = n * cell
    palette = ["#142820", "#304B3C", "#5E8B6E", "#8DB57A", "#C4E6AD"]
    parts = [f'<svg viewBox="-36 -30 {size + 60} {size + 64}" xmlns="http://www.w3.org/2000/svg" '
             f'role="img" aria-label="Anti-diagonal wavefront">']
    for i in range(n):
        for j in range(n):
            d = i + j
            colour = palette[d % len(palette)] if d < 9 else "#ECE8D8"
            klass = "" if d < 9 else ' class="empty"'
            text = IVORY if d < 9 and d % len(palette) < 3 else FOREST
            parts.append(f'<rect x="{j * cell}" y="{i * cell}" width="{cell - 3}" height="{cell - 3}" '
                         f'rx="6" fill="{colour}"{klass}/>')
            if d < 9:
                parts.append(f'<text x="{j * cell + (cell - 3) / 2}" y="{i * cell + cell / 2 + 3}" '
                             f'text-anchor="middle" font-size="12" font-family="Manrope" '
                             f'font-weight="700" fill="{text}">{d}</text>')
    parts.append(f'<text x="{size / 2}" y="-12" text-anchor="middle" font-size="13" '
                 f'font-family="Manrope" font-weight="700" class="ink" fill="{FOREST}">Sequence 2 →</text>')
    parts.append(f'<text x="-14" y="{size / 2}" text-anchor="middle" font-size="13" font-family="Manrope" '
                 f'font-weight="700" class="ink" fill="{FOREST}" transform="rotate(-90 -14 {size / 2})">Sequence 1 →</text>')
    parts.append(f'<text x="{size / 2}" y="{size + 26}" text-anchor="middle" font-size="11.5" '
                 f'font-family="Manrope" class="soft" fill="#3D5246">Same number = same step, computed in parallel</text>')
    parts.append("</svg>")
    return "".join(parts)


def mpi_blocks_diagram(ranks: int = 4, rows: int = 6) -> str:
    colours = ["#304B3C", "#5E8B6E", GOLD, "#A0553F"]
    w, h = 96, 30
    parts = [f'<svg viewBox="0 0 {ranks * (w + 22) + 10} {rows * h + 92}" xmlns="http://www.w3.org/2000/svg" '
             f'role="img" aria-label="MPI column-block decomposition">']
    for r in range(ranks):
        x = 10 + r * (w + 22)
        parts.append(f'<text x="{x + w / 2}" y="20" text-anchor="middle" font-size="13" '
                     f'font-family="Manrope" font-weight="700" class="ink" fill="{FOREST}">Rank {r}</text>')
        for k in range(rows):
            y = 32 + k * h
            opacity = 1.0 if k <= rows - 1 - r else 0.28
            parts.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h - 5}" rx="6" '
                         f'fill="{colours[r % 4]}" opacity="{opacity}"/>')
        if r < ranks - 1:
            for k in range(rows - 1 - r):
                y = 32 + k * h + (h - 5) / 2
                parts.append(f'<path d="M{x + w + 2},{y} L{x + w + 18},{y}" stroke="{FOREST}" class="inks" '
                             f'stroke-width="1.6" marker-end="url(#arrowhead)"/>')
    parts.insert(1, f'<defs><marker id="arrowhead" markerWidth="7" markerHeight="7" refX="6" refY="3.5" '
                    f'orient="auto"><path d="M0,0 L7,3.5 L0,7 Z" class="ink" fill="{FOREST}"/></marker></defs>')
    parts.append(f'<text x="10" y="{rows * h + 60}" font-size="12.5" font-family="Manrope" class="soft" fill="#3D5246">'
                 f'Each rank owns a column block; boundary columns flow right, chunk by chunk.</text>')
    parts.append(f'<text x="10" y="{rows * h + 80}" font-size="12.5" font-family="Manrope" class="soft" fill="#3D5246">'
                 f'Faded chunks are not yet computed: the pipeline fills like a wavefront.</text>')
    parts.append("</svg>")
    return "".join(parts)


def architecture_diagram() -> str:
    boxes = [
        (20, "Streamlit interface", "Pages · custom CSS · Plotly", IVORY, FOREST),
        (190, "Python orchestration", "validation · datasets · benchmarks", SAGE, FOREST),
        (360, "Native C++17 engines", "genome_align · genome_align_mpi", MOSS, IVORY),
        (530, "Data", "FASTA + JSON metadata · CSV results", "#E2CFA8", FOREST),
    ]
    parts = ['<svg viewBox="0 0 700 210" xmlns="http://www.w3.org/2000/svg" role="img" '
             'aria-label="System architecture">',
             f'<defs><marker id="arch-arrow" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto">'
             f'<path d="M0,0 L8,4 L0,8 Z" class="ink" fill="{FOREST}"/></marker></defs>']
    for x, title, subtitle, fill, ink in boxes:
        neutral = fill == IVORY          # follows the page theme; the coloured boxes keep their colours
        box_class = 'class="boxl" ' if neutral else ""
        text_class = 'class="ink" ' if neutral else ""
        parts.append(f'<rect x="{x}" y="40" width="150" height="104" rx="18" fill="{fill}" '
                     f'{box_class}stroke="{FOREST}" stroke-opacity=".18"/>')
        parts.append(f'<text x="{x + 75}" y="84" text-anchor="middle" font-family="Manrope" font-size="14" '
                     f'font-weight="800" {text_class}fill="{ink}">{title}</text>')
        ink = "var(--ink)" if neutral else ink
        parts.append(f'<foreignObject x="{x + 10}" y="94" width="130" height="44"><div '
                     f'xmlns="http://www.w3.org/1999/xhtml" style="font:500 11.5px Manrope,sans-serif;'
                     f'color:{ink};text-align:center;line-height:1.35;opacity:.9">{subtitle}</div>'
                     f'</foreignObject>')
    for x in (170, 340, 510):
        parts.append(f'<path d="M{x + 2},92 L{x + 18},92" stroke="{FOREST}" class="inks" stroke-width="2" '
                     f'marker-end="url(#arch-arrow)"/>')
    parts.append(f'<text x="350" y="184" text-anchor="middle" font-family="Manrope" font-size="12.5" '
                 f'class="soft" fill="#3D5246">Subprocess calls use argument lists, time limits and process-group cleanup; '
                 f'results return as JSON.</text>')
    parts.append("</svg>")
    return "".join(parts)
