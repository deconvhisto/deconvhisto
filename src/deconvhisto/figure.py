"""Virtual tissue section ("deconvolution histology") as a standalone SVG.

Each circle is a virtual cell. The number of cells of a population is
proportional to its fraction, the ring colour identifies the population and
the fill encodes the estimated expression of the gene in that population.
Populations in which the gene is not detected are filled in neutral grey. Cell positions are a drawing
convention, not spatial data.
"""
from __future__ import annotations

import math
from html import escape

import numpy as np

SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6"]
OTHER, NODATA, SURFACE, INK, INK2 = "#898781", "#d3d2cb", "#fcfcfb", "#0b0b0b", "#52514e"
RAMP = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]


def _hilbert(n, x, y):
    d, s = 0, n >> 1
    while s > 0:
        rx, ry = int((x & s) > 0), int((y & s) > 0)
        d += s * s * ((3 * rx) ^ ry)
        if ry == 0:
            if rx == 1:
                x, y = n - 1 - x, n - 1 - y
            x, y = y, x
        s >>= 1
    return d


def _layout(n_cells, seed=11):
    rng = np.random.default_rng(seed)
    d = math.sqrt(2.66 / (n_cells * 0.866))
    pts, row, y = [], 0, -1.1
    while y <= 1.1:
        x = -1.1 + (d / 2 if row % 2 else 0)
        while x <= 1.1:
            px, py = x + (rng.random() - 0.5) * d * 0.28, y + (rng.random() - 0.5) * d * 0.28
            th = math.atan2(py, px)
            rr = 0.92 * (1 + 0.07 * math.sin(3 * th + 0.6) + 0.04 * math.sin(5 * th + 2))
            if math.hypot(px, py) <= rr:
                gx = max(0, min(63, int((px + 1.1) / 2.2 * 64)))
                gy = max(0, min(63, int((py + 1.1) / 2.2 * 64)))
                pts.append((_hilbert(64, gx, gy), 150 + px * 138, 150 + py * 138, d * 138 * (0.40 + 0.05 * rng.random())))
            x += d
        y += d * 0.866
        row += 1
    pts.sort()
    return pts


def _counts(fr, n):
    raw = np.nan_to_num(np.asarray(fr, float)) * n
    c = np.floor(raw).astype(int)
    for i in np.argsort(-(raw - c), kind="stable")[: n - c.sum()]:
        c[i] += 1
    return c


def _ramp(t):
    t = min(1.0, max(0.0, t if math.isfinite(t) else 0.0))
    x = t * (len(RAMP) - 1)
    i = min(len(RAMP) - 2, int(x))
    f = x - i
    a, b = (tuple(int(h[j:j + 2], 16) for j in (1, 3, 5)) for h in (RAMP[i], RAMP[i + 1]))
    return "rgb(%d,%d,%d)" % tuple(round(a[j] + (b[j] - a[j]) * f) for j in range(3))


def type_color(k, names, other_name):
    return OTHER if names[k] == other_name or k >= 7 else SERIES[k]


def tissue_svg(panels, names, gene=None, other_name="Other populations", n_cells=650):
    """panels: list of dict(title, sub, fractions, expression or None, cls or None)."""
    pts = _layout(n_cells)
    vals = [v for p in panels if p.get("expression") is not None
            for v, c in zip(p["expression"], p.get("cls", [0] * len(names))) if c < 2]
    hi_lin = max(vals) if vals else 0.0
    hi = max(1e-9, math.log2(hi_lin + 1))
    W, H = 300 * len(panels), 340 + 40 + 22 * math.ceil(len(names) / 3) + 28
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
         f'font-family="system-ui,sans-serif"><rect width="100%" height="100%" fill="{SURFACE}"/>']
    title = f"Expression of {gene} in cell populations" if gene else "Estimated cell composition"
    o.append(f'<text x="12" y="24" font-size="15" font-weight="600" fill="{INK}">{escape(title)}</text>')
    for pi, p in enumerate(panels):
        c = _counts(p["fractions"], len(pts))
        asg = np.repeat(np.arange(len(c)), c)
        o.append(f'<g transform="translate({pi * 300},40)"><text x="12" y="14" font-size="13" font-weight="600" '
                 f'fill="{INK}">{escape(str(p["title"]))}</text><text x="12" y="30" font-size="11" fill="{INK2}">'
                 f'{escape(str(p.get("sub", "")))}</text><g transform="translate(0,36)">')
        cx, cy = np.zeros(len(c)), np.zeros(len(c))
        for (_, x, y, r), t in zip(pts, asg):
            cx[t] += x
            cy[t] += y
            col = type_color(t, names, other_name)
            if p.get("expression") is None:
                o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}" fill="{col}"/>')
            else:
                unstable = p.get("cls") is not None and p["cls"][t] >= 2
                fill = NODATA if unstable else _ramp(math.log2(p["expression"][t] + 1) / hi)
                o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r - 0.7:.1f}" fill="{fill}" stroke="{col}" stroke-width="1.4"/>')
        for t in [i for i in np.argsort(-c, kind="stable")[:4] if c[i] / len(pts) >= 0.12]:
            x, y = max(52, min(248, cx[t] / c[t])), cy[t] / c[t]
            o.append(f'<g text-anchor="middle" fill="{INK}" stroke="{SURFACE}" stroke-width="3.5" stroke-linejoin="round" '
                     f'paint-order="stroke"><text x="{x:.0f}" y="{y:.0f}" font-size="11.5" font-weight="600">{escape(names[t])}</text>'
                     f'<text x="{x:.0f}" y="{y + 13:.0f}" font-size="11">{100 * p["fractions"][t]:.1f}%</text></g>')
        o.append("</g></g>")
    y0 = 40 + 340 + 12
    for k, nm in enumerate(names):
        x, y = 12 + (k % 3) * max(100, W / 3), y0 + 22 * (k // 3)
        o.append(f'<circle cx="{x + 5}" cy="{y - 4}" r="5" fill="{type_color(k, names, other_name)}"/>'
                 f'<text x="{x + 16}" y="{y}" font-size="12" fill="{INK2}">{escape(nm)}</text>')
    if gene:
        y = y0 + 22 * math.ceil(len(names) / 3) + 6
        for i in range(60):
            o.append(f'<rect x="{30 + i * 2.5:.1f}" y="{y - 9}" width="2.6" height="10" fill="{_ramp(i / 59)}"/>')
        o.append(f'<text x="12" y="{y}" font-size="11" fill="{INK2}">0</text><text x="186" y="{y}" font-size="11" fill="{INK2}">'
                 f'{hi_lin:.3g} estimated expression, log scale; grey fill: not detected</text>')
    o.append("</svg>")
    return "".join(o)


def _stars(q):
    if q is None or not math.isfinite(q):
        return ""
    return "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else ""


def _bubble_r(f):
    f = f if f is not None and math.isfinite(f) else 0.0
    return max(2.5, min(19.0, 27.0 * math.sqrt(max(0.0, f))))


SYMBOLS = ["#", "†", "‡", "§", "¶", "‖"]


def _lum(col):
    if col.startswith("rgb("):
        v = [int(x) for x in col[4:-1].split(",")]
    else:
        v = [int(col[i:i + 2], 16) for i in (1, 3, 5)]
    return (0.2126 * v[0] + 0.7152 * v[1] + 0.0722 * v[2]) / 255


def bubble_svg(names, groups, fractions, genes=None, frac_q=None, ref=0, other_name="Other populations"):
    """Bubble chart: populations in rows, groups in columns, one panel per gene.

    names: populations. groups: group names. fractions: G x K mean fractions.
    genes: dict gene -> dict(mu: G x K, cls: G x K, q: pair q-values or None).
    frac_q: pair q-values of the fraction differences, or None.
    Pair q-values are a dict {(a, b): array of K q-values} for groups a < b.

    Circle area is the mean cell fraction; fill is the estimated expression, scaled
    within each gene; the outline shows reliability (solid reliable, dashed uncertain,
    empty dotted circle not detected). Symbols inside a circle mark significant
    differences from the groups shown to its left: asterisks against the reference
    group (*, **, *** for q < 0.05, 0.01, 0.001) and one further symbol per other group.
    """
    genes = genes or {}
    fractions = np.asarray(fractions, float)
    G, K = fractions.shape
    order = [ref] + [g for g in range(G) if g != ref]
    LW = min(210, 26 + 6.8 * max(len(n) for n in names))
    CW, top, RH = 46, 104, 40
    PW = G * CW + 24
    W = max(640, LW + (len(genes) + 1) * PW + 12)
    yL = top + K * RH + 26
    H = yL + (128 if G > 1 else 92)
    MUTED, GRID = "#898781", "#e1e0d9"
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W:.0f} {H}" width="{W:.0f}" height="{H}" font-family="system-ui,sans-serif">',
         '<defs><linearGradient id="bubbleRamp" x1="0" x2="1" y1="0" y2="0">'
         + "".join(f'<stop offset="{t}" stop-color="{_ramp(t)}"/>' for t in (0, .17, .33, .5, .67, .83, 1))
         + '</linearGradient></defs>', f'<rect width="100%" height="100%" fill="{SURFACE}"/>']
    for k, nm in enumerate(names):
        cy = top + k * RH + RH / 2
        o.append(f'<line x1="{LW:.0f}" x2="{W - 8:.0f}" y1="{cy}" y2="{cy}" stroke="{GRID}"/>'
                 f'<text x="{LW - 10:.0f}" y="{cy + 4}" text-anchor="end" font-size="12.5" fill="{INK}">{escape(nm)}</text>')
    panels = [(None, None)] + list(genes.items())
    for j, (gene, d) in enumerate(panels):
        x0 = LW + j * PW
        mxv, hi = 0.0, 1.0
        if d is not None:
            mu, cls = np.asarray(d["mu"], float), np.asarray(d["cls"], int)
            det = mu[cls < 2]
            mxv = float(det.max()) if det.size else 0.0
            hi = max(1e-9, math.log2(mxv + 1))
            o.append(f'<line x1="{x0 - 10:.0f}" x2="{x0 - 10:.0f}" y1="{top - 6}" y2="{top + K * RH}" stroke="{GRID}"/>')
        o.append(f'<text x="{x0 + G * CW / 2:.0f}" y="18" text-anchor="middle" font-size="13" font-weight="600" fill="{INK}">'
                 f'{escape("Cell fractions" if d is None else str(gene))}</text><text x="{x0 + G * CW / 2:.0f}" y="33" text-anchor="middle" '
                 f'font-size="10.5" fill="{INK2}">{"size only" if d is None else f"colour: 0 to {mxv:.3g}"}</text>')
        qs = frac_q if d is None else d.get("q")
        for c, g in enumerate(order):
            cx = x0 + c * CW + CW / 2
            gn = groups[g] if len(groups[g]) <= 13 else groups[g][:12] + "…"
            bold = ' font-weight="600"' if g == ref and G > 1 else ""
            o.append(f'<text transform="translate({cx - 3:.0f},{top - 12}) rotate(-38)" font-size="11" fill="{INK if bold else INK2}"{bold}>{escape(gn)}</text>')
            for k in range(K):
                y = top + k * RH + RH / 2
                rad = _bubble_r(fractions[g, k])
                if d is None:
                    fillc = type_color(k, names, other_name)
                    att = f'fill="{fillc}" stroke="{SURFACE}" stroke-width="1"'
                elif cls[g, k] >= 2:
                    fillc = SURFACE
                    att = f'fill="{SURFACE}" stroke="{MUTED}" stroke-width="1.2" stroke-dasharray="2 2.5"'
                else:
                    dash = ' stroke-dasharray="4 2.5"' if cls[g, k] == 1 else ""
                    fillc = _ramp(math.log2(mu[g, k] + 1) / hi)
                    att = f'fill="{fillc}" stroke="{INK}" stroke-width="{1.4 if cls[g, k] == 0 else 1.2}"{dash}'
                o.append(f'<circle cx="{cx:.0f}" cy="{y}" r="{rad:.1f}" {att}/>')
                marks = ["", ""]
                for c2 in range(c):  # groups shown to the left of this one
                    g2 = order[c2]
                    q = None if qs is None else qs.get((min(g, g2), max(g, g2)))
                    if q is None:
                        continue
                    if c2 == 0:
                        marks[0] = _stars(float(q[k]))
                    elif float(q[k]) < 0.05 and c2 - 1 < len(SYMBOLS):
                        marks[1] += SYMBOLS[c2 - 1]
                marks = [t for t in marks if t]
                if marks:  # centred in the circle; on small circles they overflow, so they get a halo
                    fs = max(9.0, min(13.0, rad * 0.82))
                    small = rad < 8
                    tc = INK if small else ("#ffffff" if _lum(fillc) < 0.5 else "#0b0b0b")
                    halo = f' stroke="{SURFACE}" stroke-width="2.6" stroke-linejoin="round" paint-order="stroke"' if small else ""
                    for li, tx in enumerate(marks):
                        yy = y + (0 if len(marks) == 1 else (-0.5 if li == 0 else 0.5) * fs) + (fs * 0.2 if tx[0] == "*" else 0)
                        o.append(f'<text x="{cx:.0f}" y="{yy:.1f}" text-anchor="middle" dominant-baseline="central" font-size="{fs:.1f}" '
                                 f'font-weight="700" fill="{tc}"{halo}>{escape(tx)}</text>')
    t11 = f'font-size="11" fill="{INK2}"'
    o.append(f'<text x="14" y="{yL}" font-size="11" font-weight="600" fill="{INK}">Circle area: mean cell fraction</text>')
    for i, f in enumerate((0.05, 0.2, 0.4)):
        rr, xx = _bubble_r(f), 36 + i * 74
        o.append(f'<circle cx="{xx}" cy="{yL + 30}" r="{rr:.1f}" fill="none" stroke="{INK2}"/><text x="{xx + rr + 5:.0f}" y="{yL + 34}" {t11}>{round(100 * f)}%</text>')
    x = 250
    o.append(f'<text x="{x}" y="{yL}" font-size="11" font-weight="600" fill="{INK}">Fill: estimated expression, scaled within each gene</text>'
             f'<rect x="{x}" y="{yL + 22}" width="150" height="11" rx="5" fill="url(#bubbleRamp)" stroke="{GRID}"/>'
             f'<text x="{x}" y="{yL + 48}" {t11}>0</text><text x="{x + 150}" y="{yL + 48}" text-anchor="end" {t11}>gene maximum (log scale)</text>')
    y2 = yL + 66
    o.append(f'<circle cx="{x + 7}" cy="{y2}" r="6.5" fill="{_ramp(0.6)}" stroke="{INK}" stroke-width="1.4"/><text x="{x + 19}" y="{y2 + 4}" {t11}>reliable</text>'
             f'<circle cx="{x + 87}" cy="{y2}" r="6.5" fill="{_ramp(0.6)}" stroke="{INK}" stroke-width="1.2" stroke-dasharray="4 2.5"/><text x="{x + 99}" y="{y2 + 4}" {t11}>uncertain</text>'
             f'<circle cx="{x + 177}" cy="{y2}" r="6.5" fill="{SURFACE}" stroke="{MUTED}" stroke-width="1.2" stroke-dasharray="2 2.5"/><text x="{x + 189}" y="{y2 + 4}" {t11}>not detected</text>')
    if G > 1:
        others = [f"{SYMBOLS[i]} versus {escape(groups[g])}" for i, g in enumerate(order[1:G - 1][:len(SYMBOLS)])]
        extra = ("      " + "      ".join(others) + "  (q &lt; 0.05)") if others else ""
        o.append(f'<text x="14" y="{yL + 98}" font-size="11" font-weight="600" fill="{INK}">Symbols inside the circles: significant difference from another group</text>'
                 f'<text x="14" y="{yL + 115}" xml:space="preserve" {t11}>*  **  ***  versus {escape(groups[ref])} (q &lt; 0.05, 0.01, 0.001){extra}</text>')
    o.append("</svg>")
    return "".join(o)
