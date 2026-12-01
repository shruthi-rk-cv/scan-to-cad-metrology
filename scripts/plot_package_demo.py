#!/usr/bin/env python3
"""Static SVG figures of the package demonstration (docs/package_inspection_demo.md).

    python3 -I scripts/plot_package_demo.py <results_root> [output_dir]

Reads <results_root>/summary.csv and, per case, <case>/operational/deviations.csv
and <case>/ground_truth_aligned/deviations.csv. Standard library only; optional
tooling under scripts/ (the C++ build never depends on it). Draws a top-down
view of the signed deviation of the evaluated points whose closest CAD point
lies on the top face (z >= 3.99 mm), averaged in 0.2 mm cells, on ONE colour
scale (+-0.20 mm, tolerance +-0.10 mm marked) for every panel. A failed
registration shows an explicit placeholder: no heatmap, no verdict.
Writes figure_operational.svg and figure_ground_truth_aligned.svg.
"""
import csv
import os
import sys
from xml.sax.saxutils import escape

RANGE = 0.20
TOL = 0.10
CELL = 0.2
PX = 14.0            # pixels per mm
PW, PH = 20 * PX + 40, 14 * PX + 92
OUTLINE = [(0, 0), (20, 0), (20, 10), (16, 14), (0, 14)]
NEG, MID, POS = (33, 102, 172), (247, 247, 247), (178, 24, 43)


def colour(v):
    t = max(-1.0, min(1.0, v / RANGE))
    a, b = (NEG, MID) if t < 0 else (POS, MID)
    w = abs(t)
    c = [round(b[i] + (a[i] - b[i]) * w) for i in range(3)]
    return "#%02x%02x%02x" % tuple(c)


def load_cells(path):
    sums = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            if r["point_disposition"] != "EVALUATED" or r["sign_state"] != "DETERMINED":
                continue
            if not r["signed_dev_mm"] or not r["z_cad_closest"]:
                continue
            if float(r["z_cad_closest"]) < 3.99:
                continue
            x, y = float(r["x_cad_aligned"]), float(r["y_cad_aligned"])
            k = (int(x // CELL), int(y // CELL))
            s = sums.setdefault(k, [0.0, 0])
            s[0] += float(r["signed_dev_mm"])
            s[1] += 1
    return {k: v[0] / v[1] for k, v in sums.items()}


def panel(ox, oy, title, subtitle, cells, placeholder=None):
    out = ['<g transform="translate(%g,%g)">' % (ox, oy)]
    out.append('<text x="20" y="16" class="t">%s</text>' % escape(title))
    out.append('<text x="20" y="32" class="s">%s</text>' % escape(subtitle))
    X0, Y0 = 20, 44

    def px(x, y):
        return X0 + x * PX, Y0 + (14 - y) * PX

    if cells is not None:
        for (i, j), v in sorted(cells.items()):
            x, y = i * CELL, j * CELL
            out.append('<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="%s"/>' % (
                *px(x, y + CELL), CELL * PX + 0.3, CELL * PX + 0.3, colour(v)))
    pts = " ".join("%.1f,%.1f" % px(x, y) for x, y in OUTLINE)
    out.append('<polygon points="%s" fill="none" stroke="#333" stroke-width="1.2"/>' % pts)
    if placeholder:
        out.append('<rect x="%g" y="%g" width="%g" height="%g" fill="#f2f2f2" stroke="#888" '
                   'stroke-dasharray="5 3"/>' % (X0 + 6, Y0 + 6, 20 * PX - 12, 14 * PX - 12))
        for n, line in enumerate(placeholder):
            out.append('<text x="%g" y="%g" class="s" text-anchor="middle">%s</text>' % (
                X0 + 10 * PX, Y0 + 5.5 * PX + 16 * n, escape(line)))
    out.append('</g>')
    return "\n".join(out)


def legend(ox, oy):
    out = ['<g transform="translate(%g,%g)">' % (ox, oy)]
    out.append('<text x="20" y="16" class="t">Scale and geometry</text>')
    out.append('<text x="20" y="32" class="s">signed deviation, mm (cell mean, top face)</text>')
    n, w, x0, y0 = 40, 280, 20, 52
    for i in range(n):
        v = -RANGE + 2 * RANGE * (i + 0.5) / n
        out.append('<rect x="%.2f" y="%d" width="%.2f" height="16" fill="%s"/>' % (
            x0 + i * w / n, y0, w / n + 0.3, colour(v)))
    for v in (-RANGE, -TOL, 0.0, TOL, RANGE):
        x = x0 + (v + RANGE) / (2 * RANGE) * w
        out.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#333"/>' % (x, y0, x, y0 + 21))
        out.append('<text x="%.1f" y="%d" class="s" text-anchor="middle">%+.2f</text>' % (x, y0 + 34, v))
    out.append('<text x="20" y="%d" class="s">Dashed ticks at +-0.10 mm mark the illustrative tolerance.</text>' % (y0 + 56))
    out.append('<text x="20" y="%d" class="s">Plan view of the nominal body: 20 x 14 mm, bevelled corner at (20,14).</text>' % (y0 + 74))
    out.append('<text x="20" y="%d" class="s">Defect centre (B, C, D): (6, 6). Case G: whole top face.</text>' % (y0 + 92))
    out.append('<text x="20" y="%d" class="s">Synthetic data; not a physical scanner or qualification.</text>' % (y0 + 110))
    out.append('</g>')
    return "\n".join(out)


def figure(root, rows, sub, label, path):
    cols = 4
    W = cols * PW
    H = 2 * PH + 30
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" '
             'font-family="sans-serif">' % (W, H, W, H),
             '<style>.t{font-size:13px;font-weight:bold;fill:#111}.s{font-size:11px;fill:#333}</style>',
             '<rect width="100%" height="100%" fill="#fff"/>',
             '<text x="10" y="18" class="t">%s</text>' % escape(label)]
    for n, r in enumerate(rows):
        ox, oy = (n % cols) * PW, 30 + (n // cols) * PH
        accepted = r["registration_accepted"] == "true"
        d = os.path.join(root, r["name"], sub, "deviations.csv")
        if sub == "operational":
            reg = "registration accepted" if accepted else "registration FAILED"
            verdict = r["verdict"]
        else:
            reg = "supplied ground-truth alignment"
            verdict = r["ref_verdict"]
        title = "%s: %s" % (r["case"], r["injected_condition"][:46])
        subtitle = "%s; verdict %s" % (reg, verdict)
        if sub == "operational" and not accepted:
            msg = r["failed_component"]
            parts.append(panel(ox, oy, title, subtitle, None,
                               ["NO MEASUREMENT", "failed component: " + msg, "no heatmap, no verdict"]))
        else:
            parts.append(panel(ox, oy, title, subtitle, load_cells(d)))
    n = len(rows)
    parts.append(legend((n % cols) * PW, 30 + (n // cols) * PH))
    parts.append('</svg>')
    with open(path, "w") as f:
        f.write("\n".join(parts) + "\n")


def main():
    root = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else root
    with open(os.path.join(root, "summary.csv"), newline="") as f:
        rows = list(csv.DictReader(f))
    figure(root, rows, "operational",
           "Operational inspection (automatic registration), top-face signed deviation",
           os.path.join(out, "figure_operational.svg"))
    figure(root, rows, "ground_truth_aligned",
           "Scientific reference (supplied ground-truth alignment), top-face signed deviation",
           os.path.join(out, "figure_ground_truth_aligned.svg"))


if __name__ == "__main__":
    main()
