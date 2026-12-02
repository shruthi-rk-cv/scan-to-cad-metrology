#!/usr/bin/env python3
"""Static SVG portfolio figures of the synthetic package inspection demonstration.

    python3 -I scripts/render_portfolio_figures.py <results_root> <fixture_stl> <output_dir>

<results_root> is a completed package demonstration result set
(results/package_demo_candidate, docs/package_inspection_demo.md section 11).
Reads only existing artifacts: the nominal STL, input/scan_original.ply, summary.csv and,
per case, operational/ and ground_truth_aligned/ deviations.csv and result.json.
Nothing is re-computed except display binning. Standard library only; optional tooling
under scripts/ (the C++ build never depends on it); no production code is touched.

All CAD-frame figures use one orthographic camera. Heatmaps show the mean signed deviation
(mm) of the evaluated points per 0.3 mm cell on each visible CAD plane, on one colour scale
(+-0.20 mm, same colour function as scripts/plot_package_demo.py); cells without a point
stay light grey and are not interpolated.
"""
import csv
import importlib.util
import json
import math
import os
import sys
from xml.sax.saxutils import escape

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("plot_package_demo", os.path.join(HERE, "plot_package_demo.py"))
ppd = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ppd)

RANGE, TOL = ppd.RANGE, ppd.TOL           # 0.20 mm display range, 0.10 mm illustrative tolerance
CELL = 0.3                                 # mm, display binning
LEVELS = 40                                # colour quantisation steps per half range
S = 17.0                                   # px per mm (all CAD-frame figures)
AZ, EL = math.radians(55.0), math.radians(32.0)   # camera: viewer at +x,+y,+z
FONT = "font-family=\"Helvetica, Arial, sans-serif\""

# ---------------------------------------------------------------- vectors
def sub(a, b): return (a[0] - b[0], a[1] - b[1], a[2] - b[2])
def dot(a, b): return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
def cross(a, b): return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
def norm(a):
    n = math.sqrt(dot(a, a))
    return (a[0] / n, a[1] / n, a[2] / n)

VIEW = (math.cos(EL) * math.cos(AZ), math.cos(EL) * math.sin(AZ), math.sin(EL))   # towards viewer
RIGHT = (-math.sin(AZ), math.cos(AZ), 0.0)
UP = cross(VIEW, RIGHT)


def project(p):
    """Orthographic: (screen x [px, right], screen y [px, down], depth towards viewer [mm])."""
    return (S * dot(p, RIGHT), -S * dot(p, UP), dot(p, VIEW))

# ---------------------------------------------------------------- scene
class Scene:
    def __init__(self, w, h):
        self.w, self.h, self.items = w, h, []

    def poly(self, pts, fill="none", stroke="none", sw=1.0, dash=None):
        self.items.append(("poly", pts, fill, stroke, sw, dash))

    def polys(self, plist, fill):             # many filled polygons, one SVG path
        self.items.append(("polys", plist, fill))

    def line(self, a, b, stroke="#333", sw=1.0, dash=None):
        self.items.append(("line", a, b, stroke, sw, dash))

    def dots(self, pts, size, fill):          # small squares, one SVG path
        self.items.append(("dots", pts, size, fill))

    def rect(self, x, y, w, h, fill="none", stroke="none", sw=1.0, dash=None):
        self.poly([(x, y), (x + w, y), (x + w, y + h), (x, y + h)], fill, stroke, sw, dash)

    def text(self, x, y, s, size=12, fill="#222", anchor="start", weight="normal"):
        self.items.append(("text", x, y, s, size, fill, anchor, weight))

    def svg(self):
        o = ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" %s>'
             % (self.w, self.h, self.w, self.h, FONT), '<rect width="100%" height="100%" fill="#fff"/>']
        f = lambda v: ("%.1f" % v).rstrip("0").rstrip(".")
        for it in self.items:
            k = it[0]
            if k == "poly":
                _, pts, fill, stroke, sw, dash = it
                o.append('<polygon points="%s" fill="%s" stroke="%s" stroke-width="%g"%s/>' % (
                    " ".join("%s,%s" % (f(x), f(y)) for x, y in pts), fill, stroke, sw,
                    ' stroke-dasharray="%s"' % dash if dash else ""))
            elif k == "polys":
                _, plist, fill = it
                d = []
                for pts in plist:
                    d.append("M%s %s" % (f(pts[0][0]), f(pts[0][1])) + "".join(
                        "L%s %s" % (f(x), f(y)) for x, y in pts[1:]) + "z")
                o.append('<path fill="%s" stroke="%s" stroke-width="0.4" d="%s"/>' % (fill, fill, "".join(d)))
            elif k == "line":
                _, a, b, stroke, sw, dash = it
                o.append('<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="%s" stroke-width="%g"%s/>' % (
                    f(a[0]), f(a[1]), f(b[0]), f(b[1]), stroke, sw, ' stroke-dasharray="%s"' % dash if dash else ""))
            elif k == "dots":
                _, pts, size, fill = it
                d = "".join("M%s %sh%gv%gh-%gz" % (f(x), f(y), size, size, size) for x, y in pts)
                o.append('<path fill="%s" d="%s"/>' % (fill, d))
            elif k == "text":
                _, x, y, s, size, fill, anchor, weight = it
                o.append('<text x="%s" y="%s" font-size="%g" fill="%s" text-anchor="%s"%s>%s</text>' % (
                    f(x), f(y), size, fill, anchor, ' font-weight="bold"' if weight == "bold" else "", escape(s)))
        o.append("</svg>")
        return "\n".join(o) + "\n"

# ---------------------------------------------------------------- inputs
def load_stl(path):
    tris, cur = [], []
    for line in open(path):
        t = line.split()
        if t and t[0] == "vertex":
            cur.append(tuple(float(v) for v in t[1:4]))
            if len(cur) == 3:
                tris.append(tuple(cur))
                cur = []
    return tris


def load_ply(path):
    pts, n, body = [], 0, False
    for line in open(path):
        if body:
            t = line.split()
            pts.append((float(t[0]), float(t[1]), float(t[2])))
        elif line.startswith("element vertex"):
            n = int(line.split()[2])
        elif line.startswith("end_header"):
            body = True
    assert len(pts) == n, "PLY vertex count mismatch"
    return pts


def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


class Body:
    """Convex CAD body as planar faces; face visibility by back-face culling is exact for it."""

    def __init__(self, tris):
        self.tris = tris
        planes, tri_plane = {}, []
        for a, b, c in tris:
            n = norm(cross(sub(b, a), sub(c, a)))
            key = (tuple(round(v, 6) + 0.0 for v in n), round(dot(n, a), 6) + 0.0)
            planes.setdefault(key, [n, set()])[1].update((a, b, c))
            tri_plane.append(key)
        self.tri_plane = tri_plane
        self.faces = {}
        for key, (n, verts) in planes.items():
            if abs(n[2]) > 0.9:
                e1, e2 = (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)
            else:
                e2 = (0.0, 0.0, 1.0)
                e1 = cross(n, e2)
            uv = {v: (dot(v, e1), dot(v, e2)) for v in verts}
            u0 = min(p[0] for p in uv.values())
            v0 = min(p[1] for p in uv.values())
            loc = {v: (p[0] - u0, p[1] - v0) for v, p in uv.items()}
            cu = sum(p[0] for p in loc.values()) / len(loc)
            cv = sum(p[1] for p in loc.values()) / len(loc)
            order = sorted(loc, key=lambda v: math.atan2(loc[v][1] - cv, loc[v][0] - cu))
            self.faces[key] = dict(n=n, e1=e1, e2=e2, u0=u0, v0=v0, verts=order,
                                   poly_uv=[loc[v] for v in order], visible=dot(n, VIEW) > 1e-9)

    def plane_3d(self, f, u, v):
        d = dot(f["n"], f["verts"][0])
        return tuple((u + f["u0"]) * f["e1"][i] + (v + f["v0"]) * f["e2"][i] + d * f["n"][i] for i in range(3))


def bbox_screen(points):
    pr = [project(p) for p in points]
    return (min(p[0] for p in pr), max(p[0] for p in pr), min(p[1] for p in pr), max(p[1] for p in pr))


class Frame:
    """Places world coordinates inside a panel so that a world bounding box is centred."""

    def __init__(self, panel, world_pts):
        x0, y0, w, h = panel
        bx0, bx1, by0, by1 = bbox_screen(world_pts)
        self.dx = x0 + w / 2.0 - (bx0 + bx1) / 2.0
        self.dy = y0 + h / 2.0 - (by0 + by1) / 2.0

    def __call__(self, p):
        s = project(p)
        return (s[0] + self.dx, s[1] + self.dy)

    def depth(self, p):
        return project(p)[2]

# ---------------------------------------------------------------- drawing helpers
def clip_convex(poly, clip):
    """Sutherland-Hodgman against a convex counter-clockwise polygon."""
    out = poly
    for i in range(len(clip)):
        a, b = clip[i], clip[(i + 1) % len(clip)]
        inp, out = out, []
        if not inp:
            break
        side = lambda p: (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
        for j in range(len(inp)):
            p, q = inp[j], inp[(j + 1) % len(inp)]
            sp, sq = side(p), side(q)
            if sp >= 0:
                out.append(p)
            if (sp >= 0) != (sq >= 0):
                t = sp / (sp - sq)
                out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
    return out


def ccw(poly):
    area = sum(poly[i][0] * poly[(i + 1) % len(poly)][1] - poly[(i + 1) % len(poly)][0] * poly[i][1]
               for i in range(len(poly)))
    return poly if area > 0 else poly[::-1]


LIGHT = norm((0.35, -0.5, 0.8))


def shade(n):
    g = max(0.0, dot(n, LIGHT))
    v = int(round(190 + 55 * g * 0.9))
    return "#%02x%02x%02x" % (v, v, min(255, v + 4))


def draw_body(sc, body, fr, shaded=True, hidden_dash=True, flat="#e4e6e8"):
    for key, f in body.faces.items():
        pts = [fr(v) for v in f["verts"]]
        if f["visible"]:
            sc.poly(pts, shade(f["n"]) if shaded else flat, "#3a3a3a", 1.3)
        elif hidden_dash:
            sc.poly(pts, "none", "#b5b5b5", 0.8, "3 3")


def colour_bucket(v):
    t = max(-1.0, min(1.0, v / RANGE))
    return round(t * LEVELS)


def bucket_colour(k):
    return ppd.colour(k / LEVELS * RANGE)


def heat_cells(body, rows):
    """Mean signed deviation per (plane, cell) from evaluated, sign-determined rows on visible planes."""
    sums, mismatch, used = {}, 0, 0
    for r in rows:
        if r["point_disposition"] != "EVALUATED" or r["sign_state"] != "DETERMINED" or not r["signed_dev_mm"]:
            continue
        key = body.tri_plane[int(r["cad_face"])]
        f = body.faces[key]
        if not f["visible"]:
            continue
        c = (float(r["x_cad_closest"]), float(r["y_cad_closest"]), float(r["z_cad_closest"]))
        if abs(dot(f["n"], c) - key[1]) > 1e-6:
            mismatch += 1                      # closest point on an edge shared with another plane
            continue
        u, v = dot(c, f["e1"]) - f["u0"], dot(c, f["e2"]) - f["v0"]
        k = (key, int(u // CELL), int(v // CELL))
        s = sums.setdefault(k, [0.0, 0])
        s[0] += float(r["signed_dev_mm"])
        s[1] += 1
        used += 1
    return {k: v[0] / v[1] for k, v in sums.items()}, used, mismatch


def draw_heat(sc, body, fr, cells):
    buckets = {}
    for (key, i, j), val in cells.items():
        f = body.faces[key]
        quad = [(i * CELL, j * CELL), ((i + 1) * CELL, j * CELL), ((i + 1) * CELL, (j + 1) * CELL), (i * CELL, (j + 1) * CELL)]
        quad = clip_convex(quad, ccw(f["poly_uv"]))
        if len(quad) < 3:
            continue
        pts = [fr(body.plane_3d(f, u, v)) for u, v in quad]
        buckets.setdefault(colour_bucket(val), []).append(pts)
    for k in sorted(buckets):
        sc.polys(buckets[k], bucket_colour(k))


def draw_edges(sc, body, fr, width=1.4):
    for key, f in body.faces.items():
        if f["visible"]:
            sc.poly([fr(v) for v in f["verts"]], "none", "#2a2a2a", width)


def colourbar(sc, x, y, w, label):
    sc.text(x, y - 8, label, 11, "#222")
    n = 2 * LEVELS
    for i in range(n):
        v = -RANGE + 2 * RANGE * (i + 0.5) / n
        sc.rect(x + i * w / n, y, w / n + 0.4, 14, ppd.colour(v))
    sc.rect(x, y, w, 14, "none", "#444", 0.8)
    for v in (-RANGE, -TOL, 0.0, TOL, RANGE):
        xx = x + (v + RANGE) / (2 * RANGE) * w
        sc.line((xx, y), (xx, y + 19), "#222", 1)
        sc.text(xx, y + 31, "%+.2f" % v, 10.5, "#222", "middle")
    sc.text(x, y + 47, "negative: surface inside the CAD material;  positive: outside", 10.5, "#444")
    sc.text(x, y + 61, "dashed-tick positions +-0.10 mm = illustrative tolerance (not the colour range)", 10.5, "#444")
    for v in (-TOL, TOL):
        xx = x + (v + RANGE) / (2 * RANGE) * w
        sc.line((xx, y - 2), (xx, y + 14), "#000", 1.2, "2 2")


def triad(sc, ox, oy, length=26, label="CAD frame"):
    for axis, name in (((1, 0, 0), "x"), ((0, 1, 0), "y"), ((0, 0, 1), "z")):
        s = project(tuple(length / S * a for a in axis))
        sc.line((ox, oy), (ox + s[0], oy + s[1]), "#444", 1.4)
        sc.text(ox + s[0] * 1.25 + 3, oy + s[1] * 1.25 + 4, name, 11, "#222", "middle")
    sc.text(ox - 8, oy + 24, label, 10.5, "#444")


def header(sc, title, sub):
    sc.text(20, 28, title, 17, "#111", weight="bold")
    sc.text(20, 47, sub, 11.5, "#444")
    sc.rect(sc.w - 232, 14, 212, 24, "#fff3df", "#a05a00", 1.2)
    sc.text(sc.w - 126, 31, "SYNTHETIC DATA - NOT A REAL SCAN", 10.5, "#6b3d00", "middle", "bold")


def footer(sc, extra=""):
    sc.text(20, sc.h - 12, "Synthetic engineering demonstration (docs/package_inspection_demo.md). Illustrative tolerance "
            "+-0.10 mm. Not a physical scanner, manufacturing or qualification statement." + extra, 9.5, "#555")


def panel_box(sc, x, y, w, h):
    sc.rect(x, y, w, h, "#fcfcfc", "#d0d0d0", 1)

# ---------------------------------------------------------------- figures
def fig_cad(body, out):
    sc = Scene(1000, 580)
    header(sc, "1. Nominal package CAD geometry", "package_plcc_like_20x14x4.stl - illustrative PLCC/QFP-like moulded body, CAD frame, mm")
    panel_box(sc, 20, 60, 640, 470)
    verts = sorted({v for t in body.tris for v in t})
    fr = Frame((20, 60, 640, 470), verts)
    draw_body(sc, body, fr)
    lab = lambda p, dx, dy, s, anchor="middle": sc.text(fr(p)[0] + dx, fr(p)[1] + dy, s, 12, "#0b3d91", anchor, "bold")
    for a, b in (((0, 0, 4), (20, 0, 4)), ((0, 0, 4), (0, 14, 4)), ((20, 0, 0), (20, 0, 4)), ((16, 14, 4), (20, 10, 4))):
        pa, pb = fr(a), fr(b)
        sc.line(pa, pb, "#0b3d91", 2.2)
    lab((10, 0, 4), -18, -14, "20.0 mm")
    lab((0, 7, 4), -40, -10, "14.0 mm")
    lab((20, 0, 2), 26, 6, "4.0 mm", "start")
    lab((18, 12, 4), 42, -16, "bevel 4.0 x 4.0 mm", "start")
    p = fr((18, 12, 4))
    sc.line((p[0] + 4, p[1] - 3), (p[0] + 40, p[1] - 22), "#0b3d91", 1)
    triad(sc, 70, 500)
    sc.text(40, 82, "orthographic view, 55 deg azimuth / 32 deg elevation (common to figures 1, 3, 4, 5, 6)", 10.5, "#555")
    # data panel
    x = 690
    sc.text(x, 82, "Geometry (mm, CAD frame)", 13, "#111", weight="bold")
    for n, s in enumerate(["Body 20.0 x 14.0 x 4.0 mm", "x in [0, 20], y in [0, 14], z in [0, 4]",
                           "One bevelled corner (pin-1 style):", "  vertical edge at (20, 14) cut from",
                           "  (16, 14) to (20, 10), 4.0 mm legs", "10 vertices, 16 triangles, closed shell",
                           "Volume 1088 mm^3 (analytic)", "Area 806.627 mm^2 (analytic)", "No leads, marking or internal structure"]):
        sc.text(x, 106 + 19 * n, s, 11.5, "#222")
    sc.text(x, 300, "Shaded planes: faces turned to the viewer.", 11, "#444")
    sc.text(x, 318, "Dashed grey: faces hidden from this view.", 11, "#444")
    sc.text(x, 336, "The bevel breaks the two-fold symmetry of", 11, "#444")
    sc.text(x, 352, "the rectangle; it does not by itself", 11, "#444")
    sc.text(x, 368, "guarantee correct registration.", 11, "#444")
    sc.text(x, 398, "Synthetic, simplified geometry; not a", 11, "#444")
    sc.text(x, 414, "manufacturer's specification.", 11, "#444")
    footer(sc)
    return sc


def fig_scan(body, scan, out):
    sc = Scene(1000, 640)
    header(sc, "2. Original unaligned simulated scan", "Case A scan, 36 000 points, scan frame as received (input/scan_original.ply), mm")
    panel_box(sc, 20, 60, 640, 540)
    verts = sorted({v for t in body.tris for v in t})
    fr = Frame((20, 60, 640, 540), verts + scan)
    # nominal CAD in its own frame, for reference only
    draw_body(sc, body, fr, shaded=False, hidden_dash=False, flat="#eef0f2")
    cell, best = 2.6, {}
    for p in scan:
        x, y = fr(p)
        k = (int(x // cell), int(y // cell))
        d = fr.depth(p)
        if k not in best or d > best[k][0]:
            best[k] = (d, x, y)
    ds = [v[0] for v in best.values()]
    lo, hi = min(ds), max(ds)
    shades = {}
    for d, x, y in best.values():
        q = int(5 * (d - lo) / (hi - lo + 1e-9))
        shades.setdefault(q, []).append((x, y))
    ramp = ["#fbd5a8", "#f6b872", "#ee9a3c", "#d97a14", "#b45f0a", "#8a4606"]
    for q in sorted(shades):
        sc.dots(shades[q], 2.4, ramp[q])
    sc.text(40, 82, "same camera as figures 1, 3, 4, 5, 6; scan frame and CAD frame drawn in one coordinate picture", 10.5, "#555")
    triad(sc, 70, 570, label="common axes")
    x = 690
    sc.text(x, 82, "Reading the picture", 13, "#111", weight="bold")
    items = [("#d97a14", "synthetic scan points, scan frame, unregistered"),
             ("#9aa0a6", "nominal CAD body, CAD frame (outline only)")]
    sc.rect(x, 100, 12, 12, items[0][0]); sc.text(x + 20, 111, items[0][1], 11, "#222")
    sc.rect(x, 124, 12, 12, "#eef0f2", "#3a3a3a", 1.2); sc.text(x + 20, 135, items[1][1], 11, "#222")
    for n, s in enumerate(["Orange tone: depth (darker = nearer the viewer);", "nearest point per 2.6 px screen cell is drawn.",
                           "", "The scan lies in an arbitrary scan frame:", "it is rotated and translated against the CAD",
                           "body. This is the input to registration;", "no transformation has been applied.",
                           "", "Scan points include the bottom face (the", "synthetic visibility model is optimistic).",
                           "", "36 000 points = every point of the file,", "all points are drawn into the screen cells."]):
        sc.text(x, 175 + 17 * n, s, 11, "#444")
    footer(sc)
    return sc


def info_rows(sc, x, y, rows, w=290, size=11.5):
    for n, (a, b) in enumerate(rows):
        yy = y + 20 * n
        sc.text(x, yy, a, size, "#444")
        sc.text(x + w, yy, b, size, "#111", "end", "bold")
    return y + 20 * len(rows)


def fig_overlay(body, rowsA, resA, summaryA, out):
    sc = Scene(1000, 620)
    header(sc, "3. Registered scan overlaid on the nominal CAD geometry",
           "Case A (defect-free), operational automatic registration, CAD frame, mm")
    panel_box(sc, 20, 60, 640, 520)
    verts = sorted({v for t in body.tris for v in t})
    fr = Frame((20, 60, 640, 520), verts)
    draw_body(sc, body, fr)
    cell, seen, pts = 3.4, set(), []
    for r in rowsA:
        key = body.tri_plane[int(r["cad_face"])]
        if not body.faces[key]["visible"]:
            continue
        p = (float(r["x_cad_aligned"]), float(r["y_cad_aligned"]), float(r["z_cad_aligned"]))
        x, y = fr(p)
        k = (int(x // cell), int(y // cell))
        if k in seen:
            continue
        seen.add(k)
        pts.append((x - 0.8, y - 0.8))
    sc.dots(pts, 1.8, "#d95f02")
    draw_edges(sc, body, fr)
    triad(sc, 70, 550)
    sc.text(40, 82, "scan points (orange) drawn at the estimated pose p_cad = T_scan_to_cad p_scan", 10.5, "#555")
    x = 690
    sc.text(x, 82, "Registration result (operational)", 13, "#111", weight="bold")
    reg = resA["registration"]
    T = reg["T_scan_to_cad_est"]
    yy = info_rows(sc, x, 108, [("Status", "SUCCESS (AUTOMATIC)"),
                                ("Final fitness", "%.3f" % reg["metrics"]["final_fitness"]),
                                ("Final inlier RMSE", "%.4f mm" % reg["metrics"]["final_inlier_rmse_mm"]),
                                ("Acceptance bound B", "%.4f mm" % float(summaryA["final_rmse_bound_mm"]))])
    sc.text(x, yy + 14, "Estimated T_scan_to_cad (translation in mm)", 11.5, "#111", weight="bold")
    for n, row in enumerate(T):
        sc.text(x, yy + 36 + 17 * n, "  ".join("%9.4f" % v for v in row), 11, "#222")
    yy += 36 + 17 * 4 + 10
    sc.text(x, yy + 8, "Validation-side check (ground truth, not read by", 11, "#444")
    sc.text(x, yy + 24, "the inspection path):", 11, "#444")
    info_rows(sc, x, yy + 46, [("Max displacement vs truth", "%.4f mm" % float(summaryA["gt_displacement_max_mm"])),
                               ("Pose class", summaryA["gt_pose_class"]),
                               ("Bevel corner", summaryA["gt_bevel_corner"])])
    sc.text(x, yy + 136, "Points drawn: one per 3.4 px screen cell on faces", 10.5, "#555")
    sc.text(x, yy + 151, "turned to the viewer (of %d input points)." % len(rowsA), 10.5, "#555")
    footer(sc)
    return sc


def ledger_rows(res):
    pa = res["point_accounting"]["input_population"]
    return [("Input points", str(pa["input_points"])), ("Excluded non-finite", str(pa["excluded_non_finite"])),
            ("Excluded outside ROI", str(pa["excluded_outside_roi"])), ("Evaluated", str(pa["evaluated"]))]


def verdict_box(sc, x, y, w, verdict, mode):
    ok = verdict == "PASS"
    sc.rect(x, y, w, 46, "#e8f5e8" if ok else "#fde8e8", "#1a6b1a" if ok else "#a00", 2)
    sc.text(x + 12, y + 29, "Verdict: " + verdict, 18, "#111", weight="bold")
    sc.text(x + w - 10, y + 29, "mode " + mode, 11, "#333", "end")


def heat_figure(body, rows, res, summ, title, sub, out, marker=None, note=None):
    sc = Scene(1000, 650)
    header(sc, title, sub)
    panel_box(sc, 20, 60, 640, 440)
    verts = sorted({v for t in body.tris for v in t})
    fr = Frame((20, 60, 640, 440), verts)
    draw_body(sc, body, fr, shaded=False, flat="#e6e8ea", hidden_dash=False)
    cells, used, mismatch = heat_cells(body, rows)
    draw_heat(sc, body, fr, cells)
    draw_edges(sc, body, fr)
    if marker:
        m = fr(marker)
        sc.line((m[0] - 11, m[1]), (m[0] + 11, m[1]), "#000", 1.6)
        sc.line((m[0], m[1] - 11), (m[0], m[1] + 11), "#000", 1.6)
        sc.text(m[0] + 16, m[1] - 14, "region centroid (operational)", 11, "#000", weight="bold")
        sc.text(m[0] + 16, m[1] - 1, "(%.2f, %.2f, %.2f) mm" % marker, 10.5, "#000")
    triad(sc, 70, 470)
    sc.text(40, 82, "signed deviation (mm), mean per %.1f mm cell, evaluated points on visible planes" % CELL, 10.5, "#555")
    x = 690
    verdict_box(sc, x, 66, 290, res["verdict"], res["deviation_mode"]["mode"])
    reg = res["registration"]
    rows_i = [("Registration", "%s, %s" % (reg["component_outcome"].upper(), reg["source"])),
              ("Final inlier RMSE", "%.4f mm" % reg["metrics"]["final_inlier_rmse_mm"])] + ledger_rows(res)
    tcl = res["point_accounting"]["evaluated_required_region"]
    rows_i += [("  in tolerance (+-0.10 mm)", str(tcl["in_tolerance"])), ("  out of tolerance", str(tcl["out_of_tolerance"])),
               ("Coverage", "%.3f %s" % (res["coverage"]["coverage_fraction"], res["coverage"]["status"]))]
    d = res["defects"]["regions"]
    if d:
        r0 = d[0]
        rows_i += [("Defect regions", "%d" % len(d)), ("  region points", str(r0["point_count"])),
                   ("  direction", r0["direction"]), ("  peak |deviation|", "%.3f mm" % r0["peak_abs_deviation_mm"])]
    else:
        rows_i += [("Defect regions", "0"), ("Max |dev| pre-ROI", "%.4f mm" % float(summ["unsigned_max_mm_pre_roi"]))]
    yy = info_rows(sc, x, 140, rows_i)
    hm = res["heatmap"]
    sc.text(x, yy + 14, "Not drawn: %d sign-undetermined points;" % hm["sign_undetermined"], 10.5, "#555")
    sc.text(x, yy + 29, "%d points outside the ROI (z < 0.5 mm strip)." % hm["omitted_outside_roi"], 10.5, "#555")
    if note:
        for n, s in enumerate(note):
            sc.text(x, yy + 49 + 15 * n, s, 10.5, "#555")
    colourbar(sc, 40, 540, 300, "signed deviation, mm (one scale for all cases)")
    sc.text(380, 545, "light grey: no evaluated point in cell (not interpolated)", 10.5, "#555")
    sc.text(380, 561, "cell means flatten peaks; peak values are from result.json", 10.5, "#555")
    footer(sc)
    return sc, used, mismatch


def fig_case_g(body, rows_op, rows_ref, res_op, res_ref, summ, out):
    W, H = 1000, 800
    sc = Scene(W, H)
    header(sc, "6. Case G: registration accepted, metrology unsuitable",
           "Top-face recess -0.20 mm over a 13 mm radius (synthetic); same camera and colour scale, mm")
    verts = sorted({v for t in body.tris for v in t})
    panels = [(20, 62, 470, 340, rows_op, res_op, "Operational: automatic registration (accepted)", "verdict " + res_op["verdict"]),
              (510, 62, 470, 340, rows_ref, res_ref, "Reference: supplied ground-truth alignment", "validation only; verdict " + res_ref["verdict"])]
    info = []
    for (px, py, pw, ph, rows, res, t, sub) in panels:
        panel_box(sc, px, py, pw, ph)
        fr = Frame((px, py + 24, pw, ph - 24), verts)
        draw_body(sc, body, fr, shaded=False, flat="#e6e8ea", hidden_dash=False)
        cells, used, mm = heat_cells(body, rows)
        draw_heat(sc, body, fr, cells)
        draw_edges(sc, body, fr)
        sc.text(px + 10, py + 20, t, 12.5, "#111", weight="bold")
        sc.text(px + pw - 10, py + 20, sub, 10.5, "#444", "end")
    colourbar(sc, 40, 440, 300, "signed deviation, mm (+-0.20 mm range)")
    sc.text(380, 442, "values beyond -0.20 mm are drawn in the end colour:", 10.5, "#555")
    sc.text(380, 457, "%d reference points are clipped (result.json)" % res_ref["heatmap"]["clipped_low"], 10.5, "#555")
    # comparison table
    ty = 540
    sc.text(20, ty - 14, "Measured quantities (existing results; synthetic)", 13, "#111", weight="bold")
    cols = [20, 360, 590, 800]
    for c, h in zip(cols, ["", "operational (automatic)", "reference (ground truth)", "note"]):
        sc.text(c, ty + 4, h, 11, "#111", weight="bold")
    r_op, r_ref = res_op["defects"]["regions"][0], res_ref["defects"]["regions"][0]
    trs = [("Peak |deviation|", "%.3f mm" % r_op["peak_abs_deviation_mm"], "%.3f mm" % r_ref["peak_abs_deviation_mm"], "injected 0.200"),
           ("Region direction", r_op["direction"], r_ref["direction"], ""),
           ("Region points", str(r_op["point_count"]), str(r_ref["point_count"]), ""),
           ("Pose error vs truth (max)", "%.4f mm = %.2f x tol" % (float(summ["gt_displacement_max_mm"]), float(summ["gt_displacement_max_over_tolerance"])), "0 (supplied)", summ["gt_pose_class"]),
           ("Final inlier RMSE", "%.4f mm" % res_op["registration"]["metrics"]["final_inlier_rmse_mm"], "n/a", "bound B %.4f" % float(summ["final_rmse_bound_mm"])),
           ("Verdict", res_op["verdict"], res_ref["verdict"], "agree")]
    for n, row in enumerate(trs):
        for c, s in zip(cols, row):
            sc.text(c, ty + 24 + 19 * n, s, 11, "#222")
    by = ty + 24 + 19 * len(trs) + 8
    sc.rect(20, by, 960, 112, "#fff3df", "#a05a00", 1.5)
    sc.text(32, by + 20, "Registration acceptance is not metrological suitability.", 13, "#6b3d00", weight="bold")
    lines = ["Accepted: the automatic registration returned SUCCESS and passed the final RMSE criterion.",
             "Suitable for measurement: no. The pose is %.3f mm (%.2f x the 0.10 mm tolerance) from the truth." % (
                 float(summ["gt_displacement_max_mm"]), float(summ["gt_displacement_max_over_tolerance"])),
             "The alignment absorbed part of the large-area recess: measured peak %.3f mm instead of %.3f mm, direction %s instead of %s." % (
                 r_op["peak_abs_deviation_mm"], r_ref["peak_abs_deviation_mm"], r_op["direction"], r_ref["direction"]),
             "The FAIL verdict equals the reference verdict; that is a separate fact and is not evidence of suitability",
             "(docs/package_inspection_demo.md section 11)."]
    for n, t in enumerate(lines):
        sc.text(32, by + 40 + 15 * n, t, 10.5, "#3d2600")
    sc.h = by + 112 + 34
    footer(sc)
    return sc


# ---------------------------------------------------------------- main
def main():
    root, stl, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
    os.makedirs(outdir, exist_ok=True)
    body = Body(load_stl(stl))
    summ = {r["case"]: r for r in read_csv(os.path.join(root, "summary.csv"))}
    case = lambda c: summ[c]["name"]
    res = lambda c, s: json.load(open(os.path.join(root, case(c), s, "result.json")))
    dev = lambda c, s: read_csv(os.path.join(root, case(c), s, "deviations.csv"))
    scan = load_ply(os.path.join(root, case("A"), "input", "scan_original.ply"))
    resA, resC = res("A", "operational"), res("C", "operational")
    rowsA, rowsC = dev("A", "operational"), dev("C", "operational")
    # consistency check: stored aligned coordinates equal T_scan_to_cad_est * scan point
    T = resA["registration"]["T_scan_to_cad_est"]
    worst = 0.0
    for r in rowsA:
        p = (float(r["x_scan"]), float(r["y_scan"]), float(r["z_scan"]))
        q = tuple(T[i][0] * p[0] + T[i][1] * p[1] + T[i][2] * p[2] + T[i][3] for i in range(3))
        a = (float(r["x_cad_aligned"]), float(r["y_cad_aligned"]), float(r["z_cad_aligned"]))
        worst = max(worst, max(abs(q[i] - a[i]) for i in range(3)))
    print("case A: max |T p_scan - aligned| = %.3e mm over %d points" % (worst, len(rowsA)))
    assert worst < 1e-6
    figs = {}
    figs["01_cad_nominal.svg"] = fig_cad(body, outdir)
    figs["02_scan_unaligned.svg"] = fig_scan(body, scan, outdir)
    figs["03_registered_overlay_case_A.svg"] = fig_overlay(body, rowsA, resA, summ["A"], outdir)
    sA, uA, mA = heat_figure(body, rowsA, resA, summ["A"], "4. Case A: nominal inspection deviation heatmap",
                             "Defect-free synthetic scan, operational automatic registration, CAD frame, mm", outdir,
                             note=["Expect noise only (sigma 0.012 mm)."])
    figs["04_heatmap_case_A_nominal.svg"] = sA
    reg = resC["defects"]["regions"][0]["centroid_cad_mm"]
    sC, uC, mC = heat_figure(body, rowsC, resC, summ["C"], "5. Case C: localized inward defect deviation heatmap",
                             "Synthetic Gaussian dent -0.20 mm, operational automatic registration, CAD frame, mm", outdir,
                             marker=tuple(reg), note=["Negative (blue) = surface inside the CAD material."])
    figs["05_heatmap_case_C_inward_defect.svg"] = sC
    figs["06_case_G_registration_limitation.svg"] = fig_case_g(
        body, dev("G", "operational"), dev("G", "ground_truth_aligned"), res("G", "operational"),
        res("G", "ground_truth_aligned"), summ["G"], outdir)
    print("heat cells drawn from points: A %d (edge-shared skipped %d), C %d (%d)" % (uA, mA, uC, mC))
    for name, sc in figs.items():
        with open(os.path.join(outdir, name), "w") as f:
            f.write(sc.svg())
    return figs


if __name__ == "__main__":
    main()
