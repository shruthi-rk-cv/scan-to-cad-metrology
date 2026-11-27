#!/usr/bin/env python3
"""Analysis of the registration evaluation (validation tool, Python standard library only).

Reads runs.csv of the nominal, comparative and boundary sets written by
registration_benchmark, checks run counts and result integrity, prints the result
tables as Markdown and writes three SVG figures. It is deterministic: the same
input files give byte-identical output (SPEC §14, §19). It is not part of the
inspection path.

    python3 scripts/analyze_registration_results.py [results/benchmark] [docs/figures]

Success is "geometric": ACCEPTED_ACCURATE (true pose) or ACCEPTED_SYMMETRY_EQUIVALENT
(verified symmetry-equivalent pose); both are reported separately. The accuracy
criteria are those of the benchmark (whole-part maximum displacement <= h and rotation
error <= h / L, h = sqrt(area / 6000)); they are not manufacturing tolerances.
"""
import csv
import math
import os
import statistics
import sys
from collections import Counter, OrderedDict, defaultdict
from xml.sax.saxutils import escape

EXPECTED_RUNS = {"nominal": 10, "comparative": 44, "boundary": 84}
# Numerical-domain bound of the result-integrity check (rotation orthonormality and
# determinant), see the test source of the benchmark and docs.
INTEGRITY_BOUND = 1e-12

INTENDED = ["noise_0p005", "noise_0p03", "outl_0p01", "cov_support_face", "n_24000", "comb_intended"]
BOUNDARY = ["noise_0p1", "outl_0p02", "outl_0p05", "n_1500", "comb_boundary"]
SEVERE = ["outl_0p15", "cov_single_view", "comb_severe"]
CELL_LABEL = {
    "nominal": "nominal (clean, 6000 points)",
    "noise_0p005": "noise 0.005 mm", "noise_0p03": "noise 0.03 mm", "noise_0p1": "noise 0.1 mm",
    "outl_0p01": "outliers 1%", "outl_0p02": "outliers 2%", "outl_0p05": "outliers 5%",
    "outl_0p15": "outliers 15%", "cov_support_face": "support face removed",
    "cov_single_view": "single view", "n_1500": "1500 points", "n_24000": "24000 points",
    "comb_intended": "combined: intended", "comb_boundary": "combined: boundary",
    "comb_severe": "combined: severe",
}
METHOD_ORDER = ["eigen_point_to_point", "open3d_point_to_point", "open3d_point_to_plane",
                "eigen_trimmed_point_to_point"]
METHOD_LABEL = {"eigen_point_to_point": "Eigen point-to-point",
                "open3d_point_to_point": "Open3D point-to-point",
                "open3d_point_to_plane": "Open3D point-to-plane",
                "eigen_trimmed_point_to_point": "Trimmed point-to-point"}
FIXTURES = ["l_prism", "box"]
FIXTURE_LABEL = {"l_prism": "L-prism", "box": "box"}

# Categorical colours (reference palette slots 1 and 3 and 8; neutral for rejection).
C_TRUE, C_SYM, C_REJ, C_BAD = "#257de0", "#00b894", "#c8c8c8", "#ec4647"
TEXT, TEXT2, GRID = "#191919", "#666666", "#e3e3e3"


# ------------------------------------------------------------------ loading

def load(root):
    data = OrderedDict()
    for name in EXPECTED_RUNS:
        path = os.path.join(root, name, "runs.csv")
        with open(path, newline="") as f:
            rows = list(csv.DictReader(f))
        if len(rows) != EXPECTED_RUNS[name]:
            raise SystemExit("%s: %d runs, expected %d" % (name, len(rows), EXPECTED_RUNS[name]))
        data[name] = rows
    return data


def num(r, k):
    v = r[k]
    return None if v == "NA" else float(v)


def success(r):
    return r["result_class"] in ("ACCEPTED_ACCURATE", "ACCEPTED_SYMMETRY_EQUIVALENT")


def clopper_pearson(k, n, alpha=0.05):
    """Exact two-sided binomial interval (stdlib bisection on the binomial cdf)."""
    def cdf(x, p):  # P(X <= x)
        return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(x + 1))

    def solve(predicate):  # smallest p in [0, 1] for which `predicate(p)` holds (monotone)
        lo, hi = 0.0, 1.0
        for _ in range(80):
            mid = (lo + hi) / 2
            lo, hi = (lo, mid) if predicate(mid) else (mid, hi)
        return (lo + hi) / 2

    lower = 0.0 if k == 0 else solve(lambda p: 1 - cdf(k - 1, p) >= alpha / 2)
    upper = 1.0 if k == n else solve(lambda p: cdf(k, p) <= alpha / 2)
    return lower, upper


def fmt(v, d=3):
    return "NA" if v is None else ("%.*f" % (d, v))


def sci(v):
    return "NA" if v is None else "%.2e" % v


# ------------------------------------------------------------------ checks

def integrity(data):
    out = OrderedDict()
    for name, rows in data.items():
        c = Counter()
        worst_o = worst_d = 0.0
        for r in rows:
            c["runs"] += 1
            acc = r["quality_gate_accepted"] == "1"
            cls = r["result_class"]
            if cls not in ("ACCEPTED_ACCURATE", "ACCEPTED_SYMMETRY_EQUIVALENT",
                           "ACCEPTED_INACCURATE", "REJECTED"):
                c["unknown_class"] += 1
            if acc != (cls != "REJECTED"):
                c["accept_class_inconsistent"] += 1
            if cls == "ACCEPTED_INACCURATE":
                c["accepted_inaccurate"] += 1
            if any(v.lower() in ("nan", "-nan", "inf", "-inf") for v in r.values()):
                c["non_finite_text"] += 1
            if acc:
                c["accepted"] += 1
                if r["transform_finite"] != "1":
                    c["accepted_transform_not_finite"] += 1
                o, d = num(r, "transform_orthonormality_error"), num(r, "transform_determinant_error")
                if o is None or d is None:
                    c["accepted_missing_integrity"] += 1
                else:
                    worst_o, worst_d = max(worst_o, o), max(worst_d, d)
                    if o > INTEGRITY_BOUND or d > INTEGRITY_BOUND:
                        c["accepted_integrity_over_bound"] += 1
                if r["outcome"] != "Success":
                    c["accepted_outcome_not_success"] += 1
            else:
                c["rejected"] += 1
                if r["failure_result_unchanged"] != "1":
                    c["rejected_result_modified"] += 1
                if r["outcome"] == "Success" or r["failed_component"] == "None":
                    c["rejected_without_failure_status"] += 1
                if r["transform_finite"] != "NA":
                    c["rejected_with_transform_columns"] += 1
        c["worst_orthonormality"] = worst_o
        c["worst_determinant"] = worst_d
        out[name] = c
    return out


def thresholds(data):
    th = OrderedDict()
    for rows in data.values():
        for r in rows:
            f = r["fixture"]
            if f in th:
                continue
            area = float(r["mesh_surface_area_mm2"])
            h = float(r["accuracy_scale_fixed_ref_mm"])
            L = float(r["bbox_diagonal_mm"])
            if abs(h - math.sqrt(area / 6000.0)) > 1e-9 * h:
                raise SystemExit("accuracy scale of %s differs from sqrt(area / 6000)" % f)
            th[f] = (area, h, L, h / L)
    return th


# ------------------------------------------------------------------ tables

def outcome_counts(rows):
    c = Counter(r["result_class"] for r in rows)
    return (c["ACCEPTED_ACCURATE"], c["ACCEPTED_SYMMETRY_EQUIVALENT"], c["ACCEPTED_INACCURATE"],
            c["REJECTED"])


def accuracy_summary(rows):
    """Whole-part displacement and rotation of geometric successes (symmetry adjusted)."""
    d = [num(r, "sym_adjusted_disp_max_whole_mm") for r in rows if success(r)]
    a = [num(r, "sym_adjusted_rotation_error_rad") for r in rows if success(r)]
    return d, a


def md_table(header, body):
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join(["---"] * len(header)) + "|"]
    lines += ["| " + " | ".join(str(x) for x in row) + " |" for row in body]
    return "\n".join(lines)


def report(data, th, integ):
    out = []
    p = out.append
    p("## Run counts\n")
    p(md_table(["set", "runs", "accepted", "rejected", "accepted-inaccurate"],
               [[n, len(r), integ[n]["accepted"], integ[n]["rejected"],
                 integ[n]["accepted_inaccurate"]] for n, r in data.items()]))
    p("\nTotal: %d runs.\n" % sum(len(r) for r in data.values()))

    p("## Fixture accuracy thresholds\n")
    p(md_table(["fixture", "area (mm^2)", "h = sqrt(area/6000) (mm)", "L (mm)", "h/L (rad)", "h/L (deg)"],
               [[FIXTURE_LABEL[f], fmt(a, 1), fmt(h, 4), fmt(L, 3), fmt(t, 5), fmt(math.degrees(t), 3)]
                for f, (a, h, L, t) in th.items()]))

    p("\n## Nominal feasibility (automatic registration, frozen method, clean inputs)\n")
    rows = data["nominal"]
    body = []
    for f in FIXTURES:
        rr = [r for r in rows if r["fixture"] == f]
        t, s, i, j = outcome_counts(rr)
        d, a = accuracy_summary(rr)
        cr = [num(r, "coarse_inlier_rmse_mm") for r in rr if success(r)]
        body.append([FIXTURE_LABEL[f], len(rr), t, s, i, j, "%d/%d" % (t + s, len(rr)),
                     fmt(max(d), 4), fmt(max(a), 5), "%s-%s" % (fmt(min(cr), 3), fmt(max(cr), 3))])
    t, s, i, j = outcome_counts(rows)
    lo, hi = clopper_pearson(t + s, len(rows))
    body.append(["both", len(rows), t, s, i, j, "%d/%d" % (t + s, len(rows)), "", "", ""])
    p(md_table(["fixture", "runs", "true pose", "symmetry-equivalent", "accepted-inaccurate",
                "rejected", "geometric success", "max displacement (mm)", "max rotation (rad)",
                "coarse RMSE (mm)"], body))
    p("\nExact 95%% interval of the geometric success proportion (%d/%d): %.2f-%.2f.\n"
      % (t + s, len(rows), lo, hi))

    p("## Comparative evaluation\n")
    comp = data["comparative"]
    p("### Controlled local ICP (Protocol A; one identical initial pose per case; 6 mm correspondence distance)\n")
    body = []
    for cond in ("nominal", "outl_0p05"):
        for m in METHOD_ORDER:
            rr = [r for r in comp if r["protocol"] == "A_local" and r["condition_id"] == cond and r["method"] == m]
            row = [CELL_LABEL.get(cond, cond), METHOD_LABEL[m], len(rr)]
            for f in FIXTURES:
                ff = [r for r in rr if r["fixture"] == f]
                t, s, i, j = outcome_counts(ff)
                row.append("%d/%d" % (t + s, len(ff)))
            t, s, i, j = outcome_counts(rr)
            d, a = accuracy_summary(rr)
            it = [num(r, "iteration_count") for r in rr if success(r)]
            rt = [num(r, "t_run_total_s") for r in rr]
            row += [t + s, j, i, fmt(statistics.median(d), 4) if d else "NA",
                    fmt(statistics.median(it), 0) if it else "NA", fmt(statistics.median(rt), 3)]
            body.append(row)
    p(md_table(["condition", "method", "runs", "L-prism", "box", "geometric success", "rejected",
                "accepted-inaccurate", "median max displacement (mm)", "median iterations",
                "median runtime (s)"], body))

    p("\n### Automatic pipeline (Protocol B; clean inputs; replicates 5 and 6 of both fixtures)\n")
    nom_methods = [r for r in data["nominal"] if int(r["replicate"]) in (5, 6)]
    rows_b = [r for r in comp if r["protocol"] == "B_pipeline"] + nom_methods
    body = []
    for m in METHOD_ORDER:
        rr = [r for r in rows_b if r["method"] == m]
        row = [METHOD_LABEL[m], len(rr)]
        for f in FIXTURES:
            ff = [r for r in rr if r["fixture"] == f]
            t, s, i, j = outcome_counts(ff)
            row.append("%d/%d (%d true, %d symmetric)" % (t + s, len(ff), t, s))
        t, s, i, j = outcome_counts(rr)
        d, a = accuracy_summary(rr)
        rt = [num(r, "t_run_total_s") for r in rr]
        row += [j, i, fmt(max(d), 4), fmt(statistics.median(rt), 3)]
        body.append(row)
    p(md_table(["method", "runs", "L-prism", "box", "rejected", "accepted-inaccurate",
                "max displacement (mm)", "median runtime (s)"], body))
    p("\nThe coarse result of a case is identical for all four methods (same RANSAC seed).\n")

    p("## Boundary and stress characterization (automatic pipeline, frozen method; 3 replicates per fixture)\n")
    bd = data["boundary"]
    body = []
    passing = []
    for cat, cells in (("intended", INTENDED), ("boundary", BOUNDARY), ("severe", SEVERE)):
        for cell in cells:
            rr = [r for r in bd if r["condition_id"] == cell]
            row = [cat, CELL_LABEL[cell]]
            cov = sorted(set(round(float(r["coverage_area_fraction"]), 3) for r in rr))
            for f in FIXTURES:
                ff = [r for r in rr if r["fixture"] == f]
                t, s, i, j = outcome_counts(ff)
                row.append("%d/%d" % (t + s, len(ff)))
            t, s, i, j = outcome_counts(rr)
            ok = (t + s == len(rr) == 6) and i == 0
            if ok:
                passing.append(cell)
            row += [t, s, i, j, "met" if ok else "not met",
                    " / ".join(fmt(c, 3) for c in cov)]
            body.append(row)
    p(md_table(["category", "cell", "L-prism", "box", "true pose", "symmetric", "accepted-inaccurate",
                "rejected", "6/6 screening rule", "coverage fraction"], body))
    n_int = sum(1 for c in INTENDED if c in passing)
    p("\nScreening rule (6/6 geometric successes, no incorrect acceptance): met by %d of %d intended cells; "
      "met by %d of the %d cells in total (%s).\n"
      % (n_int, len(INTENDED), len(passing), len(INTENDED) + len(BOUNDARY) + len(SEVERE),
         ", ".join(CELL_LABEL[c] for c in passing) or "none"))
    cat_rows = []
    for cat, cells in (("intended", INTENDED), ("boundary", BOUNDARY), ("severe", SEVERE)):
        rr = [r for r in bd if r["condition_id"] in cells]
        t, s, i, j = outcome_counts(rr)
        cat_rows.append([cat, len(cells), len(rr), t, s, i, j, "%d/%d" % (t + s, len(rr))])
    p(md_table(["category", "cells", "runs", "true pose", "symmetric", "accepted-inaccurate", "rejected",
                "geometric success"], cat_rows))
    p("\nThese category rates describe the screening matrix only; they are not nominal registration rates.\n")

    p("### Rejection reasons (all rejected runs of the three sets)\n")
    rej = Counter()
    for name, rows in data.items():
        for r in rows:
            if r["result_class"] == "REJECTED":
                rej[(name, r["failed_component"], r["component_outcome"])] += 1
    p(md_table(["set", "failed component", "outcome", "runs"],
               [[k[0], k[1], k[2], v] for k, v in sorted(rej.items())]))
    gr = [r for r in bd if r["result_class"] == "REJECTED" and r["component_outcome"] == "RmseAboveBound"]
    cr = [num(r, "coarse_inlier_rmse_mm") for r in gr]
    acc = [num(r, "coarse_inlier_rmse_mm") for r in bd if success(r)]
    p("\nBoundary runs rejected at the coarse RMSE bound (1.5 mm): %d, coarse RMSE %s-%s mm; "
      "accepted boundary runs: coarse RMSE %s-%s mm.\n"
      % (len(gr), fmt(min(cr), 3), fmt(max(cr), 3), fmt(min(acc), 3), fmt(max(acc), 3)))

    p("## Registration accuracy of accepted runs (symmetry-adjusted whole-part maximum displacement)\n")
    body = []
    for name, rows in data.items():
        for proto in ("A_local", "B_pipeline"):
            rr = [r for r in rows if r["protocol"] == proto and success(r)]
            if not rr:
                continue
            d, a = accuracy_summary(rr)
            margins = []
            for r in rr:
                h = th[r["fixture"]][1]
                margins.append(h / num(r, "sym_adjusted_disp_max_whole_mm"))
            body.append([name, proto, len(rr), fmt(statistics.median(d), 4), fmt(max(d), 4),
                         fmt(statistics.median(a), 5), fmt(max(a), 5), fmt(min(margins), 1)])
    p(md_table(["set", "protocol", "accepted-correct runs", "median displacement (mm)",
                "max displacement (mm)", "median rotation (rad)", "max rotation (rad)",
                "min margin to threshold h"], body))

    p("\n## Runtime (wall-clock seconds per run, single thread)\n")
    body = []
    for name, rows in data.items():
        for proto in ("A_local", "B_pipeline"):
            rr = [r for r in rows if r["protocol"] == proto]
            if not rr:
                continue
            ts = [num(r, "t_run_total_s") for r in rr]
            ta = [num(r, "t_run_total_s") for r in rr if r["quality_gate_accepted"] == "1"]
            tj = [num(r, "t_run_total_s") for r in rr if r["quality_gate_accepted"] != "1"]
            body.append([name, proto, len(rr), fmt(statistics.mean(ts), 2), fmt(statistics.median(ts), 2),
                         fmt(max(ts), 2),
                         fmt(statistics.median(ta), 2) if ta else "NA",
                         fmt(statistics.median(tj), 2) if tj else "NA"])
    p(md_table(["set", "protocol", "runs", "mean (s)", "median (s)", "max (s)",
                "median accepted (s)", "median rejected (s)"], body))
    loc = [r for r in comp if r["protocol"] == "A_local"]
    body = []
    for m in METHOD_ORDER:
        rr = [r for r in loc if r["method"] == m]
        ts = [num(r, "t_run_total_s") for r in rr]
        body.append([METHOD_LABEL[m], len(rr), fmt(statistics.median(ts), 3), fmt(max(ts), 3)])
    p("\nControlled local ICP, runtime per method:\n")
    p(md_table(["method", "runs", "median (s)", "max (s)"], body))
    n24 = [num(r, "t_run_total_s") for r in bd if r["condition_id"] == "n_24000"]
    n15 = [num(r, "t_run_total_s") for r in bd if r["condition_id"] == "n_1500"]
    p("\nAutomatic pipeline, median runtime at 1500 points %.2f s, at 24000 points %.2f s.\n"
      % (statistics.median(n15), statistics.median(n24)))

    p("## Numerical and failure-result integrity\n")
    body = []
    for name, c in integ.items():
        body.append([name, c["runs"], c["accepted"], c["rejected"], c["non_finite_text"],
                     c["accepted_transform_not_finite"],
                     c["accepted_integrity_over_bound"] + c["accepted_missing_integrity"],
                     sci(c["worst_orthonormality"]), sci(c["worst_determinant"]),
                     c["rejected_result_modified"], c["rejected_without_failure_status"],
                     c["accept_class_inconsistent"] + c["unknown_class"]])
    p(md_table(["set", "runs", "accepted", "rejected", "non-finite cells", "non-finite transforms",
                "integrity over 1e-12", "max orthonormality error", "max determinant error",
                "rejected: result modified", "rejected: no failure status", "classification inconsistencies"],
               body))
    return "\n".join(out) + "\n"


# ------------------------------------------------------------------ SVG helpers

class Svg:
    def __init__(self, width, height, title, desc):
        self.w, self.h = width, height
        self.parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" '
                      'role="img" aria-labelledby="t d" font-family="Helvetica, Arial, sans-serif" '
                      'font-size="12">' % (width, height, width, height),
                      "<title id=\"t\">%s</title><desc id=\"d\">%s</desc>" % (escape(title), escape(desc)),
                      '<rect width="100%" height="100%" fill="#ffffff"/>']

    def text(self, x, y, s, size=12, fill=TEXT, anchor="start", weight="normal"):
        self.parts.append('<text x="%.1f" y="%.1f" font-size="%d" fill="%s" text-anchor="%s" '
                          'font-weight="%s">%s</text>' % (x, y, size, fill, anchor, weight, escape(s)))

    def rect(self, x, y, w, h, fill, tip=None, rx=0):
        t = "<title>%s</title>" % escape(tip) if tip else ""
        self.parts.append('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" rx="%s" fill="%s">%s</rect>'
                          % (x, y, w, h, rx, fill, t))

    def line(self, x1, y1, x2, y2, stroke=GRID, width=1, dash=None):
        d = ' stroke-dasharray="%s"' % dash if dash else ""
        self.parts.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="%s"%s/>'
                          % (x1, y1, x2, y2, stroke, width, d))

    def circle(self, cx, cy, r, fill, stroke="#ffffff", tip=None, hollow=False):
        t = "<title>%s</title>" % escape(tip) if tip else ""
        if hollow:
            self.parts.append('<circle cx="%.1f" cy="%.1f" r="%s" fill="#ffffff" stroke="%s" stroke-width="1.6">%s</circle>'
                              % (cx, cy, r, fill, t))
        else:
            self.parts.append('<circle cx="%.1f" cy="%.1f" r="%s" fill="%s" stroke="%s" stroke-width="1">%s</circle>'
                              % (cx, cy, r, fill, stroke, t))

    def diamond(self, cx, cy, r, fill, tip=None):
        t = "<title>%s</title>" % escape(tip) if tip else ""
        pts = "%.1f,%.1f %.1f,%.1f %.1f,%.1f %.1f,%.1f" % (cx, cy - r, cx + r, cy, cx, cy + r, cx - r, cy)
        self.parts.append('<polygon points="%s" fill="%s" stroke="#ffffff" stroke-width="1">%s</polygon>' % (pts, fill, t))

    def save(self, path):
        with open(path, "w") as f:
            f.write("\n".join(self.parts) + "\n</svg>\n")


def legend(svg, x, y, items):
    for label, color in items:
        svg.rect(x, y - 10, 12, 12, color)
        svg.text(x + 17, y, label, fill=TEXT2)
        x += 17 + 7 * len(label) + 22


def stacked_bar(svg, x, y, w, h, counts, total, tip_prefix):
    """counts: list of (count, colour, label). Segments separated by a 2 px surface gap."""
    cx = x
    for n, colour, label in counts:
        if n == 0:
            continue
        sw = w * n / total
        svg.rect(cx, y, max(sw - 2, 1), h, colour, "%s: %d %s" % (tip_prefix, n, label), rx=3)
        svg.text(cx + (sw - 2) / 2, y + h - 4, str(n), size=11,
                 fill="#ffffff" if colour in (C_TRUE, C_BAD) else TEXT, anchor="middle")
        cx += sw


# ------------------------------------------------------------------ figures

def figure_conditions(data, path):
    rows = data["nominal"] + data["boundary"]
    conds = [("nominal", None)] + [(c, "intended") for c in INTENDED] + \
            [(c, "boundary") for c in BOUNDARY] + [(c, "severe") for c in SEVERE]
    left, barw, rh = 250, 420, 17
    width = left + barw + 150
    height = 96 + len(conds) * (2 * rh + 12) + 3 * 18 + 44
    svg = Svg(width, height, "Automatic registration by experimental condition",
              "Stacked bars of true-pose, symmetry-equivalent, accepted-inaccurate and rejected runs "
              "of the frozen automatic registration for each condition and fixture.")
    svg.text(16, 26, "Automatic registration (frozen configuration) by condition", size=15, weight="bold")
    svg.text(16, 46, "Fully automatic global-to-local pipeline, trimmed ICP. Nominal: 5 runs per fixture; "
             "other cells: 3 runs per fixture.", fill=TEXT2)
    legend(svg, 16, 70, [("true pose", C_TRUE), ("symmetry-equivalent pose", C_SYM),
                         ("accepted, inaccurate", C_BAD), ("rejected (no usable transform)", C_REJ)])
    y = 96
    last_cat = "x"
    for cond, cat in conds:
        if cat != last_cat:
            if cat:
                svg.text(16, y + 11, {"intended": "Intended-condition cells", "boundary": "Boundary cells",
                                      "severe": "Severe cells"}[cat], fill=TEXT2, weight="bold")
                y += 18
            last_cat = cat
        svg.text(left - 10, y + rh - 5, CELL_LABEL[cond], anchor="end")
        for k, f in enumerate(FIXTURES):
            rr = [r for r in rows if r["condition_id"] == cond and r["fixture"] == f]
            t, s, i, j = outcome_counts(rr)
            yy = y + k * (rh + 2)
            stacked_bar(svg, left, yy, barw, rh, [(t, C_TRUE, "true pose"), (s, C_SYM, "symmetry-equivalent"),
                                                  (i, C_BAD, "accepted, inaccurate"), (j, C_REJ, "rejected")],
                        len(rr), "%s, %s" % (CELL_LABEL[cond], FIXTURE_LABEL[f]))
            svg.text(left + barw + 8, yy + rh - 4, "%s %d/%d" % (FIXTURE_LABEL[f], t + s, len(rr)),
                     size=11, fill=TEXT2)
        y += 2 * rh + 12
    svg.text(16, height - 14, "Geometric success = true pose + symmetry-equivalent. Boundary-cell results are "
             "screening counts, not nominal registration rates.", size=11, fill=TEXT2)
    svg.save(path)


def figure_comparative(data, th, path):
    comp = data["comparative"]
    nom = [r for r in data["nominal"] if int(r["replicate"]) in (5, 6)]
    width, left, barw, rh = 900, 250, 300, 17
    height = 760
    svg = Svg(width, height, "Comparative ICP registration accuracy and robustness",
              "Outcome counts of four ICP methods for controlled local registration and for the automatic "
              "pipeline, and the whole-part maximum displacement of accepted correct runs.")
    svg.text(16, 26, "Comparative ICP evaluation", size=15, weight="bold")
    legend(svg, 16, 50, [("true pose", C_TRUE), ("symmetry-equivalent pose", C_SYM),
                         ("accepted, inaccurate", C_BAD), ("rejected (no usable transform)", C_REJ)])
    y = 84
    svg.text(16, y, "A. Controlled local ICP (identical initial pose per case; both fixtures, 2 replicates)",
             weight="bold")
    y += 14
    groups = []  # (label, rows, y)
    for cond in ("nominal", "outl_0p05"):
        svg.text(16, y + 12, CELL_LABEL.get(cond, cond), fill=TEXT2, weight="bold")
        y += 18
        for m in METHOD_ORDER:
            rr = [r for r in comp if r["protocol"] == "A_local" and r["condition_id"] == cond and r["method"] == m]
            t, s, i, j = outcome_counts(rr)
            svg.text(left - 10, y + rh - 5, METHOD_LABEL[m], anchor="end")
            stacked_bar(svg, left, y, barw, rh, [(t, C_TRUE, "true pose"), (s, C_SYM, "symmetry-equivalent"),
                                                 (i, C_BAD, "accepted, inaccurate"), (j, C_REJ, "rejected")],
                        len(rr), "controlled local, %s, %s" % (cond, METHOD_LABEL[m]))
            svg.text(left + barw + 8, y + rh - 4, "%d/%d" % (t + s, len(rr)), size=11, fill=TEXT2)
            y += rh + 4
        y += 6
    y += 8
    svg.text(16, y, "B. Fully automatic pipeline (clean inputs; both fixtures, 2 replicates)", weight="bold")
    y += 18
    rows_b = [r for r in comp if r["protocol"] == "B_pipeline"] + nom
    for m in METHOD_ORDER:
        rr = [r for r in rows_b if r["method"] == m]
        t, s, i, j = outcome_counts(rr)
        svg.text(left - 10, y + rh - 5, METHOD_LABEL[m], anchor="end")
        stacked_bar(svg, left, y, barw, rh, [(t, C_TRUE, "true pose"), (s, C_SYM, "symmetry-equivalent"),
                                             (i, C_BAD, "accepted, inaccurate"), (j, C_REJ, "rejected")],
                    len(rr), "automatic, %s" % METHOD_LABEL[m])
        svg.text(left + barw + 8, y + rh - 4, "%d/%d" % (t + s, len(rr)), size=11, fill=TEXT2)
        y += rh + 4
    y += 22
    # Panel C: accuracy of accepted correct runs, log scale.
    svg.text(16, y, "C. Accuracy of accepted correct runs: whole-part maximum displacement (mm, log scale)",
             weight="bold")
    y += 8
    lo, hi = 0.003, 1.2
    px0, px1 = left, left + barw + 120

    def xpos(v):
        return px0 + (math.log10(v) - math.log10(lo)) / (math.log10(hi) - math.log10(lo)) * (px1 - px0)
    top = y + 6
    nrows = len(METHOD_ORDER) * 2
    bottom = top + nrows * 20 + 6
    for tick in (0.003, 0.01, 0.03, 0.1, 0.3, 1.0):
        svg.line(xpos(tick), top, xpos(tick), bottom)
        svg.text(xpos(tick), bottom + 14, ("%g" % tick), size=11, fill=TEXT2, anchor="middle")
    for f, dash in (("l_prism", "4 3"), ("box", "1 3")):
        h = th[f][1]
        svg.line(xpos(h), top, xpos(h), bottom, stroke=TEXT2, width=1.2, dash=dash)
    svg.text(px0, bottom + 30, "Dashed lines: accuracy threshold h (L-prism %.3f mm, dotted box %.3f mm); "
             "the rotation criterion h/L applies in addition." % (th["l_prism"][1], th["box"][1]),
             size=11, fill=TEXT2)
    yy = top + 8
    for m in METHOD_ORDER:
        for label, proto, src in (("local", "A_local", comp), ("automatic", "B_pipeline", rows_b)):
            rr = [r for r in src if r["protocol"] == proto and r["method"] == m]
            ok = [r for r in rr if success(r)]
            nrej = len(rr) - len(ok)
            svg.text(left - 10, yy + 4, "%s, %s" % (METHOD_LABEL[m], label), anchor="end", size=11)
            for r in ok:
                v = max(num(r, "sym_adjusted_disp_max_whole_mm"), lo * 1.01)
                tip = "%s %s %s: %.4f mm" % (label, FIXTURE_LABEL[r["fixture"]], METHOD_LABEL[m],
                                             num(r, "sym_adjusted_disp_max_whole_mm"))
                if proto == "A_local":
                    svg.circle(xpos(v), yy, 3.6, C_TRUE, tip=tip)
                else:
                    svg.diamond(xpos(v), yy, 4.4, C_SYM, tip=tip)
            svg.text(px1 + 8, yy + 4, "%d accepted, %d rejected" % (len(ok), nrej), size=11, fill=TEXT2)
            yy += 20
    svg.text(16, bottom + 46, "Circles: controlled local ICP. Diamonds: automatic pipeline. Rejected runs have no "
             "accepted pose and are not plotted; their number is printed per row.", size=11, fill=TEXT2)
    svg.h = int(bottom + 60)
    svg.parts[0] = svg.parts[0].replace('height="%d"' % height, 'height="%d"' % svg.h) \
                               .replace("0 0 %d %d" % (width, height), "0 0 %d %d" % (width, svg.h))
    svg.save(path)


def figure_runtime(data, path):
    comp, bd, nom = data["comparative"], data["boundary"], data["nominal"]
    width, left = 900, 250
    lo, hi = 0.03, 20.0
    px0, px1 = left, 700

    def xpos(v):
        v = min(max(v, lo), hi)
        return px0 + (math.log10(v) - math.log10(lo)) / (math.log10(hi) - math.log10(lo)) * (px1 - px0)
    conds = [("nominal", nom)] + [(c, [r for r in bd if r["condition_id"] == c]) for c in INTENDED + BOUNDARY + SEVERE]
    nrows = 22
    height = 80 + nrows * 20 + 74
    svg = Svg(width, height, "Registration runtime comparison",
              "Wall-clock runtime per run for controlled local ICP methods and for the automatic pipeline "
              "by condition, accepted and rejected runs distinguished.")
    svg.text(16, 26, "Registration runtime (wall-clock seconds per run, single thread, log scale)", size=15, weight="bold")
    svg.circle(24, 48, 4, C_TRUE)
    svg.text(34, 52, "accepted run", fill=TEXT2)
    svg.circle(150, 48, 4, C_REJ if False else "#666666", hollow=True)
    svg.text(160, 52, "rejected run (earlier stop, no transform)", fill=TEXT2)
    y = 80
    top = y
    ticks = (0.03, 0.1, 0.3, 1, 3, 10)
    bottom = top + nrows * 20 + 60
    for tk in ticks:
        svg.line(xpos(tk), top + 4, xpos(tk), bottom - 40)
        svg.text(xpos(tk), bottom - 26, "%g" % tk, size=11, fill=TEXT2, anchor="middle")

    def strip(label, rr, yy, colour):
        svg.text(left - 10, yy + 4, label, anchor="end", size=11)
        for r in rr:
            v = num(r, "t_run_total_s")
            acc = r["quality_gate_accepted"] == "1"
            svg.circle(xpos(v), yy, 3.6, colour if acc else "#666666",
                       tip="%s %s: %.3f s%s" % (r["condition_id"], FIXTURE_LABEL[r["fixture"]], v,
                                                "" if acc else " (rejected)"), hollow=not acc)
        med = statistics.median(num(r, "t_run_total_s") for r in rr)
        svg.text(px1 + 12, yy + 4, "median %.2f s" % med, size=11, fill=TEXT2)

    svg.text(16, y + 14, "Controlled local ICP (Protocol A, 8 runs per method)", fill=TEXT2, weight="bold")
    yy = y + 32
    for m in METHOD_ORDER:
        strip(METHOD_LABEL[m], [r for r in comp if r["protocol"] == "A_local" and r["method"] == m], yy, C_TRUE)
        yy += 20
    svg.text(16, yy + 10, "Automatic pipeline, frozen method, by condition", fill=TEXT2, weight="bold")
    yy += 28
    for cond, rr in conds:
        strip(CELL_LABEL[cond], rr, yy, C_SYM)
        yy += 20
    svg.text(16, bottom - 4, "Automatic runtime includes preprocessing, FPFH, RANSAC, ICP and the final "
             "assessment; local runtime is the optimizer only.", size=11, fill=TEXT2)
    svg.save(path)


def selftest():
    lo, hi = clopper_pearson(10, 10)  # lower limit = (alpha / 2) ** (1 / n)
    assert abs(lo - 0.025 ** 0.1) < 1e-9 and hi == 1.0
    lo, hi = clopper_pearson(0, 10)
    assert lo == 0.0 and abs(hi - (1 - 0.025 ** 0.1)) < 1e-9
    lo, hi = clopper_pearson(5, 10)  # tabulated: 0.187 - 0.813
    assert abs(lo - 0.1871) < 1e-3 and abs(hi - 0.8129) < 1e-3


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--selftest":
        selftest()
        print("selftest ok")
        return
    root = sys.argv[1] if len(sys.argv) > 1 else "results/benchmark"
    figdir = sys.argv[2] if len(sys.argv) > 2 else "docs/figures"
    data = load(root)
    th = thresholds(data)
    integ = integrity(data)
    os.makedirs(figdir, exist_ok=True)
    sys.stdout.write(report(data, th, integ))
    figure_conditions(data, os.path.join(figdir, "automatic_registration_by_condition.svg"))
    figure_comparative(data, th, os.path.join(figdir, "comparative_icp.svg"))
    figure_runtime(data, os.path.join(figdir, "registration_runtime.svg"))


if __name__ == "__main__":
    main()
