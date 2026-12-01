#!/usr/bin/env python3
"""Tables and figures of the registration-induced metrology experiments
(docs/registration_metrology_validation.md).

    python3 -I scripts/analyze_registration_metrology_results.py <results root> [figure directory]

Reads <root>/alignment/alignment_runs.csv, <root>/absorption/absorption_runs.csv,
<root>/auto/auto_runs.csv, <root>/runtime_N*/{runtime_results,runtime_timing}.csv and the
/usr/bin/time outputs, writes <root>/tables.md and four SVG figures (default <root>/figures).
Standard library only; it reuses the SVG primitives of the existing analysis scripts. Dispersion
across the five seeds of a cell is mean and range (no bootstrap); proportions are counts. Undefined
values are NA. The script enforces no threshold (SPEC §16.3).
"""

import csv
import glob
import importlib.util
import math
import os
import statistics
import sys
from collections import OrderedDict, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


_sq = _load("analyze_scan_quality_results")
Svg, Axes, legend = _sq.Svg, _sq.Axes, _sq.legend
TEXT, TEXT2, GRID = _sq.TEXT, _sq.TEXT2, _sq.GRID
BLUE, GREEN, RED, GREY, ORANGE = _sq.BLUE, _sq.GREEN, _sq.RED, _sq.GREY, _sq.ORANGE
VERDICTS = ["PASS", "FAIL", "INCONCLUSIVE", "INSUFFICIENT COVERAGE"]
VCOL = {"PASS": GREEN, "FAIL": RED, "INCONCLUSIVE": ORANGE, "INSUFFICIENT COVERAGE": GREY}
EXPECTED = {"alignment": 135, "absorption": 60, "auto": 30}


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def f(v):
    return None if v in ("NA", "", None) else float(v)


def fmt(v, d=3):
    if v is None:
        return "NA"
    if v != 0 and (abs(v) < 10 ** -d or abs(v) >= 10 ** 5):
        return "%.2e" % v
    return ("%." + str(d) + "f") % v


def mean_range(vals, d=3):
    v = [x for x in vals if x is not None]
    if not v:
        return "NA"
    return "%s [%s, %s]" % (fmt(statistics.mean(v), d), fmt(min(v), d), fmt(max(v), d))


def md_table(header, body):
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in body]
    return "\n".join(out) + "\n"


def vcount(rows, key="verdict"):
    c = {v: 0 for v in VERDICTS}
    other = 0
    for r in rows:
        if r[key] in c:
            c[r[key]] += 1
        else:
            other += 1
    return c, other


def vstr(rows, key="verdict"):
    c, other = vcount(rows, key)
    s = " / ".join(str(c[v]) for v in VERDICTS)
    return s + (" (+%d none)" % other if other else "")


def group(rows, *keys):
    g = OrderedDict()
    for r in rows:
        g.setdefault(tuple(r[k] for k in keys), []).append(r)
    return g


def col(rows, key):
    return [f(r[key]) for r in rows]


def num_sum(rows, key):
    return sum(f(r[key]) or 0.0 for r in rows)


# ---------------------------------------------------------------- tables

def table_alignment(rows):
    out = ["### TA1. Alignment sensitivity (experiment A; 5 seeds per row; mean [min, max])\n",
           "Verdict columns: PASS / FAIL / INCONCLUSIVE / INSUFFICIENT COVERAGE of the perturbed alignment; "
           "the reference verdict is in the last column. `|δp|` exact rigid displacement (maximum over points), "
           "`δn` normal displacement and `|Δd|` analytic signed-distance change (maximum over face-interior points), "
           "`in→out` and `out→in` classification changes over the pairs resolved in both alignments.\n"]
    body = []
    for (cond, var), rs in group([r for r in rows if r["variant"] != "P00"], "condition", "variant").items():
        refrs = [r for r in rows if r["variant"] == "P00" and r["condition"] == cond]
        body.append([cond, var, rs[0]["description"], vstr(rs),
                     mean_range(col(rs, "disp_exact_max")), mean_range(col(rs, "face_normal_disp_max")),
                     mean_range(col(rs, "face_sd_change_max")),
                     mean_range(col(rs, "cls_all_in_out"), 0), mean_range(col(rs, "cls_all_out_in"), 0),
                     mean_range(col(rs, "regions"), 1), mean_range(col(rs, "regions_artificial"), 1),
                     vstr(refrs, "verdict")])
    out.append(md_table(["cond", "id", "perturbation", "verdicts", "|δp| max (mm)", "δn max (mm)",
                         "|Δd| max (mm)", "in→out", "out→in", "regions", "artificial", "reference"], body))
    out.append("\n### TA2. Defect masking and amplification (D1, D2; attenuation not clipped)\n")
    body = []
    for (cond, var), rs in group([r for r in rows if r["variant"] != "P00" and r["condition"] != "D0"],
                                 "condition", "variant").items():
        body.append([cond, var, rs[0]["description"], mean_range(col(rs, "peak_true")),
                     mean_range(col(rs, "peak_est")), mean_range(col(rs, "atten_peak")),
                     mean_range(col(rs, "atten_mean")), mean_range(col(rs, "geo_out_ref"), 0),
                     mean_range(col(rs, "geo_out_est"), 0), mean_range(col(rs, "elig_signed_pairs"), 0),
                     mean_range(col(rs, "ldef_positive_in_regions"), 0), vstr(rs)])
    out.append(md_table(["cond", "id", "perturbation", "peak true (mm)", "peak est (mm)", "atten. peak",
                         "atten. mean", "geo out (ref)", "geo out (est)", "|E|",
                         "underlying exceedances in regions", "verdicts"], body))
    out.append("\n### TA3. Numerical checks of the pairing (all rows)\n")
    ok = [r for r in rows]
    pert = [r for r in rows if r["variant"] != "P00"]
    checks = [
        ("classifier vs analytic observed exceedance: misclassified points (max over rows)", max(col(ok, "m1_misclassified"))),
        ("face interiors: max |sd change − δn| (mm)", max(f(r["face_sd_minus_normal_max"]) or 0 for r in ok)),
        ("face interiors: max |pipeline change − δn| (mm)", max(f(r["face_pipeline_minus_normal_max"]) or 0 for r in ok)),
        ("pipeline − analytic change, max (mm)", max(f(r["pipeline_minus_analytic_change_max"]) or 0 for r in ok)),
        ("algorithm error signed, max (mm)", max(f(r["alg_signed_err_max"]) or 0 for r in ok)),
        ("algorithm error unsigned, max (mm)", max(f(r["alg_unsigned_err_max"]) or 0 for r in ok)),
        ("first-order residual, max over rotations (mm)", max((f(r["disp_first_order_resid_max"]) or 0) for r in pert)),
        ("unresolved + ambiguous points, total over rows", num_sum(ok, "unresolved") + num_sum(ok, "sign_ambiguous")),
        ("non-face-interior pairs (edge, corner, ambiguous, changed), total",
         num_sum(pert, "feat_edge_corner") + num_sum(pert, "feat_ambiguous") + num_sum(pert, "feat_face_changed")),
    ]
    out.append(md_table(["check", "value"], [[a, fmt(b, 4)] for a, b in checks]))
    out.append("\n### TA4. Rigid displacement, first-order residual and normal displacement (D0, 5 seeds)\n")
    body = []
    for (cond, var), rs in group([r for r in rows if r["condition"] == "D0" and r["variant"] != "P00"],
                                 "condition", "variant").items():
        body.append([var, mean_range(col(rs, "disp_exact_max")), mean_range(col(rs, "disp_first_order_resid_max")),
                     mean_range(col(rs, "face_normal_disp_max")), mean_range(col(rs, "face_disp_rms")),
                     mean_range(col(rs, "face_normal_disp_rms")), mean_range(col(rs, "nonface_sd_change_max")),
                     mean_range(col(rs, "feat_face_interior"), 0),
                     mean_range([(f(r["feat_edge_corner"]) or 0) + (f(r["feat_ambiguous"]) or 0)
                                 + (f(r["feat_face_changed"]) or 0) for r in rs], 0)])
    out.append(md_table(["id", "|δp| max", "|δp − δp₁| max", "δn max", "|δp| rms (face)", "δn rms (face)",
                         "|Δd| max (non-face)", "face-interior pairs", "other pairs"], body))
    return "\n".join(out)


def table_absorption(rows):
    out = ["### TB1. ICP pose error and defect-induced bias (experiment B; mean [min, max] over 5 seeds)\n",
           "`truth`: ICP result against the true alignment (sampling drift plus defect effect); `ctrl`: the same "
           "variant against its own defect-free control of the same seed (defect-induced bias; relative "
           "transformation `T_ICP,defect ∘ T_ICP,control⁻¹` in the CAD frame). Rotation is the geodesic angle. "
           "Displacements in mm; `defect dz` is the z component of the displacement of the defect centre.\n"]
    body = []
    for (cond, var), rs in group(rows, "condition", "variant").items():
        acc = [r for r in rs if r["icp_accepted"] == "1"]
        body.append([cond, var, "%d/%d" % (len(acc), len(rs)),
                     mean_range(col(acc, "truth_rot_rad"), 5), mean_range(col(acc, "truth_centre_mm"), 4),
                     mean_range(col(acc, "truth_defect_dz_mm"), 4), mean_range(col(acc, "truth_disp_max_mm"), 4),
                     mean_range(col(acc, "ctrl_rot_rad"), 5), mean_range(col(acc, "ctrl_centre_mm"), 4),
                     mean_range(col(acc, "ctrl_defect_dz_mm"), 4), mean_range(col(acc, "ctrl_disp_max_mm"), 4)])
    out.append(md_table(["cond", "ICP", "accepted", "truth rot (rad)", "truth centre", "truth defect dz",
                         "truth max disp", "ctrl rot (rad)", "ctrl centre", "ctrl defect dz", "ctrl max disp"], body))
    out.append("\n### TB2. Defect attenuation and measurement error (eligible population E; attenuation not clipped)\n")
    out.append("`atten_peak = 1 − peak_ICP / peak_true`, `atten_mean` likewise for the mean over E (NA when the "
               "denominator is not positive). Negative: amplification. Above 1: reversal of that aggregate "
               "directional statistic. |E| is the number of geometric members with a determined sign in both "
               "alignments (geometric members in the last but one column).\n")
    body = []
    for (cond, var), rs in group([r for r in rows if r["condition"] != "C0"], "condition", "variant").items():
        acc = [r for r in rs if r["icp_accepted"] == "1"]
        body.append([cond, var, mean_range(col(acc, "peak_true")), mean_range(col(acc, "peak_est")),
                     mean_range(col(acc, "atten_peak")), mean_range(col(acc, "atten_mean")),
                     mean_range(col(acc, "elig_signed_pairs"), 0), mean_range(col(acc, "geo_points"), 0),
                     mean_range(col(acc, "err_signed_E_rms"), 4), mean_range(col(acc, "err_signed_E_max"), 4),
                     mean_range(col(acc, "err_unsigned_G_max"), 4)])
    out.append(md_table(["cond", "ICP", "peak true", "peak ICP", "atten. peak", "atten. mean", "|E|", "members",
                         "signed err E rms", "signed err E max", "unsigned err G max"], body))
    out.append("\n### TB3. Unaffected surface, classification, regions and verdicts\n")
    out.append("Unaffected: non-members with a determined sign. `out ref/est`: unaffected points classified out of "
               "tolerance under the true alignment and after ICP. Verdicts: PASS / FAIL / INCONCLUSIVE / "
               "INSUFFICIENT COVERAGE.\n")
    body = []
    for (cond, var), rs in group(rows, "condition", "variant").items():
        acc = [r for r in rs if r["icp_accepted"] == "1"]
        body.append([cond, var, mean_range(col(acc, "unaff_dev_rms"), 4), mean_range(col(acc, "unaff_dev_max"), 4),
                     mean_range(col(acc, "err_signed_U_max"), 4), mean_range(col(acc, "err_unsigned_U_max"), 4),
                     mean_range(col(acc, "unaff_out_ref"), 0), mean_range(col(acc, "unaff_out_est"), 0),
                     mean_range(col(acc, "geo_out_ref"), 0), mean_range(col(acc, "geo_out_est"), 0),
                     mean_range(col(acc, "regions"), 1), mean_range(col(acc, "regions_artificial"), 1),
                     vstr(rs[:0] + acc), vstr(acc, "ref_verdict")])
    out.append(md_table(["cond", "ICP", "unaff dev rms", "unaff dev max", "signed err U max", "unsigned err U max",
                         "unaff out ref", "unaff out ICP", "geo out ref", "geo out ICP", "regions", "artificial",
                         "verdicts (ICP)", "verdicts (true)"], body))
    out.append("\n### TB4. ICP outcomes and residuals (reference only; the residual is not accuracy)\n")
    body = []
    for (cond, var), rs in group(rows, "condition", "variant").items():
        oc = defaultdict(int)
        for r in rs:
            oc[r["icp_outcome"]] += 1
        body.append([cond, var, ", ".join("%s %d" % kv for kv in sorted(oc.items())),
                     mean_range(col(rs, "icp_iterations"), 0), mean_range(col(rs, "icp_rmse_mm"), 4)])
    out.append(md_table(["cond", "ICP", "outcomes", "iterations", "final inlier RMSE (mm)"], body))
    return "\n".join(out)


def table_auto(rows):
    out = ["### TC1. Automatic registration attempts (experiment C; frozen configuration, trimmed ICP)\n"]
    body = []
    for (cond,), rs in group(rows, "condition").items():
        acc = [r for r in rs if r["accepted"] == "1"]
        rej = [r for r in rs if r["accepted"] != "1"]
        labels = defaultdict(int)
        for r in acc:
            labels[r["pose_label"]] += 1
        comps = defaultdict(int)
        for r in rej:
            comps["%s/%s" % (r["failed_component"], r["component_outcome"])] += 1
        body.append([cond, len(rs), len(acc), len(rej),
                     ", ".join("%s %d" % kv for kv in sorted(labels.items())) or "-",
                     ", ".join("%s %d" % kv for kv in sorted(comps.items())) or "-"])
    out.append(md_table(["condition", "attempted", "accepted", "rejected", "accepted pose labels",
                         "rejected: failed component / outcome"], body))
    out.append("\nTotals: attempted %d, accepted %d, rejected %d. Rejected attempts keep their place in the "
               "denominator and have no pose label, no downstream measurement and no verdict.\n" %
               (len(rows), sum(r["accepted"] == "1" for r in rows), sum(r["accepted"] != "1" for r in rows)))
    out.append("\n### TC2. Downstream comparison against the true-alignment reference (accepted attempts)\n")
    out.append("`raw max disp`: whole-part maximum displacement of the estimate against the true alignment. "
               "Classification changes are over points resolved in both alignments. `loc` is the distance from "
               "the centroid of the region with most geometric members to the true defect centre in the true CAD "
               "frame; `loc (sym)` is the symmetry-adjusted validation comparison (the applied symmetry is "
               "reported; no correction is applied to any operational input).\n")
    body = []
    for r in rows:
        if r["accepted"] != "1":
            continue
        body.append([r["condition"], r["seed"], r["pose_label"], r["symmetry_applied"],
                     fmt(f(r["raw_disp_max_mm"]), 3), fmt(f(r["cls_all_in_out"]), 0), fmt(f(r["cls_all_out_in"]), 0),
                     fmt(f(r["geo_out_ref"]), 0), fmt(f(r["geo_out_est"]), 0), fmt(f(r["unaff_out_est"]), 0),
                     "%s→%s" % (r["ref_verdict"], r["verdict"]), fmt(f(r["ref_loc_err_mm"]), 3),
                     fmt(f(r["loc_err_mm"]), 3), fmt(f(r["loc_err_sym_adjusted_mm"]), 3)])
    out.append(md_table(["condition", "k", "pose", "symmetry", "raw max disp", "in→out", "out→in", "geo out ref",
                         "geo out est", "unaff out est", "verdict (true→est)", "loc ref", "loc", "loc (sym)"], body))
    return "\n".join(out)


def median(v):
    v = sorted(v)
    n = len(v)
    return v[n // 2] if n % 2 else 0.5 * (v[n // 2 - 1] + v[n // 2])


COMPONENTS = [("index_build_s", "distance index build"), ("unsigned_deviation_s", "unsigned deviation"),
              ("signed_deviation_s", "signed deviation"), ("tolerance_classification_s", "tolerance classification"),
              ("population_s", "population ledger"), ("defect_grouping_s", "defect grouping"),
              ("coverage_s", "coverage"), ("verdict_s", "verdict"),
              ("run_inspection_overlapping_s", "orchestration (overlaps the five above)"),
              ("report_model_s", "report model"), ("report_json_s", "report JSON"), ("report_html_s", "report HTML")]


def parse_time(path):
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        line = line.strip()
        if line.startswith("Maximum resident set size"):
            out["rss_mb"] = float(line.split(":")[1]) / 1024.0
        elif line.startswith("Elapsed (wall clock)"):
            t = line.split("):")[1].strip().split(":")
            sec = 0.0
            for x in t:
                sec = sec * 60 + float(x)
            out["wall_s"] = sec
        elif line.startswith("User time"):
            out["user_s"] = float(line.split(":")[1])
    return out


def load_runtime(root):
    timing, results, proc = [], [], {}
    dirs = [d for d in glob.glob(os.path.join(root, "runtime_N*")) if os.path.isdir(d)]
    for d in sorted(dirs, key=lambda p: int(p.rsplit("N", 1)[1])):
        n = int(d.rsplit("N", 1)[1])
        timing += read(os.path.join(d, "runtime_timing.csv"))
        results += read(os.path.join(d, "runtime_results.csv"))
        proc[n] = parse_time(d + ".time")
    return timing, results, proc


def table_runtime(timing, results, proc):
    out = ["### TD1. Component runtime (experiment D; median [min, max] of 3 measured passes, seconds)\n",
           "Wall clock (`steady_clock`), single thread, the existing build **without optimization flags**; "
           "absolute values are not representative of an optimized Release build. The orchestration time "
           "overlaps the population, grouping, coverage and verdict components; component times are not summed "
           "into an end-to-end figure.\n"]
    sizes = sorted({int(r["scan_points"]) for r in timing})
    for cond in ["noise_free", "noise0.125"]:
        out.append("\n**%s**\n" % cond)
        body = []
        for key, label in COMPONENTS:
            row = [label]
            for n in sizes:
                v = [float(r[key]) for r in timing if int(r["scan_points"]) == n and r["condition"] == cond
                     and r["warmup"] == "0"]
                row.append("%s [%s, %s]" % (fmt(median(v), 4), fmt(min(v), 4), fmt(max(v), 4)) if v else "NA")
            body.append(row)
        out.append(md_table(["component"] + ["N = %d" % n for n in sizes], body))
    out.append("\n### TD2. Deterministic results and process-level peak memory\n")
    body = []
    for r in results:
        body.append([r["scan_points"], r["condition"], r["evaluated"], r["out_of_tolerance"], r["accepted_regions"],
                     r["verdict"], fmt(f(r["coverage"]), 4), r["result_json_bytes"], r["report_html_bytes"]])
    out.append(md_table(["N", "condition", "evaluated", "out of tolerance", "regions", "verdict", "coverage",
                         "result.json bytes", "report.html bytes"], body))
    body = [[n, fmt(p.get("rss_mb"), 1), fmt(p.get("wall_s"), 1), fmt(p.get("user_s"), 1)]
            for n, p in sorted(proc.items())]
    out.append("\nProcess-level peak resident set size and elapsed time of one process per size (both conditions, "
               "all passes; includes scan generation; not a component-level figure):\n")
    out.append(md_table(["N", "peak RSS (MB)", "wall (s)", "user (s)"], body))
    return "\n".join(out)


# --------------------------------------------------------------- figures

def figure_alignment(rows, path):
    svg = Svg(900, 360, "Alignment-induced measurement error",
              "Actual signed-distance change against normal displacement and rigid displacement, and attenuation of defect peaks")
    svg.text(16, 22, "Alignment sensitivity (supplied perturbed alignment, 5 seeds)", size=15, weight="bold")
    ax = Axes(svg, 60, 60, 360, 240, (0.0, 0.75), (0.0, 0.75))
    ax.frame([0.0, 0.25, 0.5, 0.75], [0.0, 0.25, 0.5, 0.75], "displacement (mm)", "|Δd| max on face interiors (mm)",
             "%.2f", "%.2f")
    ax.polyline([(0, 0), (0.75, 0.75)], GREY, dash="4 3")
    svg.line(ax.tx(0.25), ax.y0, ax.tx(0.25), ax.y0 + ax.h, stroke=TEXT2, dash="4 3")
    svg.line(ax.x0, ax.ty(0.25), ax.x0 + ax.w, ax.ty(0.25), stroke=TEXT2, dash="4 3")
    for (cond, var), rs in group([r for r in rows if r["condition"] == "D0" and r["variant"] != "P00"],
                                 "condition", "variant").items():
        dn = statistics.mean(col(rs, "face_normal_disp_max"))
        dd = statistics.mean(col(rs, "face_sd_change_max"))
        dp = statistics.mean(col(rs, "disp_exact_max"))
        c, _ = vcount(rs)
        colour = RED if c["FAIL"] else (GREEN if c["PASS"] == len(rs) else ORANGE)
        svg.circle(ax.tx(dn), ax.ty(dd), 4.5, colour, tip="%s |Δd| %.4f at δn %.4f" % (var, dd, dn))
        svg.circle(ax.tx(dp), ax.ty(dd), 4.5, colour, tip="%s |Δd| %.4f at |δp| %.4f" % (var, dd, dp), hollow=True)
        svg.text(ax.tx(dn) + 6, ax.ty(dd) - 5, var, size=10, fill=TEXT2)
    svg.text(60, 330, "filled: against normal displacement δn (on the identity line); hollow: against rigid displacement |δp|", size=11, fill=TEXT2)
    svg.text(60, 346, "colour: verdict of the defect-free part (green PASS, red FAIL); dashed lines: the 0.25 mm tolerance", size=11, fill=TEXT2)
    ax = Axes(svg, 540, 60, 330, 240, (0.5, 6.5), (-1.0, 1.0))
    ax.frame([], [-1.0, -0.5, 0.0, 0.5, 1.0], "", "attenuation of the defect peak", "%.1f")
    svg.line(ax.x0, ax.ty(0.0), ax.x0 + ax.w, ax.ty(0.0), stroke=TEXT2)
    order = ["P02", "P03", "P04", "P05", "P08", "P10"]
    for i, p in enumerate(order):
        x = i + 1
        svg.text(ax.tx(x), ax.y0 + ax.h + 14, p, size=11, fill=TEXT2, anchor="middle")
        for cond, colour, dx in (("D1", BLUE, -0.12), ("D2", ORANGE, 0.12)):
            rs = [r for r in rows if r["condition"] == cond and r["variant"] == p]
            vals = [v for v in col(rs, "atten_peak") if v is not None]
            if not vals:
                continue
            m = statistics.mean(vals)
            svg.line(ax.tx(x + dx), ax.ty(max(-1.0, min(vals))), ax.tx(x + dx), ax.ty(min(1.0, max(vals))), stroke=colour, width=2)
            svg.circle(ax.tx(x + dx), ax.ty(max(-1.0, min(1.0, m))), 4.5, colour, tip="%s %s mean %.3f" % (cond, p, m))
            c, _ = vcount(rs)
            vv = max(c, key=lambda k: c[k])
            svg.rect(ax.tx(x + dx) - 4, ax.ty(-0.97), 8, 8, VCOL[vv], tip="%s %s verdict %s (%d of %d)" % (cond, p, vv, c[vv], len(rs)))
    svg.text(540, 330, "positive: attenuation; negative: amplification (not clipped; values beyond ±1 are drawn at the edge)", size=11, fill=TEXT2)
    svg.text(540, 346, "bottom squares: most frequent verdict (green PASS, red FAIL)", size=11, fill=TEXT2)
    legend(svg, 560, 40, [("D1 pocket", BLUE), ("D2 bump", ORANGE)])
    svg.save(path)


def figure_absorption(rows, path):
    svg = Svg(900, 360, "ICP defect absorption", "Defect-induced pose bias, defect peak attenuation and unaffected-surface deviation")
    svg.text(16, 22, "ICP started at the true alignment (experimental initialization): defect absorption", size=15, weight="bold")
    conds = ["C0", "Lp", "Lb", "Wd", "Wb", "F"]
    ccol = {"M1_trimmed": BLUE, "M2_eigen": ORANGE}

    def panel(x0, key, yr, ticks, ylabel, skip_c0, ref=None, fmt_="%.2f"):
        ax = Axes(svg, x0, 60, 250, 230, (0.5, len(conds) + 0.5), yr)
        ax.frame([], ticks, "", ylabel, fmt_)
        for i, c in enumerate(conds):
            svg.text(ax.tx(i + 1), ax.y0 + ax.h + 14, c, size=11, fill=TEXT2, anchor="middle")
            if skip_c0 and c == "C0":
                continue
            for v, colour, dx in (("M1_trimmed", BLUE, -0.15), ("M2_eigen", ORANGE, 0.15)):
                for r in rows:
                    if r["condition"] == c and r["variant"] == v:
                        y = f(r[key])
                        if y is not None:
                            svg.circle(ax.tx(i + 1 + dx), ax.ty(max(yr[0], min(yr[1], y))), 3.2, colour,
                                       tip="%s %s seed %s: %.4f" % (c, v, r["seed"], y))
        if ref is not None:
            svg.line(ax.x0, ax.ty(ref), ax.x0 + ax.w, ax.ty(ref), stroke=TEXT2, dash="4 3")
        return ax

    panel(60, "ctrl_disp_max_mm", (0.0, 0.3), [0.0, 0.1, 0.2, 0.3], "max displacement vs control (mm)", True)
    panel(350, "atten_peak", (-0.1, 0.6), [0.0, 0.2, 0.4, 0.6], "attenuation of the defect peak", True, ref=0.0)
    panel(640, "unaff_dev_max", (0.0, 0.3), [0.0, 0.1, 0.2, 0.25, 0.3], "max |deviation| on unaffected surface (mm)",
          False, ref=0.25)
    svg.text(60, 320, "a: defect-induced pose change (relative transformation to the defect-free control of the same seed)", size=11, fill=TEXT2)
    svg.text(350, 320, "b: 1 − peak after ICP / peak with the true alignment (eligible population E)", size=11, fill=TEXT2)
    svg.text(640, 320, "c: dashed line is the 0.25 mm tolerance; C0 is the sampling-only control", size=11, fill=TEXT2)
    legend(svg, 60, 346, [("trimmed ICP (selected)", BLUE), ("Eigen point-to-point (comparator)", ORANGE)])
    svg.save(path)


def figure_auto(rows, path):
    svg = Svg(900, 330, "Automatic registration and downstream inspection",
              "Attempts, acceptances and pose labels per condition, and localization error of accepted attempts")
    svg.text(16, 22, "Automatic registration (frozen configuration) into inspection, 5 seeds per condition", size=15, weight="bold")
    cats = [("TRUE_POSE", GREEN, "true pose"), ("SYMMETRY_EQUIVALENT", BLUE, "symmetry-equivalent"),
            ("INACCURATE", RED, "accepted, inaccurate"), ("REJECTED", GREY, "rejected")]
    conds = list(group(rows, "condition").keys())
    y = 56
    for (cond,), rs in group(rows, "condition").items():
        counts = defaultdict(int)
        for r in rs:
            counts["REJECTED" if r["accepted"] != "1" else r["pose_label"]] += 1
        svg.text(16, y + 16, cond, size=11, fill=TEXT2)
        x = 190
        for key, colour, label in cats:
            n = counts.get(key, 0)
            if n:
                w = 300.0 * n / len(rs)
                svg.rect(x, y, max(w - 2, 1), 22, colour, tip="%s %s: %d" % (cond, label, n), rx=3)
                svg.text(x + (w - 2) / 2, y + 16, str(n), size=11, fill="#ffffff" if key in ("TRUE_POSE", "SYMMETRY_EQUIVALENT", "INACCURATE") else TEXT, anchor="middle")
                x += w
        y += 30
    legend(svg, 190, y + 14, [(l, c) for _, c, l in cats])
    svg.text(190, y + 36, "bar length is proportional to the five attempts of the condition", size=11, fill=TEXT2)
    ax = Axes(svg, 620, 70, 250, 190, (0.5, 4.5), (0.0, 25.0))
    ax.frame([], [0, 5, 10, 15, 20, 25], "", "localization error (mm)", "%d")
    names = [c for c in conds if "pocket" in c and "noise" not in c]
    names = [c for c in conds if "pocket" in c]
    for i, c in enumerate(names[:4]):
        svg.text(ax.tx(i + 1), ax.y0 + ax.h + 14, c.replace("_pocket", "").replace("lprism", "L").replace("box", "B"),
                 size=10, fill=TEXT2, anchor="middle")
        for r in rows:
            if r["condition"] != c or r["accepted"] != "1":
                continue
            a, b = f(r["loc_err_mm"]), f(r["loc_err_sym_adjusted_mm"])
            if a is not None:
                svg.circle(ax.tx(i + 0.85), ax.ty(min(25.0, a)), 3.2, RED, tip="%s seed %s true frame %.3f (%s)" % (c, r["seed"], a, r["pose_label"]))
            if b is not None:
                svg.circle(ax.tx(i + 1.15), ax.ty(min(25.0, b)), 3.2, BLUE, tip="%s seed %s symmetry-adjusted %.3f" % (c, r["seed"], b))
    legend(svg, 620, 300, [("true CAD frame", RED), ("symmetry-adjusted (validation only)", BLUE)])
    svg.save(path)


def figure_runtime(timing, path):
    svg = Svg(900, 360, "Runtime of the metrology and inspection components",
              "Median component runtime against the number of scan points, noise-free scans")
    svg.text(16, 22, "Component runtime (existing unoptimized build, single thread; median of 3 passes)", size=15, weight="bold")
    sizes = sorted({int(r["scan_points"]) for r in timing})
    keys = [("unsigned_deviation_s", "unsigned deviation", BLUE), ("signed_deviation_s", "signed deviation", GREEN),
            ("tolerance_classification_s", "classification", ORANGE), ("coverage_s", "coverage", RED),
            ("defect_grouping_s", "defect grouping", "#8e6bd8"), ("report_model_s", "report model", "#555555"),
            ("run_inspection_overlapping_s", "orchestration (overlaps)", GREY)]
    ax = Axes(svg, 70, 60, 520, 250, (min(sizes), max(sizes)), (1e-4, 100.0), xlog=True, ylog=True)
    ax.frame(sizes, [1e-4, 1e-3, 1e-2, 1e-1, 1, 10, 100], "scan points N", "median time (s)", "%d", "%g")
    for key, label, colour in keys:
        for cond, dash in (("noise_free", None), ("noise0.125", "4 3")):
            pts = []
            for n in sizes:
                v = [float(r[key]) for r in timing if int(r["scan_points"]) == n and r["condition"] == cond and r["warmup"] == "0"]
                if v and median(v) > 0:
                    pts.append((n, median(v)))
            if len(pts) > 1:
                ax.polyline(pts, colour, dash=dash)
            for n, t in pts:
                svg.circle(ax.tx(n), ax.ty(t), 3, colour, tip="%s %s N=%d: %.4g s" % (label, cond, n, t))
    legend(svg, 610, 80, [])
    yy = 80
    for key, label, colour in keys:
        svg.rect(610, yy - 10, 12, 12, colour)
        svg.text(627, yy, label, fill=TEXT2)
        yy += 20
    svg.text(610, yy + 10, "solid: noise-free; dashed: noise σ = 0.125 mm", size=11, fill=TEXT2)
    svg.text(610, yy + 28, "the orchestration repeats the population,", size=11, fill=TEXT2)
    svg.text(610, yy + 44, "grouping, coverage and verdict work", size=11, fill=TEXT2)
    svg.save(path)


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    root = sys.argv[1]
    figdir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(root, "figures")
    align = read(os.path.join(root, "alignment", "alignment_runs.csv"))
    absorp = read(os.path.join(root, "absorption", "absorption_runs.csv"))
    auto = read(os.path.join(root, "auto", "auto_runs.csv"))
    timing, results, proc = load_runtime(root)
    for name, rows in (("alignment", align), ("absorption", absorp), ("auto", auto)):
        if len(rows) != EXPECTED[name]:
            print("incomplete result set %s: %d rows (expected %d)" % (name, len(rows), EXPECTED[name]))
            return 1
    if len(timing) != 32 or len(results) != 8:
        print("incomplete runtime set: %d timing rows (expected 32), %d result rows (expected 8)" %
              (len(timing), len(results)))
        return 1
    with open(os.path.join(root, "tables.md"), "w") as fh:
        fh.write("# Tables of the registration-induced metrology experiments\n\n")
        for text in (table_alignment(align), table_absorption(absorp), table_auto(auto),
                     table_runtime(timing, results, proc)):
            fh.write(text + "\n\n")
    os.makedirs(figdir, exist_ok=True)
    figure_alignment(align, os.path.join(figdir, "registration_metrology_alignment.svg"))
    figure_absorption(absorp, os.path.join(figdir, "registration_metrology_absorption.svg"))
    figure_auto(auto, os.path.join(figdir, "registration_metrology_automatic.svg"))
    figure_runtime(timing, os.path.join(figdir, "registration_metrology_runtime.svg"))
    print("wrote tables.md to", root, "and 4 figures to", figdir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
