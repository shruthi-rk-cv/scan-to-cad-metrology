#!/usr/bin/env python3
"""Aggregates and figures of the scan-quality experiments (docs/scan_quality_validation.md).

    python3 -I scripts/analyze_scan_quality_results.py <results root> [figure directory]

Reads <root>/runs.csv and <root>/experiment_config.json, writes <root>/cells.csv,
<root>/tables.md and five SVG figures (default <root>/figures). Standard library only; it
reuses the SVG primitives and the exact binomial interval of analyze_registration_results.py.
Pooled bias, MAE and RMSE use exact pooled sums and counts; per-run percentiles are only
aggregated as the mean over the runs of a cell and are labelled as such. Dispersion across the
five seeds of a cell is mean, standard deviation and range; there is no bootstrap. Proportions
carry exact (Clopper-Pearson) 95 % intervals. Undefined ratios are NA. The script enforces no
threshold (SPEC §16.3).
"""

import csv
import importlib.util
import json
import math
import os
import statistics
import sys
from collections import OrderedDict, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location(
    "analyze_registration_results", os.path.join(HERE, "analyze_registration_results.py"))
_reg = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_reg)
Svg, clopper_pearson, legend, stacked_bar = _reg.Svg, _reg.clopper_pearson, _reg.legend, _reg.stacked_bar
TEXT, TEXT2, GRID = _reg.TEXT, _reg.TEXT2, _reg.GRID
BLUE, GREEN, RED, GREY, ORANGE = "#257de0", "#00b894", "#ec4647", "#c8c8c8", "#f0a030"
VERDICTS = ["PASS", "FAIL", "INCONCLUSIVE", "INSUFFICIENT COVERAGE"]
VCOL = {"PASS": GREEN, "FAIL": RED, "INCONCLUSIVE": ORANGE, "INSUFFICIENT COVERAGE": GREY}
SERIES = ["e_alg_signed", "e_noise_signed", "e_total_signed", "e_alg_mag", "e_noise_mag", "e_total_mag",
          "e_total_signed_defect", "e_total_mag_defect", "e_inj_signed", "e_inj_mag"]
M_POPS = ["m1_inl", "m1_out", "m2_inl", "geo_inl"]
ROWS = ["pos", "neg", "bnd"]
COLS = ["out", "in", "unres"]


def f(v):
    return None if v in ("NA", "") else float(v)


def ratio(a, b):
    return None if b == 0 else a / b


def fmt(v, d=3):
    return "NA" if v is None else ("%.*f" % (d, v))


def sci(v):
    return "NA" if v is None else "%.2e" % v


def load(root):
    with open(os.path.join(root, "runs.csv"), newline="") as fh:
        rows = list(csv.DictReader(fh))
    cells = OrderedDict()
    for r in rows:
        cells.setdefault(r["cell"], []).append(r)
    with open(os.path.join(root, "experiment_config.json")) as fh:
        config = json.load(fh)
    return rows, cells, config


def msd(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return None, None, None, None
    return (statistics.mean(vals), statistics.stdev(vals) if len(vals) > 1 else 0.0, min(vals), max(vals))


def pooled_series(rs, name):
    n = sum(int(r[name + "_n"]) for r in rs)
    if n == 0:
        return {"n": 0, "bias": None, "mae": None, "rmse": None, "p95_mean": None, "max_abs": None}
    s = sum(float(r[name + "_sum"]) for r in rs)
    s2 = sum(float(r[name + "_sumsq"]) for r in rs)
    sa = sum(float(r[name + "_sumabs"]) for r in rs)
    p95 = [f(r[name + "_p95abs"]) for r in rs]
    p95 = [v for v in p95 if v is not None]
    mx = [f(r[name + "_maxabs"]) for r in rs]
    return {"n": n, "bias": s / n, "mae": sa / n, "rmse": math.sqrt(s2 / n),
            "p95_mean": statistics.mean(p95) if p95 else None,
            "max_abs": max(v for v in mx if v is not None)}


def pooled_conf(rs, pop):
    c = {(a, b): sum(int(r["%s_%s_%s" % (pop, a, b)]) for r in rs) for a in ROWS for b in COLS}
    c["u_ind"] = sum(int(r[pop + "_unres_indeterminate"]) for r in rs)
    c["u_qf"] = sum(int(r[pop + "_unres_query_failed"]) for r in rs)
    c["u_nf"] = sum(int(r[pop + "_unres_non_finite"]) for r in rs)
    c["total"] = sum(int(r[pop + "_total"]) for r in rs)
    tp, fn, up = c[("pos", "out")], c[("pos", "in")], c[("pos", "unres")]
    fp, tn, un = c[("neg", "out")], c[("neg", "in")], c[("neg", "unres")]
    c["precision"] = ratio(tp, tp + fp)
    c["recall"] = ratio(tp, tp + fn)
    c["recall_cons"] = ratio(tp, tp + fn + up)
    c["fpr"] = ratio(fp, fp + tn)
    c["unres_pos"] = ratio(up, tp + fn + up)
    c["unres_neg"] = ratio(un, fp + tn + un)
    c["tp"], c["fn"], c["up"], c["fp"], c["tn"], c["un"] = tp, fn, up, fp, tn, un
    c["bnd"] = sum(c[("bnd", b)] for b in COLS)
    c["identity_ok"] = (sum(c[(a, b)] for a in ROWS for b in COLS) == c["total"] and
                        c[("pos", "unres")] + c[("neg", "unres")] + c[("bnd", "unres")] ==
                        c["u_ind"] + c["u_qf"] + c["u_nf"])
    return c


def md_table(header, body):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    for r in body:
        out.append("| " + " | ".join(str(x) for x in r) + " |")
    return "\n".join(out)


def ci_str(k, n):
    if n == 0:
        return "NA"
    lo, hi = clopper_pearson(k, n)
    return "%d/%d [%.2f, %.2f]" % (k, n, lo, hi)


# ---------------------------------------------------------------- aggregation

def aggregate(cells):
    agg = OrderedDict()
    for cid, rs in cells.items():
        r0 = rs[0]
        a = {"cell": cid, "group": r0["group"], "runs": len(rs), "profile": r0["profile"],
             "amp": float(r0["amplitude_mm"]), "R": float(r0["support_radius_mm"]),
             "N": int(r0["n_samples"]), "sigma": float(r0["noise_sigma_mm"]),
             "fout": float(r0["outlier_fraction_requested"]), "lam": f(r0["lambda_expected"])}
        a["series"] = {s: pooled_series(rs, s) for s in SERIES}
        a["conf"] = {p: pooled_conf(rs, p) for p in M_POPS}
        a["verdicts"] = {v: sum(1 for r in rs if r["verdict"] == v) for v in VERDICTS}
        a["s_sample"] = sum(r["s_sample"] == "1" for r in rs)
        a["s_surface"] = sum(r["s_surface"] == "1" for r in rs)
        a["vs_sample"] = {s: {v: sum(1 for r in rs if (r["s_sample"] == "1") == s and r["verdict"] == v)
                              for v in VERDICTS} for s in (True, False)}
        a["vs_surface"] = {s: {v: sum(1 for r in rs if (r["s_surface"] == "1") == s and r["verdict"] == v)
                               for v in VERDICTS} for s in (True, False)}
        a["loc_runs"] = sum(int(r["regions_localizing"]) > 0 for r in rs)
        a["viol_runs"] = sum(int(r["regions_violation_detecting"]) > 0 for r in rs)
        a["viol_runs_ssample"] = sum(int(r["regions_violation_detecting"]) > 0 for r in rs if r["s_sample"] == "1")
        a["loc_runs_ssample"] = sum(int(r["regions_localizing"]) > 0 for r in rs if r["s_sample"] == "1")
        a["fail_runs_ssample"] = sum(r["verdict"] == "FAIL" for r in rs if r["s_sample"] == "1")
        a["regions"] = {k: sum(int(r["regions_" + k]) for r in rs)
                        for k in ("localizing", "violation_detecting", "noise_induced", "spurious")}
        a["regions_total"] = sum(int(r["regions"]) for r in rs)
        a["centroid"] = msd([f(r["largest_localizing_centroid_error_mm"]) for r in rs])
        a["size_diff"] = msd([f(r["violation_region_size_minus_exceedance"]) for r in rs])
        a["cov"] = msd([f(r["coverage_fraction"]) for r in rs])
        a["nominal"] = msd([f(r["nominal_facing_area_fraction"]) for r in rs])
        a["obs_pos"] = msd([float(r["obs_positive_inliers"]) for r in rs])
        a["def_pos"] = msd([float(r["def_positive_inliers"]) for r in rs])
        a["isolated"] = msd([float(r["isolated_points"]) for r in rs])
        a["undersup"] = msd([float(r["undersupported_points"]) for r in rs])
        a["peak"] = {k: msd([f(r[k]) for r in rs]) for k in
                     ("peak_eff_sampling", "peak_eff_noise", "peak_eff_numeric", "region_peak_eff_numeric")}
        a["out"] = {k: sum(int(r[k]) for r in rs) for k in
                    ("outliers", "outlier_flagged", "outlier_isolated", "outlier_undersupported",
                     "region_outlier_points")}
        a["sign_in"] = {k: sum(int(r["inl_sign_" + k]) for r in rs) for k in
                        ("query_failed", "non_finite", "not_attempted", "ambiguous", "det_zero",
                         "det_nonzero", "unexpected", "total")}
        a["inliers"] = sum(int(r["inliers"]) for r in rs)
        a["disc"] = sum(int(r["n_disc_magnitude"]) + int(r["n_disc_signed"]) + int(r["n_disc_m1"]) +
                        int(r["n_disc_unresolved"]) for r in rs)
        a["acct_ok"] = all(r["acct_ok"] == "1" for r in rs)
        agg[cid] = a
    return agg


def write_cells_csv(agg, path):
    cols = ["cell", "group", "runs", "profile", "amplitude_mm", "support_radius_mm", "n_samples",
            "noise_sigma_mm", "outlier_fraction", "lambda_expected", "verdict_pass", "verdict_fail",
            "verdict_inconclusive", "verdict_insufficient_coverage", "s_sample_runs", "s_surface_runs",
            "localizing_region_runs", "violation_region_runs", "mean_coverage", "m2_tp", "m2_fp", "m2_tn",
            "m2_fn", "m2_unresolved", "m2_boundary", "m2_precision_resolved", "m2_recall_resolved",
            "m2_recall_conservative", "m2_fpr_resolved", "total_signed_bias", "total_signed_rmse",
            "total_mag_bias", "alg_mag_max_abs", "accounting_ok"]
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for a in agg.values():
            m2 = a["conf"]["m2_inl"]
            w.writerow([a["cell"], a["group"], a["runs"], a["profile"], a["amp"], a["R"], a["N"], a["sigma"],
                        a["fout"], a["lam"] if a["lam"] is not None else "NA",
                        a["verdicts"]["PASS"], a["verdicts"]["FAIL"], a["verdicts"]["INCONCLUSIVE"],
                        a["verdicts"]["INSUFFICIENT COVERAGE"], a["s_sample"], a["s_surface"],
                        a["loc_runs"], a["viol_runs"], fmt(a["cov"][0], 4), m2["tp"], m2["fp"], m2["tn"],
                        m2["fn"], m2["up"] + m2["un"] + m2[("bnd", "unres")], m2["bnd"],
                        fmt(m2["precision"], 4), fmt(m2["recall"], 4), fmt(m2["recall_cons"], 4),
                        fmt(m2["fpr"], 6), sci(a["series"]["e_total_signed"]["bias"]),
                        sci(a["series"]["e_total_signed"]["rmse"]), sci(a["series"]["e_total_mag"]["bias"]),
                        sci(a["series"]["e_alg_mag"]["max_abs"]), int(a["acct_ok"])])


# ---------------------------------------------------------------- tables

def vcounts(a):
    return " / ".join(str(a["verdicts"][v]) for v in VERDICTS)


def build_tables(agg, rows):
    out = []
    p = out.append
    G = defaultdict(list)
    for a in agg.values():
        G[a["group"]].append(a)
    n_pts = sum(int(r["scan_points"]) for r in rows)
    p("### Population totals\n")
    p("%d runs in %d cells; %d scanned points (%d inliers, %d outliers); accounting identities held in %d of %d runs; "
      "verdict counts PASS / FAIL / INCONCLUSIVE / INSUFFICIENT COVERAGE = %s.\n" %
      (len(rows), len(agg), n_pts, sum(int(r["inliers"]) for r in rows), sum(int(r["outliers"]) for r in rows),
       sum(r["acct_ok"] == "1" for r in rows), len(rows),
       " / ".join(str(sum(1 for r in rows if r["verdict"] == v)) for v in VERDICTS)))

    # T1 accuracy.
    p("### T1. Measurement error (groups A and Z; populations as defined in section 1.4)\n")
    p("Pooled over the five seeds; `n` is the pooled population (signed: determined sign; magnitude: valid "
      "measurement). `p95` is the mean over runs of the per-run 95th percentile of the absolute error. "
      "Error relative to the underlying noiseless surface (total), numerical algorithm error and noise-induced component.\n")
    body = []
    for a in G["A"] + [x for x in G["Z"] if x["N"] == 20000]:
        for lab, key in (("signed total", "e_total_signed"), ("signed algorithm", "e_alg_signed"),
                         ("signed noise", "e_noise_signed"), ("magnitude total", "e_total_mag"),
                         ("magnitude algorithm", "e_alg_mag"), ("magnitude noise", "e_noise_mag")):
            s = a["series"][key]
            body.append([a["cell"], lab, s["n"], sci(s["bias"]), sci(s["mae"]), sci(s["rmse"]),
                         sci(s["p95_mean"]), sci(s["max_abs"])])
    p(md_table(["cell", "error", "n", "bias (mm)", "MAE (mm)", "RMSE (mm)", "p95 (mean of runs)", "max abs (mm)"], body))
    p("\nDefect-support inliers (geometric membership) and error relative to the injected displacement "
      "(geometrically justified samples), group A:\n")
    body = []
    for a in G["A"]:
        for lab, key in (("signed, defect support", "e_total_signed_defect"), ("magnitude, defect support", "e_total_mag_defect"),
                         ("signed vs injected", "e_inj_signed"), ("magnitude vs injected", "e_inj_mag")):
            s = a["series"][key]
            body.append([a["cell"], lab, s["n"], sci(s["bias"]), sci(s["rmse"]), sci(s["max_abs"])])
    p(md_table(["cell", "population", "n", "bias (mm)", "RMSE (mm)", "max abs (mm)"], body))
    p("\nPeak decomposition over the geometric-defect inliers (mean [range] over seeds, mm). Sampling = continuum amplitude − "
      "noiseless sampled peak; noise = noisy observed peak − noiseless sampled peak; numerical = estimated peak − noisy "
      "observed peak; region = accepted-region peak − observed peak over the same members.\n")
    body = []
    for a in G["A"] + G["O"] + [x for x in G["E"] if x["R"] == 5.0]:
        if a["profile"] == "none":
            continue
        pk = a["peak"]

        def m(k):
            v = pk[k]
            return "NA" if v[0] is None else "%.3g [%.3g, %.3g]" % (v[0], v[2], v[3])
        body.append([a["cell"], m("peak_eff_sampling"), m("peak_eff_noise"), m("peak_eff_numeric"),
                     m("region_peak_eff_numeric")])
    p(md_table(["cell", "sampling", "noise", "numerical", "region numerical"], body))
    p("\nSign states of the inlier populations (pooled): determined zero / determined non-zero / ambiguous / "
      "not attempted / query failed / non-finite / unexpected = total.\n")
    body = []
    for a in agg.values():
        s = a["sign_in"]
        body.append([a["cell"], "%d / %d / %d / %d / %d / %d / %d = %d" % (
            s["det_zero"], s["det_nonzero"], s["ambiguous"], s["not_attempted"], s["query_failed"],
            s["non_finite"], s["unexpected"], s["total"])])
    p("<details><summary>All cells</summary>\n")
    p(md_table(["cell", "sign states"], body))
    p("\n</details>\n")

    # T2 detection.
    p("### T2. Defect detection (groups E, P, N)\n")
    p("`λ` is the predicted number of noiseless samples exceeding the band. Counts are runs out of 5 (restricted to runs whose "
      "noiseless sampled part exceeds the tolerance, S_sample, for the rates); intervals are exact 95 %. "
      "Violation-detecting: an accepted region with at least 50 % noiseless exceedance members; localizing: at least 50 % geometric "
      "membership. Mean centroid error is a descriptive localization metric.\n")
    body = []
    for g in ("E", "P", "N"):
        for a in G[g]:
            ns = a["s_sample"]
            body.append([a["cell"], fmt(a["lam"], 1), "%d/5" % ns, "%d/5" % a["loc_runs"],
                         ci_str(a["viol_runs_ssample"], ns), ci_str(a["fail_runs_ssample"], ns),
                         a["verdicts"]["PASS"], a["verdicts"]["INCONCLUSIVE"],
                         a["verdicts"]["INSUFFICIENT COVERAGE"], fmt(a["def_pos"][0], 1),
                         fmt(a["centroid"][0], 2), fmt(a["cov"][0], 3)])
    p(md_table(["cell", "λ", "S_sample runs", "localizing runs", "violation region (S_sample runs)",
                "verdict FAIL (S_sample runs)", "PASS", "INCONCLUSIVE", "INSUFF. COV.", "mean exceedance pts",
                "centroid err (mm)", "coverage"], body))

    # Region classes.
    p("\nRegion classes summed over the five seeds of each cell (all accepted regions):\n")
    body = []
    for a in agg.values():
        if a["regions_total"] == 0:
            continue
        r = a["regions"]
        body.append([a["cell"], a["regions_total"], r["localizing"], r["violation_detecting"],
                     r["noise_induced"], r["spurious"]])
    p(md_table(["cell", "accepted regions", "localizing", "violation-detecting", "noise-induced", "spurious"], body))

    # T3 classification.
    p("\n### T3. Point-level classification (inliers; M1 reference = noisy observation, M2 reference = underlying surface)\n")
    p("Pooled counts over five seeds. Resolved-only precision, recall and FPR are conditional on a resolved classification and "
      "exclude boundary points; conservative recall counts unresolved positives as missed; unresolved = indeterminate + "
      "query-failed + non-finite. NA: undefined (zero denominator).\n")
    body = []
    for a in agg.values():
        for pop in ("m1_inl", "m2_inl"):
            c = a["conf"][pop]
            if pop == "m1_inl" and a["group"] not in ("N", "A", "Z"):
                continue
            if pop == "m2_inl" and not (a["sigma"] > 0 or a["group"] in ("E", "N")):
                continue
            body.append([a["cell"], pop[:2].upper(), c["total"], c["tp"], c["fp"], c["tn"], c["fn"],
                         c["up"] + c["un"] + c[("bnd", "unres")], c["bnd"], fmt(c["precision"]), fmt(c["recall"]),
                         fmt(c["recall_cons"]), fmt(c["fpr"], 5), "ok" if c["identity_ok"] else "VIOLATED"])
    p("<details><summary>All cells</summary>\n")
    p(md_table(["cell", "ref", "n", "TP", "FP", "TN", "FN", "unresolved", "boundary", "precision", "recall (resolved)",
                "recall (cons.)", "FPR", "identity"], body))
    p("\n</details>\n")

    # T4 verdict cross-tab.
    p("\n### T4. Part-level verdicts against the two reference definitions\n")
    for ref, key, name in (("S_sample", "vs_sample", "noiseless sampled part exceeds the tolerance"),
                           ("S_surface", "vs_surface", "continuum peak amplitude exceeds the tolerance")):
        p("**%s** (%s). Columns: PASS / FAIL / INCONCLUSIVE / INSUFFICIENT COVERAGE.\n" % (ref, name))
        tot = {s: {v: 0 for v in VERDICTS} for s in (True, False)}
        for a in agg.values():
            for s in (True, False):
                for v in VERDICTS:
                    tot[s][v] += a[key][s][v]
        body = []
        for s, lab in ((True, "reference non-compliant"), (False, "reference compliant")):
            n = sum(tot[s].values())
            body.append([lab, n] + [tot[s][v] for v in VERDICTS])
        p(md_table(["reference", "runs", "PASS", "FAIL", "INCONCLUSIVE", "INSUFF. COV."], body))
        pn = sum(tot[True].values())
        pc = sum(tot[False].values())
        p("\nMissed detections (PASS, non-compliant): %s. False alarms (FAIL, compliant): %s. "
          "INCONCLUSIVE and INSUFFICIENT COVERAGE are not counted as either.\n" %
          (ci_str(tot[True]["PASS"], pn), ci_str(tot[False]["FAIL"], pc)))
    p("Per cell (PASS / FAIL / INCONCLUSIVE / INSUFFICIENT COVERAGE; runs with S_sample, S_surface):\n")
    body = [[a["cell"], vcounts(a), a["s_sample"], a["s_surface"]] for a in agg.values()]
    p("<details><summary>All cells</summary>\n")
    p(md_table(["cell", "verdicts", "S_sample runs", "S_surface runs"], body))
    p("\n</details>\n")

    # T5 noise null, outliers.
    p("\n### T5. Defect-free noise null (group Z) and outlier sensitivity (group O)\n")
    body = []
    for a in G["Z"]:
        body.append([a["cell"], fmt(a["obs_pos"][0], 1), fmt(a["isolated"][0], 1), fmt(a["undersup"][0], 1),
                     a["regions_total"], vcounts(a), fmt(a["cov"][0], 3)])
    p(md_table(["cell", "mean observed exceedances / run", "isolated pts", "undersupported pts",
                "accepted regions (5 runs)", "PASS / FAIL / INCONCL. / INSUFF.", "coverage"], body))
    p("\nOutliers (group O; outlier accounting pooled over five seeds):\n")
    body = []
    for a in G["O"] + [x for x in G["A"] if x["fout"] > 0]:
        o = a["out"]
        body.append([a["cell"], o["outliers"], o["outlier_flagged"], o["outlier_isolated"],
                     o["outlier_undersupported"], o["region_outlier_points"], a["regions_total"],
                     a["regions"]["spurious"], vcounts(a), fmt(a["cov"][0], 4)])
    p(md_table(["cell", "outliers", "flagged out of tolerance", "isolated", "undersupported", "in regions",
                "accepted regions", "spurious regions", "PASS / FAIL / INCONCL. / INSUFF.", "coverage"], body))

    # T6 coverage.
    p("\n### T6. Coverage versus sampling density and partial observation (groups C1, C2; P at N = 5000 for reference)\n")
    body = []
    for a in G["C1"]:
        lam = a["N"] * math.pi / 3300.0
        pois = 1 - math.exp(-lam) * (1 + lam + lam * lam / 2)
        body.append([a["cell"], "%.2f" % lam, fmt(pois, 3), "%.4f [%.4f, %.4f]" % (a["cov"][0], a["cov"][2], a["cov"][3]),
                     vcounts(a)])
    p(md_table(["cell", "mean support points", "Poisson P(≥3) (prediction)", "estimated coverage mean [range]",
                "PASS / FAIL / INCONCL. / INSUFF."], body))
    p("")
    body = []
    for a in G["C2"]:
        nom = a["nominal"][0]
        body.append([a["cell"], fmt(nom, 4), "%.4f [%.4f, %.4f]" % (a["cov"][0], a["cov"][2], a["cov"][3]),
                     fmt(a["cov"][0] - nom, 4), vcounts(a), "%d/5" % a["loc_runs"]])
    p(md_table(["cell", "nominal facing-area fraction", "estimated coverage mean [range]", "estimated − nominal",
                "PASS / FAIL / INCONCL. / INSUFF.", "localizing region runs"], body))
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------- figures

class Axes:
    def __init__(self, svg, x0, y0, w, h, xr, yr, xlog=False, ylog=False):
        self.svg, self.x0, self.y0, self.w, self.h = svg, x0, y0, w, h
        self.xr, self.yr, self.xlog, self.ylog = xr, yr, xlog, ylog

    def tx(self, v):
        lo, hi = self.xr
        if self.xlog:
            v, lo, hi = math.log10(v), math.log10(lo), math.log10(hi)
        return self.x0 + self.w * (v - lo) / (hi - lo)

    def ty(self, v):
        lo, hi = self.yr
        if self.ylog:
            v, lo, hi = math.log10(v), math.log10(lo), math.log10(hi)
        return self.y0 + self.h - self.h * (v - lo) / (hi - lo)

    def frame(self, xticks, yticks, xlabel, ylabel, xfmt="%g", yfmt="%g"):
        s = self.svg
        for t in yticks:
            s.line(self.x0, self.ty(t), self.x0 + self.w, self.ty(t))
            s.text(self.x0 - 6, self.ty(t) + 4, yfmt % t, size=11, fill=TEXT2, anchor="end")
        for t in xticks:
            s.line(self.tx(t), self.y0, self.tx(t), self.y0 + self.h)
            s.text(self.tx(t), self.y0 + self.h + 14, xfmt % t, size=11, fill=TEXT2, anchor="middle")
        s.line(self.x0, self.y0 + self.h, self.x0 + self.w, self.y0 + self.h, stroke=TEXT2)
        s.line(self.x0, self.y0, self.x0, self.y0 + self.h, stroke=TEXT2)
        s.text(self.x0 + self.w / 2, self.y0 + self.h + 32, xlabel, size=11, fill=TEXT2, anchor="middle")
        s.text(self.x0 - 40, self.y0 - 8, ylabel, size=11, fill=TEXT2)

    def polyline(self, pts, color, dash=None, width=1.6):
        d = ' stroke-dasharray="%s"' % dash if dash else ""
        self.svg.parts.append('<polyline points="%s" fill="none" stroke="%s" stroke-width="%s"%s/>' %
                              (" ".join("%.1f,%.1f" % (self.tx(x), self.ty(y)) for x, y in pts), color, width, d))


def figure_accuracy(agg, path):
    svg = Svg(900, 330, "Measurement error versus noise and the algorithm error against the numerical bound",
              "Signed total error RMSE and bias versus sigma, unsigned magnitude bias in the defect-free null, algorithm error")
    svg.text(16, 22, "Measurement error under noise (supplied true alignment)", size=15, weight="bold")
    # Panel a: signed total RMSE / bias vs sigma (groups A, Z at N=20000).
    ax = Axes(svg, 60, 60, 230, 200, (0.0, 0.14), (-0.02, 0.14))
    ax.frame([0.0, 0.05, 0.1], [0.0, 0.05, 0.1], "noise σ (mm)", "error (mm)", "%.2f", "%.2f")
    ax.polyline([(0, 0), (0.14, 0.14)], GREY, dash="4 3")
    series = defaultdict(list)
    for a in agg.values():
        if (a["group"] == "A" and a["fout"] == 0) or (a["group"] == "Z" and a["N"] == 20000):
            k = "defect-free (Z)" if a["group"] == "Z" else ("bump (A)" if a["profile"] == "gaussian" else "pocket (A)")
            s = a["series"]["e_total_signed"]
            series[k].append((a["sigma"], s["rmse"], s["bias"], a["cell"]))
    cols = {"defect-free (Z)": BLUE, "bump (A)": GREEN, "pocket (A)": ORANGE}
    for k, pts in series.items():
        for sg, rm, bi, cid in pts:
            svg.circle(ax.tx(sg), ax.ty(rm), 4, cols[k], tip="%s RMSE %.4f" % (cid, rm))
            svg.diamond(ax.tx(sg), ax.ty(bi), 4, cols[k], tip="%s bias %.4f" % (cid, bi))
    svg.text(60, 292, "circle: RMSE, diamond: bias, dashed: y = σ", size=11, fill=TEXT2)
    legend(svg, 60, 312, [(k, c) for k, c in cols.items()])
    # Panel b: unsigned magnitude bias, defect-free null.
    ax = Axes(svg, 360, 60, 230, 200, (0.0, 0.14), (0.0, 0.12))
    ax.frame([0.0, 0.05, 0.1], [0.0, 0.04, 0.08, 0.12], "noise σ (mm)", "magnitude bias (mm)", "%.2f", "%.2f")
    ax.polyline([(0, 0), (0.14, 0.14 * math.sqrt(2 / math.pi))], GREY, dash="4 3")
    for a in agg.values():
        if a["group"] == "Z" and a["N"] == 20000:
            b = a["series"]["e_total_mag"]["bias"]
            svg.circle(ax.tx(a["sigma"]), ax.ty(b), 4, BLUE, tip="%s %.4f" % (a["cell"], b))
    svg.text(360, 292, "dashed: σ·sqrt(2/π) (folded normal)", size=11, fill=TEXT2)
    svg.text(360, 306, "defect-free inliers (group Z, N = 20000)", size=11, fill=TEXT2)
    # Panel c: algorithm error vs B (log).
    ax = Axes(svg, 660, 60, 210, 200, (0.5, 7.5), (1e-16, 1e-6), ylog=True)
    ax.frame([], [1e-15, 1e-12, 1e-9], "", "max |algorithm error| (mm)", "%g", "%.0e")
    groups = ["A", "N", "Z", "O"]
    for i, g in enumerate(groups):
        x = 1 + 1.6 * i
        svg.text(ax.tx(x), ax.y0 + ax.h + 14, g, size=11, fill=TEXT2, anchor="middle")
        for a in agg.values():
            if a["group"] != g:
                continue
            v = a["series"]["e_alg_mag"]["max_abs"]
            if v is None:
                continue
            v = max(v, 1.5e-16)
            svg.circle(ax.tx(x), ax.ty(v), 3.2, RED if v > 8.8e-13 else BLUE, tip="%s %.2e" % (a["cell"], v))
    svg.line(ax.x0, ax.ty(8.9e-13), ax.x0 + ax.w, ax.ty(8.9e-13), stroke=TEXT2, dash="4 3")
    svg.text(ax.x0 + ax.w, ax.ty(8.9e-13) - 4, "B ≈ 9e-13 mm", size=11, fill=TEXT2, anchor="end")
    svg.text(660, 292, "points at the floor are exact zero; red: cells above B", size=11, fill=TEXT2)
    svg.save(path)


def figure_detection(agg, path):
    svg = Svg(780, 400, "Detection of the underlying tolerance violation against the expected exceedance count",
              "Region detection rate and FAIL verdict rate versus lambda for groups E, P and noiseless N cells")
    svg.text(16, 22, "Detection versus expected exceedance count λ (noiseless cells with a non-compliant sampled part)",
             size=14, weight="bold")
    ax = Axes(svg, 70, 60, 640, 270, (1.5, 400), (-0.05, 1.05), xlog=True)
    ax.frame([2, 5, 10, 25, 50, 100, 250], [0, 0.5, 1], "expected exceedance count λ (log scale)",
             "fraction of runs", "%g", "%.1f")
    svg.line(ax.tx(25), ax.y0, ax.tx(25), ax.y0 + ax.h, stroke=TEXT2, dash="4 3")
    svg.text(ax.tx(25) + 4, ax.y0 + 12, "configured minimum support = 25 points", size=11, fill=TEXT2)
    mk = {"E": BLUE, "P": GREEN, "N": ORANGE}
    for a in agg.values():
        if a["group"] not in mk or a["lam"] is None or a["lam"] <= 0 or a["sigma"] > 0:
            continue
        n = a["s_sample"]
        if n == 0:
            continue
        jitter = {"E": -0.025, "P": 0.0, "N": 0.025}[a["group"]]
        x = ax.tx(a["lam"] * (1 + jitter))
        k = a["viol_runs_ssample"]
        lo, hi = clopper_pearson(k, n)
        svg.line(x, ax.ty(lo), x, ax.ty(hi), stroke=mk[a["group"]], width=1.2)
        svg.circle(x, ax.ty(k / n), 4.5, mk[a["group"]], tip="%s: violation region %d/%d" % (a["cell"], k, n))
        kf = a["fail_runs_ssample"]
        svg.circle(x + 7, ax.ty(kf / n), 4, mk[a["group"]], hollow=True,
                   tip="%s: verdict FAIL %d/%d (S_sample runs)" % (a["cell"], kf, n))
    legend(svg, 70, 360, [("E: Gaussian, extent × amplitude", BLUE), ("P: pocket, extent × density", GREEN),
                          ("N: pocket, noiseless amplitude cells", ORANGE)])
    svg.text(70, 382, "filled: accepted violation-detecting region (with exact 95 % interval); hollow: verdict FAIL; "
                      "runs with S_sample only, n ≤ 5 per cell", size=11, fill=TEXT2)
    svg.save(path)


def figure_verdicts(agg, path):
    cells = [a for a in agg.values() if a["group"] in ("N", "O")]
    rh, top, left, barw = 22, 70, 260, 300
    svg = Svg(840, top + rh * len(cells) + 70, "Verdict composition for groups N and O",
              "Stacked verdict counts per cell, annotated with the number of runs whose noiseless sampled part exceeds the tolerance")
    svg.text(16, 24, "Part-level verdicts, groups N (amplitude × noise) and O (outliers)", size=15, weight="bold")
    legend(svg, 16, 50, [(v, VCOL[v]) for v in VERDICTS])
    for i, a in enumerate(cells):
        y = top + i * rh
        svg.text(left - 8, y + 15, a["cell"], size=11, anchor="end")
        stacked_bar(svg, left, y, barw, rh - 4, [(a["verdicts"][v], VCOL[v], v) for v in VERDICTS], a["runs"], a["cell"])
        svg.text(left + barw + 10, y + 15, "S_sample %d/5, S_surface %d/5" % (a["s_sample"], a["s_surface"]),
                 size=11, fill=TEXT2)
    svg.text(16, top + rh * len(cells) + 28, "S_sample: noiseless sampled part exceeds the tolerance; S_surface: continuum "
             "amplitude exceeds the tolerance. Five runs per cell.", size=11, fill=TEXT2)
    svg.save(path)


def figure_classification(agg, path):
    svg = Svg(900, 360, "Noise-induced point misclassification and the false exceedance null",
              "Group Z false exceedance counts against sigma with the prediction; group N M2 false positives and false negatives")
    svg.text(16, 22, "Point-level classification under noise", size=15, weight="bold")
    ax = Axes(svg, 70, 60, 330, 220, (0.04, 0.13), (0.005, 5000), ylog=True)
    ax.frame([0.05, 0.075, 0.1, 0.125], [0.01, 1, 100, 1000], "noise σ (mm)",
             "observed exceedances per run (defect-free)", "%.3f", "%g")
    for n, col in ((20000, BLUE), (80000, GREEN)):
        pts = [(s / 1000.0, n * math.erfc(0.25 / (s / 1000.0) / math.sqrt(2)))
               for s in range(40, 131, 2)]
        ax.polyline([q for q in pts if 0.005 <= q[1] <= 5000], col, dash="4 3")
        for a in agg.values():
            if a["group"] == "Z" and a["N"] == n:
                svg.circle(ax.tx(a["sigma"]), ax.ty(max(a["obs_pos"][0], 0.006)), 4.5, col,
                           tip="%s mean %.2f" % (a["cell"], a["obs_pos"][0]))
    legend(svg, 70, 314, [("N = 20000", BLUE), ("N = 80000", GREEN)])
    svg.text(70, 336, "dashed: n · P(|noise| > 0.25 mm) prediction; points: mean over 5 seeds (floor 0.006 = none observed)",
             size=11, fill=TEXT2)
    # Right panel: group N M2 false positives / false negatives per run vs sigma.
    ax2 = Axes(svg, 500, 60, 360, 220, (0.0, 0.11), (0.0, 320))
    ax2.frame([0.0, 0.05, 0.1], [0, 100, 200, 300], "noise σ (mm)", "M2 errors per run (group N, pooled / 5)", "%.2f", "%g")
    cols = {-0.125: GREY, -0.225: ORANGE, -0.275: BLUE, -0.5: GREEN}
    for a in agg.values():
        if a["group"] != "N":
            continue
        c = a["conf"]["m2_inl"]
        col = cols[a["amp"]]
        svg.circle(ax2.tx(a["sigma"]), ax2.ty(c["fp"] / a["runs"]), 4.5, col,
                   tip="%s false positives per run %.1f" % (a["cell"], c["fp"] / a["runs"]))
        svg.diamond(ax2.tx(a["sigma"]), ax2.ty(c["fn"] / a["runs"]), 5, col,
                    tip="%s false negatives per run %.1f" % (a["cell"], c["fn"] / a["runs"]))
    legend(svg, 500, 314, [("A = %g" % k, v) for k, v in cols.items()])
    svg.text(500, 336, "circle: false positive (compliant underlying point flagged); diamond: false negative", size=11, fill=TEXT2)
    svg.save(path)


def figure_coverage(agg, path):
    svg = Svg(860, 340, "Estimated coverage against sampling density and partial observation",
              "Support coverage versus number of samples with the Poisson prediction; nominal facing fraction versus estimated coverage")
    svg.text(16, 22, "Estimated correspondence-support coverage (not physical visibility)", size=15, weight="bold")
    ax = Axes(svg, 70, 60, 360, 220, (700, 25000), (0, 1.05), xlog=True)
    ax.frame([1000, 2500, 5000, 10000, 20000], [0, 0.5, 0.95, 1], "samples N, full visibility (log scale)",
             "estimated coverage", "%g", "%.2f")
    pts = []
    for n in range(800, 22001, 400):
        lam = n * math.pi / 3300.0
        pts.append((n, 1 - math.exp(-lam) * (1 + lam + lam * lam / 2)))
    ax.polyline(pts, GREY, dash="4 3")
    svg.line(ax.x0, ax.ty(0.95), ax.x0 + ax.w, ax.ty(0.95), stroke=TEXT2, dash="2 3")
    svg.text(ax.x0 + ax.w, ax.ty(0.95) - 4, "configured minimum 0.95", size=11, fill=TEXT2, anchor="end")
    for a in agg.values():
        if a["group"] == "C1":
            m, sd, lo, hi = a["cov"]
            x = ax.tx(a["N"])
            svg.line(x, ax.ty(lo), x, ax.ty(hi), stroke=BLUE, width=1.4)
            svg.circle(x, ax.ty(m), 4.5, BLUE, tip="%s mean %.3f" % (a["cell"], m))
        if a["group"] == "P" and a["R"] == 2.5:
            m = a["cov"][0]
            svg.circle(ax.tx(a["N"]), ax.ty(m), 4, GREEN, hollow=True, tip="%s mean %.3f" % (a["cell"], m))
    legend(svg, 70, 318, [("C1 mean and range", BLUE), ("P (R 2.5) mean", GREEN)])
    svg.text(70, 336, "dashed: Poisson P(≥3 support points) prediction", size=11, fill=TEXT2)
    # Right: nominal vs estimated.
    ax2 = Axes(svg, 530, 60, 290, 220, (0.25, 0.55), (0.25, 0.55))
    ax2.frame([0.3, 0.4, 0.5], [0.3, 0.4, 0.5], "nominal facing-area fraction (simulator)", "estimated coverage", "%.1f", "%.1f")
    ax2.polyline([(0.25, 0.25), (0.55, 0.55)], GREY, dash="4 3")
    for a in agg.values():
        if a["group"] == "C2":
            x = ax2.tx(a["nominal"][0])
            svg.line(x, ax2.ty(a["cov"][2]), x, ax2.ty(a["cov"][3]), stroke=BLUE, width=1.4)
            svg.circle(x, ax2.ty(a["cov"][0]), 4.5, BLUE, tip="%s est %.3f nominal %.3f" % (a["cell"], a["cov"][0], a["nominal"][0]))
    svg.text(530, 318, "C2 views; dashed: y = x (convex box, ideal directional view)", size=11, fill=TEXT2)
    svg.save(path)


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    root = sys.argv[1]
    figdir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(root, "figures")
    rows, cells, config = load(root)
    expected = config["full_run_count"]
    if len(rows) != expected or len(cells) != config["cell_count"]:
        print("incomplete result set: %d runs in %d cells (expected %d in %d)" %
              (len(rows), len(cells), expected, config["cell_count"]))
        return 1
    agg = aggregate(cells)
    write_cells_csv(agg, os.path.join(root, "cells.csv"))
    with open(os.path.join(root, "tables.md"), "w") as fh:
        fh.write(build_tables(agg, rows))
    os.makedirs(figdir, exist_ok=True)
    figure_accuracy(agg, os.path.join(figdir, "scan_quality_measurement_error.svg"))
    figure_detection(agg, os.path.join(figdir, "scan_quality_detection.svg"))
    figure_verdicts(agg, os.path.join(figdir, "scan_quality_verdicts.svg"))
    figure_classification(agg, os.path.join(figdir, "scan_quality_classification.svg"))
    figure_coverage(agg, os.path.join(figdir, "scan_quality_coverage.svg"))
    print("wrote cells.csv, tables.md and 5 figures to", root, figdir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
