#!/usr/bin/env python3
"""Cross-artifact consistency check of a published inspection artifact set.

    python3 -I scripts/check_inspection_artifacts.py <artifact_dir> [result.json name]

Uses the Python standard library only. The JSON is parsed strictly (NaN,
Infinity and duplicate keys are rejected); the CSV and the HTML are parsed
and compared with the JSON values (SPEC §11.4, §17, §18). Optional tooling
under scripts/: the C++ build never depends on it. Exit code 0 when every
check passes, 1 otherwise (each failed check is printed).
"""
import csv
import html.parser
import json
import os
import re
import sys

errors = []


def check(cond, message):
    if not cond:
        errors.append(message)


def reject_constant(name):
    raise ValueError("non-finite JSON constant " + name)


def no_duplicates(pairs):
    keys = [k for k, _ in pairs]
    if len(keys) != len(set(keys)):
        raise ValueError("duplicate JSON keys: " + str(keys))
    return dict(pairs)


class IdCollector(html.parser.HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids = {}
        self.tags = []
        self.hrefs = {}
        self._current = None

    def handle_starttag(self, tag, attrs):
        self.tags.append(tag)
        a = dict(attrs)
        self._current = a.get("id")
        if self._current is not None:
            self.ids[self._current] = ""
        if tag == "a" and "id" in a:
            self.hrefs[a["id"]] = a.get("href")

    def handle_endtag(self, tag):
        self._current = None

    def handle_data(self, data):
        if self._current is not None:
            self.ids[self._current] += data


def main():
    directory = sys.argv[1]
    json_name = sys.argv[2] if len(sys.argv) > 2 else "result.json"
    with open(os.path.join(directory, json_name), encoding="utf-8") as f:
        text = f.read()
    check("NaN" not in text and "Infinity" not in text, "non-finite token in JSON text")
    j = json.loads(text, parse_constant=reject_constant, object_pairs_hook=no_duplicates)
    check(j["schema_version"] == 1, "schema_version")
    art = j["artifacts"]
    check(art["completion_marker"] == "json", "completion marker")
    for key in ("html", "json"):
        check(os.path.isfile(os.path.join(directory, art[key]["file"])), key + " file missing")

    html_text = open(os.path.join(directory, art["html"]["file"]), encoding="utf-8").read()
    p = IdCollector()
    p.feed(html_text)
    ids = {k: v.strip() for k, v in p.ids.items()}
    check("script" not in p.tags, "HTML contains a script element")
    check(re.search(r"https?://|<[^>]*\ssrc=|<link", html_text) is None, "HTML references an external resource")

    verdict = j["verdict"]
    check(ids.get("verdict") == (verdict if verdict is not None else "NONE"), "HTML verdict differs")
    check(p.hrefs.get("link-json") == art["json"]["file"], "HTML JSON link differs")

    reg = j["registration"]
    check(reg["spec_status"] is None, "spec_status must be null")
    check(ids.get("registration-succeeded") == ("true" if reg["succeeded"] else "false"),
          "HTML registration status differs")

    if not reg["succeeded"]:
        check(verdict is None, "verdict must be null after a registration failure")
        for k in ("T_scan_to_cad_est", "metrics"):
            check(reg[k] is None, k + " must be null")
        for k in ("point_accounting", "deviation_statistics", "deviation_mode"):
            check(j[k] is None, k + " must be null")
        check(j["defects"]["result"] is None and j["coverage"]["result"] is None,
              "defect and coverage results must be null")
        check(j["tolerance"]["classification"] is None, "classification must be null")
        check(art["csv"]["file"] is None and art["ply"]["file"] is None,
              "CSV and PLY must not be listed")
        names = sorted(os.listdir(directory))
        check(names == sorted([art["html"]["file"], art["json"]["file"]]),
              "unexpected files after a registration failure: " + str(names))
        return finish()

    # Successful registration: CSV and PLY.
    csv_path = os.path.join(directory, art["csv"]["file"])
    csv_text = open(csv_path, encoding="utf-8").read()
    check(re.search(r"\b(nan|inf)\b", csv_text, re.I) is None, "non-finite token in CSV")
    rows = list(csv.reader(csv_text.splitlines()))
    header, body = rows[0], rows[1:]
    check(len(header) == 23, "CSV must have 23 columns")
    col = {name: i for i, name in enumerate(header)}
    pa = j["point_accounting"]
    inp = pa["input_population"]
    check(len(body) == inp["input_points"] == art["csv"]["rows"], "CSV row count")
    check(all(len(r) == 23 for r in body), "ragged CSV rows")
    check([int(r[col["index"]]) for r in body] == list(range(len(body))), "CSV index order")
    disp = {}
    for r in body:
        disp[r[col["point_disposition"]]] = disp.get(r[col["point_disposition"]], 0) + 1
    check(disp.get("EVALUATED", 0) == inp["evaluated"], "EVALUATED rows differ from ledger")
    check(disp.get("EXCLUDED_NON_FINITE", 0) == inp["excluded_non_finite"], "non-finite rows")
    check(disp.get("EXCLUDED_OUTSIDE_ROI", 0) == inp["excluded_outside_roi"], "outside-ROI rows")
    check(inp["input_points"] == inp["excluded_non_finite"] + inp["excluded_outside_roi"] + inp["evaluated"],
          "ledger identity")
    ev = pa["evaluated_required_region"]
    check(ev["evaluated"] == ev["in_tolerance"] + ev["out_of_tolerance"] + ev["indeterminate"] + ev["query_failed"],
          "evaluated breakdown identity")
    tol = col["in_tolerance"]
    cls = j["tolerance"]["classification"]
    check(sum(r[tol] == "true" for r in body) == cls["in_tolerance"], "CSV true count (pre-ROI)")
    check(sum(r[tol] == "false" for r in body) == cls["out_of_tolerance"], "CSV false count (pre-ROI)")
    ev_rows = [r for r in body if r[col["point_disposition"]] == "EVALUATED"]
    check(sum(r[tol] == "true" for r in ev_rows) == ev["in_tolerance"], "required-region true count")
    check(sum(r[tol] == "false" for r in ev_rows) == ev["out_of_tolerance"], "required-region false count")
    check(sum(r[col["measurement_status"]] == "QUERY_FAILED" for r in ev_rows) == ev["query_failed"],
          "query-failed count")
    check(all(r[tol] == "" for r in body if r[col["measurement_status"]] != "VALID"),
          "classification present without a valid measurement")
    check(all(r[col["deviation_mode"]] == j["deviation_mode"]["mode"] for r in body), "mode column")
    for r in body:
        if r[col["point_disposition"]] == "EXCLUDED_OUTSIDE_ROI":
            check(r[col["measurement_status"]] == "VALID", "outside-ROI row lost its measurement")

    # Defect membership and counts.
    d = j["defects"]
    in_regions = 0
    seen = set()
    for reg in d["regions"]:
        idx = reg["point_indices"]
        check(idx == sorted(set(idx)), "region indices not ascending and unique")
        check(reg["point_count"] == len(idx), "region point_count")
        check(reg["point_count"] >= d["parameters"]["min_region_points"], "region below minimum support")
        check(not (seen & set(idx)), "regions overlap")
        seen |= set(idx)
        in_regions += len(idx)
        for k in idx:
            check(body[k][tol] == "false" and body[k][col["point_disposition"]] == "EVALUATED",
                  "region member %d is not an evaluated out-of-tolerance row" % k)
    check(in_regions == d["points_in_regions"], "points_in_regions")
    for key in ("isolated_point_indices", "undersupported_point_indices"):
        for k in d[key]:
            check(body[k][tol] == "false", key + " member %d is compliant in the CSV" % k)
            check(k not in seen, key + " member also in a region")
    check(len(d["isolated_point_indices"]) == d["isolated_count"], "isolated_count")
    check(len(d["undersupported_point_indices"]) == d["undersupported_count"], "undersupported_count")
    check(in_regions + d["isolated_count"] + d["undersupported_count"] == ev["out_of_tolerance"],
          "out_of_tolerance accounting")
    check(d["candidate_points"] == ev["out_of_tolerance"], "candidate_points")

    # Coverage.
    c = j["coverage"]
    check(len(c["unobserved"]) == c["unobserved_count"], "unobserved_count")
    check(c["samples_in_roi"] - c["supported_samples"] == c["unobserved_count"] or c["samples_in_roi"] == 0,
          "unobserved identity")
    if c["coverage_fraction"] is not None and c["samples_in_roi"] > 0:
        check(abs(c["coverage_fraction"] - c["supported_samples"] / c["samples_in_roi"]) < 1e-12,
              "coverage fraction")
    check(ids.get("coverage-status") == c["status"], "HTML coverage status")
    check(ids.get("regions-count") == str(len(d["regions"])), "HTML region count")
    check(ids.get("isolated-count") == str(d["isolated_count"]), "HTML isolated count")
    check(ids.get("undersupported-count") == str(d["undersupported_count"]), "HTML undersupported count")
    check(ids.get("ledger-evaluated") == str(inp["evaluated"]), "HTML evaluated")
    check(ids.get("ledger-input") == str(inp["input_points"]), "HTML input")
    check(ids.get("eval-out-of-tolerance") == str(ev["out_of_tolerance"]), "HTML out of tolerance")
    check(ids.get("deviation-mode") == j["deviation_mode"]["mode"], "HTML deviation mode")
    check(p.hrefs.get("link-csv") == art["csv"]["file"], "HTML CSV link")
    h = j["heatmap"]
    check(h["available"] == (art["ply"]["file"] is not None), "heatmap availability vs PLY reference")
    if art["ply"]["file"] is None:
        # Intentionally absent PLY: no vertex, an explicit reason everywhere.
        check(h["vertices"] == 0 == art["ply"]["vertices"], "unavailable heatmap must have no vertices")
        check(h["unavailable_reason"] and art["ply"]["reason"].startswith(h["unavailable_reason"]),
              "unavailable reason")
        check("link-ply" not in p.hrefs and "ply-unavailable" in ids, "HTML must state the PLY is unavailable")
        check(not any(n.endswith(".ply") for n in os.listdir(directory)), "unexpected PLY file")
        check("ply" not in art["publication_order"], "publication order lists an absent PLY")
    else:
        check(p.hrefs.get("link-ply") == art["ply"]["file"], "HTML PLY link")
        ply = open(os.path.join(directory, art["ply"]["file"]), encoding="utf-8").read(4000)
        m = re.search(r"element vertex (\d+)", ply)
        check(m is not None and int(m.group(1)) == h["vertices"] == art["ply"]["vertices"],
              "PLY vertex count")
    check(h["vertices"] + h["omitted_non_finite_scan"] + h["omitted_outside_roi"] + h["omitted_non_finite_aligned"]
          == inp["input_points"], "heatmap omission identity")
    check(h["omitted_outside_roi"] == inp["excluded_outside_roi"], "heatmap outside-ROI omission")
    return finish()


def finish():
    if errors:
        for e in errors:
            print("FAILED:", e)
        return 1
    print("ok")
    return 0


if __name__ == "__main__":
    sys.exit(main())
