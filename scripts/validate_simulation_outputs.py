#!/usr/bin/env python3
"""Validate the artifacts written by `scan-to-cad-metrology simulate`.

Checks (SPEC section 5.1, 10.3, 15.1, 17, 18.6):

  * simulation/simulation_manifest.json: strict JSON (NaN, Infinity and
    -Infinity are rejected, duplicate keys are rejected), required sections,
    key order, types, stream/seed consistency, simulation log consistency and
    the transform invariants (orthonormality, det R = +1, T * T^-1 = I).
  * simulation/ground_truth.csv: header, one row per scan point, index
    sequence, empty ground-truth fields for outliers, numeric format of the
    inlier fields, inliers before outliers, counts equal to the manifest.
  * scan.ply: ASCII PLY, finite coordinates, vertex count equal to the CSV
    row count and the manifest point count.
  * Optional (--cad and --cad-unit): the scan is rebuilt from the CAD mesh and
    the CSV (nominal point from face index and barycentric coordinates,
    displaced along the outward face normal by the recorded defect
    displacement, mapped with T_cad_to_scan) and compared with the PLY
    vertices.

Numerical bounds follow SPEC section 15.1 with c = 100 and eps = DBL_EPSILON:
rotation-block residuals <= c*eps, translation/length residuals <= c*eps*s with
s the maximum coordinate magnitude in mm. These bounds are numerical-test
bounds only and are unrelated to manufacturing tolerances (SPEC section 12).
The comparison against the CAD mesh uses the strict length bound only when the
recorded noise sigma is zero; with noise it reports the residual and applies a
statistical bound of 8 * sigma * sqrt(3).

Exit status: 0 all checks passed, 1 at least one check failed, 2 usage error.
Standard library only.
"""

import argparse
import csv
import json
import math
import os
import re
import struct
import sys

C = 100.0
EPS = sys.float_info.epsilon
UNIT_FACTORS_MM = {"mm": 1.0, "cm": 10.0, "m": 1000.0, "um": 0.001, "in": 25.4}
CSV_HEADER = [
    "index",
    "gt_role",
    "gt_cad_face",
    "gt_cad_barycentric_u",
    "gt_cad_barycentric_v",
    "gt_cad_barycentric_w",
    "gt_defect_displacement_mm",
    "gt_defect_id",
]
DEFECT_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,63}$")
FIXED_RE = re.compile(r"^-?[0-9]+\.[0-9]{9,}$")
UINT_RE = re.compile(r"^(0|[1-9][0-9]*)$")


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


class Checker:
    """Collects failures so that every problem is reported in one run."""

    def __init__(self):
        self.errors = []

    def fail(self, message):
        self.errors.append(message)

    def need(self, obj, path, key, predicate, what):
        if not isinstance(obj, dict) or key not in obj:
            self.fail("%s.%s: missing" % (path, key))
            return None
        value = obj[key]
        if not predicate(value):
            self.fail("%s.%s: expected %s, got %r" % (path, key, what, value))
            return None
        return value


def is_int(v):
    return isinstance(v, int) and not isinstance(v, bool)


def is_u64(v):
    return is_int(v) and 0 <= v < 2 ** 64


def is_num(v):
    return (
        isinstance(v, (int, float))
        and not isinstance(v, bool)
        and math.isfinite(v)
    )


def is_str(v):
    return isinstance(v, str) and len(v) > 0


def nullable(predicate):
    return lambda v: v is None or predicate(v)


def reject_constant(name):
    raise ValueError("non-finite JSON constant '%s' is not allowed" % name)


def object_pairs(pairs):
    seen = {}
    for key, value in pairs:
        if key in seen:
            raise ValueError("duplicate JSON key '%s'" % key)
        seen[key] = value
    return seen


def check_all_finite(obj, path, chk):
    if isinstance(obj, float) and not math.isfinite(obj):
        chk.fail("%s: non-finite number" % path)
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_all_finite(v, "%s.%s" % (path, k), chk)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            check_all_finite(v, "%s[%d]" % (path, i), chk)


def expect_keys(chk, obj, path, ordered_keys):
    if not isinstance(obj, dict):
        chk.fail("%s: expected an object" % path)
        return False
    keys = list(obj.keys())
    if keys != ordered_keys:
        chk.fail("%s: keys %s differ from required %s" % (path, keys, ordered_keys))
        return False
    return True


def matmul4(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(4)) for j in range(4)] for i in range(4)]


def parse_matrix(chk, value, path):
    ok = (
        isinstance(value, list)
        and len(value) == 4
        and all(isinstance(r, list) and len(r) == 4 and all(is_num(x) for x in r) for r in value)
    )
    if not ok:
        chk.fail("%s: expected a 4x4 matrix of finite numbers" % path)
        return None
    return [[float(x) for x in r] for r in value]


def check_transform(chk, t_s2c, t_c2s, rotation_tolerance):
    """SPEC 15.1 invariants of the recorded transforms."""
    if t_s2c is None or t_c2s is None:
        return 0.0
    for name, m in (("T_scan_to_cad_true", t_s2c), ("T_cad_to_scan_true", t_c2s)):
        if m[3] != [0.0, 0.0, 0.0, 1.0]:
            chk.fail("transform.%s: bottom row is %s, expected [0, 0, 0, 1]" % (name, m[3]))
        r = [row[:3] for row in m[:3]]
        rtr = [[sum(r[k][i] * r[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
        ortho = max(abs(rtr[i][j] - (1.0 if i == j else 0.0)) for i in range(3) for j in range(3))
        det = (
            r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
            - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
            + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0])
        )
        # The generator validated R against the recorded rotation tolerance.
        bound = max(C * EPS, rotation_tolerance if is_num(rotation_tolerance) else 0.0)
        if ortho > bound:
            chk.fail("transform.%s: |R^T R - I|max = %.3e exceeds %.3e" % (name, ortho, bound))
        if abs(det - 1.0) > bound:
            chk.fail("transform.%s: |det R - 1| = %.3e exceeds %.3e" % (name, abs(det - 1.0), bound))
    s = max(abs(x) for m in (t_s2c, t_c2s) for row in m for x in row)
    prod = matmul4(t_s2c, t_c2s)
    rot_res = max(abs(prod[i][j] - (1.0 if i == j else 0.0)) for i in range(3) for j in range(3))
    trans_res = max(abs(prod[i][3]) for i in range(3))
    if rot_res > C * EPS:
        chk.fail(
            "T * T^-1 rotation block residual %.3e exceeds c*eps = %.3e "
            "(a rotation tolerance looser than c*eps admits this)" % (rot_res, C * EPS)
        )
    if trans_res > C * EPS * s:
        chk.fail("T * T^-1 translation residual %.3e mm exceeds c*eps*s = %.3e mm" % (trans_res, C * EPS * s))
    # T_cad_to_scan must be the transpose-based inverse of T_scan_to_cad.
    r = [row[:3] for row in t_s2c[:3]]
    t = [row[3] for row in t_s2c[:3]]
    inv_r = [[r[j][i] for j in range(3)] for i in range(3)]
    inv_t = [-sum(inv_r[i][k] * t[k] for k in range(3)) for i in range(3)]
    inv_res = max(
        max(abs(inv_r[i][j] - t_c2s[i][j]) for i in range(3) for j in range(3)),
        max(abs(inv_t[i] - t_c2s[i][3]) for i in range(3)) / max(s, 1.0),
    )
    if inv_res > C * EPS:
        chk.fail("T_cad_to_scan_true differs from the inverse of T_scan_to_cad_true by %.3e" % inv_res)
    return s


# ---------------------------------------------------------------------------
# Manifest
# ---------------------------------------------------------------------------


def validate_manifest(path, chk):
    """Returns the parsed manifest (or None) and records failures."""
    with open(path, "rb") as f:
        raw = f.read()
    if b"\r" in raw:
        chk.fail("manifest: contains CR characters (LF line endings required)")
    if not raw.endswith(b"\n"):
        chk.fail("manifest: missing final newline")
    try:
        m = json.loads(
            raw.decode("utf-8"),
            parse_constant=reject_constant,
            object_pairs_hook=object_pairs,
        )
    except (ValueError, UnicodeDecodeError) as exc:
        chk.fail("manifest: invalid JSON: %s" % exc)
        return None
    check_all_finite(m, "manifest", chk)

    top = [
        "schema_version", "units", "cad", "scan", "random", "transform", "generation",
        "visibility", "noise", "outliers", "defects", "simulation_log", "versions",
    ]
    if not expect_keys(chk, m, "manifest", top):
        return m
    chk.need(m, "manifest", "schema_version", lambda v: is_int(v) and v == 1, "1")

    if expect_keys(chk, m["units"], "units", ["length", "angle"]):
        chk.need(m["units"], "units", "length", lambda v: v == "mm", "'mm'")
        chk.need(m["units"], "units", "angle", lambda v: v == "rad", "'rad'")

    cad = m["cad"]
    if expect_keys(chk, cad, "cad", ["file_name", "file_size_bytes", "declared_unit", "vertex_count", "triangle_count"]):
        chk.need(cad, "cad", "file_name", lambda v: is_str(v) and "/" not in v and "\\" not in v, "a base name")
        chk.need(cad, "cad", "file_size_bytes", lambda v: is_int(v) and v >= 0, "an integer >= 0")
        chk.need(cad, "cad", "declared_unit", lambda v: v in UNIT_FACTORS_MM, "one of %s" % sorted(UNIT_FACTORS_MM))
        chk.need(cad, "cad", "vertex_count", lambda v: is_int(v) and v > 0, "an integer > 0")
        chk.need(cad, "cad", "triangle_count", lambda v: is_int(v) and v > 0, "an integer > 0")

    scan = m["scan"]
    if expect_keys(chk, scan, "scan", ["file_name", "point_count"]):
        chk.need(scan, "scan", "file_name", lambda v: v == "scan.ply", "'scan.ply'")
        chk.need(scan, "scan", "point_count", lambda v: is_int(v) and v > 0, "an integer > 0")

    tr = m["transform"]
    source = None
    rot_tol = None
    t_s2c = t_c2s = None
    if expect_keys(
        chk, tr, "transform",
        ["source", "rotation_tolerance", "theta_max_rad", "t_max_mm", "max_rotation_attempts",
         "rotation_attempts", "T_scan_to_cad_true", "T_cad_to_scan_true"],
    ):
        source = chk.need(tr, "transform", "source", lambda v: v in ("EXPLICIT", "SAMPLED"), "EXPLICIT or SAMPLED")
        rot_tol = chk.need(tr, "transform", "rotation_tolerance", lambda v: is_num(v) and v >= 0, "a number >= 0")
        if source == "EXPLICIT":
            for k in ("theta_max_rad", "t_max_mm", "max_rotation_attempts", "rotation_attempts"):
                chk.need(tr, "transform", k, lambda v: v is None, "null in EXPLICIT mode")
        elif source == "SAMPLED":
            theta = chk.need(tr, "transform", "theta_max_rad", lambda v: is_num(v) and 0 <= v <= math.pi, "a number in [0, pi]")
            chk.need(tr, "transform", "t_max_mm", lambda v: is_num(v) and v >= 0, "a number >= 0")
            attempts = chk.need(tr, "transform", "max_rotation_attempts", lambda v: is_int(v) and v > 0, "an integer > 0")
            used = chk.need(tr, "transform", "rotation_attempts", lambda v: is_int(v) and v >= 0, "an integer >= 0")
            if is_int(attempts) and is_int(used):
                if used > attempts:
                    chk.fail("transform.rotation_attempts %d exceeds max_rotation_attempts %d" % (used, attempts))
                if theta == 0 and used != 0:
                    chk.fail("transform.rotation_attempts must be 0 when theta_max_rad == 0")
        t_s2c = parse_matrix(chk, tr["T_scan_to_cad_true"], "transform.T_scan_to_cad_true")
        t_c2s = parse_matrix(chk, tr["T_cad_to_scan_true"], "transform.T_cad_to_scan_true")
        check_transform(chk, t_s2c, t_c2s, rot_tol)

    gen = m["generation"]
    sample_count = None
    if expect_keys(chk, gen, "generation", ["sample_count"]):
        sample_count = chk.need(gen, "generation", "sample_count", lambda v: is_int(v) and v > 0, "an integer > 0")

    vis = m["visibility"]
    mode = None
    if isinstance(vis, dict):
        mode = chk.need(vis, "visibility", "mode", lambda v: v in ("DISABLED", "VIEW_DIRECTION", "CONE"), "DISABLED, VIEW_DIRECTION or CONE")
        required = {
            "DISABLED": ["mode"],
            "VIEW_DIRECTION": ["mode", "view_direction_scan", "grazing_tolerance"],
            "CONE": ["mode", "cone_apex_mm", "cone_axis_scan", "cone_half_angle_rad", "grazing_tolerance"],
        }.get(mode)
        if required is not None and expect_keys(chk, vis, "visibility", required):
            for k in required[1:]:
                if k.startswith("grazing") or k.endswith("angle_rad"):
                    chk.need(vis, "visibility", k, lambda v: is_num(v) and v >= 0, "a number >= 0")
                else:
                    chk.need(vis, "visibility", k, lambda v: isinstance(v, list) and len(v) == 3 and all(is_num(x) for x in v), "3 finite numbers")
            if mode == "CONE" and is_num(vis.get("cone_half_angle_rad")) and not 0 < vis["cone_half_angle_rad"] <= math.pi:
                chk.fail("visibility.cone_half_angle_rad must be in (0, pi]")
            if is_num(vis.get("grazing_tolerance")) and not 0 <= vis["grazing_tolerance"] < 1:
                chk.fail("visibility.grazing_tolerance must be in [0, 1)")
    else:
        chk.fail("visibility: expected an object")

    sigma = fraction = None
    if expect_keys(chk, m["noise"], "noise", ["sigma_mm"]):
        sigma = chk.need(m["noise"], "noise", "sigma_mm", lambda v: is_num(v) and v >= 0, "a number >= 0")
    if expect_keys(chk, m["outliers"], "outliers", ["fraction"]):
        fraction = chk.need(m["outliers"], "outliers", "fraction", lambda v: is_num(v) and 0 <= v < 1, "a number in [0, 1)")

    # Random streams, consistent with the configuration above.
    rnd = m["random"]
    if expect_keys(chk, rnd, "random", ["engine", "seed", "transform_seed", "noise_seed", "outlier_seed", "active_streams"]):
        chk.need(rnd, "random", "engine", is_str, "a non-empty string")
        chk.need(rnd, "random", "seed", is_u64, "an unsigned 64-bit integer")
        for k in ("transform_seed", "noise_seed", "outlier_seed"):
            chk.need(rnd, "random", k, nullable(is_u64), "an unsigned 64-bit integer or null")
        active = ["sampling"]
        if source == "SAMPLED":
            active.append("transform")
        if is_num(sigma) and sigma > 0:
            active.append("noise")
        if is_num(fraction) and fraction > 0:
            active.append("outlier")
        if source is not None and sigma is not None and fraction is not None:
            if rnd.get("active_streams") != active:
                chk.fail("random.active_streams %r differs from the %r implied by the configuration" % (rnd.get("active_streams"), active))
            for stream, key in (("transform", "transform_seed"), ("noise", "noise_seed"), ("outlier", "outlier_seed")):
                if (rnd.get(key) is None) == (stream in active):
                    chk.fail("random.%s must be %s when the %s stream is %s" % (
                        key, "an integer" if stream in active else "null", stream,
                        "active" if stream in active else "inactive"))

    defects = m["defects"]
    ids = []
    if isinstance(defects, list):
        for i, d in enumerate(defects):
            p = "defects[%d]" % i
            if not isinstance(d, dict):
                chk.fail("%s: expected an object" % p)
                continue
            profile = d.get("profile")
            keys = ["id", "centre_face", "centre_barycentric", "profile", "amplitude_mm", "support_radius_mm"]
            if profile == "GAUSSIAN":
                keys.append("sigma_mm")
            keys += ["coplanarity_angle_tolerance_rad", "coplanarity_distance_tolerance_mm"]
            if profile not in ("GAUSSIAN", "FLAT_POCKET"):
                chk.fail("%s.profile: expected GAUSSIAN or FLAT_POCKET, got %r" % (p, profile))
                continue
            if not expect_keys(chk, d, p, keys):
                continue
            did = chk.need(d, p, "id", lambda v: isinstance(v, str) and DEFECT_ID_RE.match(v) is not None, "a valid defect id")
            ids.append(did)
            chk.need(d, p, "centre_face", lambda v: is_int(v) and v >= 0, "an integer >= 0")
            chk.need(d, p, "centre_barycentric", lambda v: isinstance(v, list) and len(v) == 3 and all(is_num(x) for x in v), "3 finite numbers")
            for k in ("amplitude_mm",):
                chk.need(d, p, k, is_num, "a finite number")
            chk.need(d, p, "support_radius_mm", lambda v: is_num(v) and v > 0, "a number > 0")
            if profile == "GAUSSIAN":
                chk.need(d, p, "sigma_mm", lambda v: is_num(v) and v > 0, "a number > 0")
            else:
                amp = d.get("amplitude_mm")
                if is_num(amp) and not amp < 0:
                    chk.fail("%s.amplitude_mm must be negative for FLAT_POCKET" % p)
            chk.need(d, p, "coplanarity_angle_tolerance_rad", lambda v: is_num(v) and 0 <= v < math.pi / 2, "a number in [0, pi/2)")
            chk.need(d, p, "coplanarity_distance_tolerance_mm", lambda v: is_num(v) and v >= 0, "a number >= 0")
        if len(set(ids)) != len(ids):
            chk.fail("defects: identifiers are not unique")
    else:
        chk.fail("defects: expected an array")

    log = m["simulation_log"]
    if expect_keys(
        chk, log, "simulation_log",
        ["sample_count", "visible_count", "removed_by_visibility", "outlier_count", "scan_point_count",
         "visible_fraction_by_count", "requested_outlier_fraction", "realized_outlier_fraction",
         "nominal_facing_area_fraction"],
    ):
        counts = {}
        for k in ("sample_count", "visible_count", "removed_by_visibility", "outlier_count", "scan_point_count"):
            counts[k] = chk.need(log, "simulation_log", k, lambda v: is_int(v) and v >= 0, "an integer >= 0")
        for k in ("visible_fraction_by_count", "requested_outlier_fraction", "realized_outlier_fraction"):
            chk.need(log, "simulation_log", k, lambda v: is_num(v) and 0 <= v <= 1, "a number in [0, 1]")
        chk.need(log, "simulation_log", "nominal_facing_area_fraction", nullable(lambda v: is_num(v) and 0 <= v <= 1), "null or a number in [0, 1]")
        if mode in ("DISABLED", "CONE") and log.get("nominal_facing_area_fraction") is not None:
            chk.fail("simulation_log.nominal_facing_area_fraction must be null unless visibility.mode is VIEW_DIRECTION")
        if all(is_int(v) for v in counts.values()):
            n = counts
            if n["visible_count"] + n["outlier_count"] != n["scan_point_count"]:
                chk.fail("simulation_log: visible_count + outlier_count != scan_point_count")
            if n["visible_count"] + n["removed_by_visibility"] != n["sample_count"]:
                chk.fail("simulation_log: visible_count + removed_by_visibility != sample_count")
            if n["visible_count"] <= 0:
                chk.fail("simulation_log: visible_count must be positive")
            if is_int(sample_count) and n["sample_count"] != sample_count:
                chk.fail("simulation_log.sample_count differs from generation.sample_count")
            if isinstance(scan, dict) and is_int(scan.get("point_count")) and n["scan_point_count"] != scan["point_count"]:
                chk.fail("simulation_log.scan_point_count differs from scan.point_count")
            if n["sample_count"] > 0:
                expect = n["visible_count"] / n["sample_count"]
                got = log.get("visible_fraction_by_count")
                if is_num(got) and abs(got - expect) > C * EPS:
                    chk.fail("simulation_log.visible_fraction_by_count %r != visible_count / sample_count = %r" % (got, expect))
            total = n["visible_count"] + n["outlier_count"]
            got = log.get("realized_outlier_fraction")
            if total > 0 and is_num(got) and abs(got - n["outlier_count"] / total) > C * EPS:
                chk.fail("simulation_log.realized_outlier_fraction inconsistent with outlier_count / scan_point_count")
        req = log.get("requested_outlier_fraction")
        if is_num(req) and is_num(fraction) and req != fraction:
            chk.fail("simulation_log.requested_outlier_fraction differs from outliers.fraction")

    if expect_keys(chk, m["versions"], "versions", ["open3d", "eigen"]):
        chk.need(m["versions"], "versions", "open3d", is_str, "a non-empty string")
        chk.need(m["versions"], "versions", "eigen", is_str, "a non-empty string")
    return m


# ---------------------------------------------------------------------------
# PLY and CSV
# ---------------------------------------------------------------------------


def read_ply(path, chk):
    with open(path, "rb") as f:
        data = f.read()
    end = b"end_header\n"
    pos = data.find(end)
    if pos < 0:
        chk.fail("scan.ply: no end_header line")
        return None
    header = data[:pos].decode("ascii", "replace").split("\n")
    if not header or header[0] != "ply" or "format ascii 1.0" not in header:
        chk.fail("scan.ply: not an ASCII PLY 1.0 file")
        return None
    count = None
    for line in header:
        if line.startswith("element vertex "):
            try:
                count = int(line.split()[2])
            except (IndexError, ValueError):
                pass
    if count is None or count <= 0:
        chk.fail("scan.ply: missing or invalid vertex count")
        return None
    lines = data[pos + len(end):].decode("ascii", "replace").split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    if len(lines) != count:
        chk.fail("scan.ply: header declares %d vertices but the body has %d" % (count, len(lines)))
    pts = []
    for i, line in enumerate(lines):
        fields = line.split(" ")
        try:
            p = tuple(float(x) for x in fields[:3])
        except ValueError:
            chk.fail("scan.ply: vertex %d is not numeric: %r" % (i, line))
            continue
        if len(fields) != 3 or not all(math.isfinite(x) for x in p):
            chk.fail("scan.ply: vertex %d is not three finite coordinates: %r" % (i, line))
            continue
        pts.append(p)
    return pts


def read_csv(path, chk):
    with open(path, "rb") as f:
        raw = f.read()
    if b"\r" in raw:
        chk.fail("ground_truth.csv: contains CR characters (LF row terminators required)")
    if not raw.endswith(b"\n"):
        chk.fail("ground_truth.csv: missing final newline")
    with open(path, "r", encoding="utf-8", newline="") as f:
        rows = list(csv.reader(f))
    if not rows or rows[0] != CSV_HEADER:
        chk.fail("ground_truth.csv: header %r differs from %r" % (rows[0] if rows else None, CSV_HEADER))
        return None
    return rows[1:]


def check_csv_rows(rows, manifest, chk):
    """Returns (inlier_rows) with parsed values: (index, face, u, v, w, disp, id)."""
    inliers = []
    seen_outlier = False
    defect_ids = {d["id"] for d in manifest["defects"]} if manifest and isinstance(manifest.get("defects"), list) else None
    for i, row in enumerate(rows):
        where = "ground_truth.csv row %d" % i
        if len(row) != len(CSV_HEADER):
            chk.fail("%s: %d fields, expected %d" % (where, len(row), len(CSV_HEADER)))
            continue
        if not UINT_RE.match(row[0]) or int(row[0]) != i:
            chk.fail("%s: index %r, expected %d" % (where, row[0], i))
        role = row[1]
        if role == "OUTLIER":
            seen_outlier = True
            if any(f != "" for f in row[2:]):
                chk.fail("%s: OUTLIER fields after gt_role must be empty, got %r" % (where, row[2:]))
        elif role == "INLIER":
            if seen_outlier:
                chk.fail("%s: INLIER after an OUTLIER (outliers must follow all inliers)" % where)
            if not UINT_RE.match(row[2]):
                chk.fail("%s: gt_cad_face %r is not a non-negative integer" % (where, row[2]))
                continue
            vals = []
            bad = False
            for name, text in zip(CSV_HEADER[3:7], row[3:7]):
                if not FIXED_RE.match(text):
                    chk.fail("%s: %s %r is not fixed notation with >= 9 decimals" % (where, name, text))
                    bad = True
                    continue
                vals.append(float(text))
            if bad:
                continue
            u, v, w, disp = vals
            if abs(u + v + w - 1.0) > C * EPS:
                chk.fail("%s: u + v + w - 1 = %.3e exceeds c*eps" % (where, u + v + w - 1.0))
            if min(u, v, w) < 0:
                chk.fail("%s: negative barycentric coordinate" % where)
            ident = row[7]
            if (ident == "") != (disp == 0.0):
                chk.fail("%s: gt_defect_id %r inconsistent with displacement %r" % (where, ident, disp))
            if ident != "" and defect_ids is not None and ident not in defect_ids:
                chk.fail("%s: gt_defect_id %r is not a manifest defect" % (where, ident))
            inliers.append((i, int(row[2]), u, v, w, disp, ident))
        else:
            chk.fail("%s: gt_role %r is neither INLIER nor OUTLIER" % (where, role))
    return inliers


# ---------------------------------------------------------------------------
# Optional CAD comparison
# ---------------------------------------------------------------------------


def load_stl_triangles(path, unit, float32):
    """Triangles as ((x, y, z) * 3) in mm, in file order and vertex order."""
    factor = UNIT_FACTORS_MM[unit]
    with open(path, "rb") as f:
        data = f.read()

    def conv(x):
        if float32:
            x = struct.unpack("<f", struct.pack("<f", x))[0]
        return x * factor

    tris = []
    n_binary = struct.unpack_from("<I", data, 80)[0] if len(data) >= 84 else None
    if n_binary is not None and len(data) == 84 + 50 * n_binary:
        for k in range(n_binary):
            vals = struct.unpack_from("<12f", data, 84 + 50 * k)
            tris.append(tuple(tuple(conv(x) for x in vals[3 + 3 * j: 6 + 3 * j]) for j in range(3)))
        return tris
    text = data.decode("ascii", "replace")
    nums = re.findall(r"vertex\s+(\S+)\s+(\S+)\s+(\S+)", text)
    if not nums or len(nums) % 3 != 0:
        raise ValueError("cannot read STL triangles from %s" % path)
    verts = [tuple(conv(float(c)) for c in v) for v in nums]
    for k in range(0, len(verts), 3):
        tris.append(tuple(verts[k:k + 3]))
    return tris


def compare_with_cad(chk, cad_path, unit, float32, manifest, inliers, ply, t_c2s):
    tris = load_stl_triangles(cad_path, unit, float32)
    cad = manifest["cad"]
    if cad.get("declared_unit") != unit:
        chk.fail("--cad-unit %s differs from manifest cad.declared_unit %s" % (unit, cad.get("declared_unit")))
    if cad.get("triangle_count") != len(tris):
        chk.fail("manifest cad.triangle_count %r differs from the %d triangles of %s" % (cad.get("triangle_count"), len(tris), cad_path))
    if os.path.basename(cad_path) != cad.get("file_name"):
        chk.fail("manifest cad.file_name %r differs from %r" % (cad.get("file_name"), os.path.basename(cad_path)))
    if cad.get("file_size_bytes") != os.path.getsize(cad_path):
        chk.fail("manifest cad.file_size_bytes %r differs from the file size" % cad.get("file_size_bytes"))

    r = [row[:3] for row in t_c2s[:3]]
    t = [row[3] for row in t_c2s[:3]]
    worst = 0.0
    s = max(max(abs(x) for p in ply for x in p), max(abs(x) for x in t), 1.0)
    for (i, face, u, v, w, disp, _ident) in inliers:
        if face >= len(tris):
            chk.fail("ground_truth.csv row %d: face %d out of range (%d triangles)" % (i, face, len(tris)))
            continue
        v0, v1, v2 = tris[face]
        # Barycentric convention: u weights V1, v weights V2, w weights V0.
        p = [w * v0[k] + u * v1[k] + v * v2[k] for k in range(3)]
        e1 = [v1[k] - v0[k] for k in range(3)]
        e2 = [v2[k] - v0[k] for k in range(3)]
        n = [e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]]
        norm = math.sqrt(sum(x * x for x in n))
        if norm == 0.0:
            chk.fail("ground_truth.csv row %d: face %d is degenerate" % (i, face))
            continue
        p = [p[k] + disp * n[k] / norm for k in range(3)]
        q = [sum(r[a][b] * p[b] for b in range(3)) + t[a] for a in range(3)]
        res = math.sqrt(sum((q[a] - ply[i][a]) ** 2 for a in range(3)))
        worst = max(worst, res)
        s = max(s, max(abs(x) for x in p))
    sigma = manifest["noise"]["sigma_mm"]
    if sigma == 0:
        bound = C * EPS * s
        label = "c*eps*s (s = %.6g mm)" % s
    else:
        bound = 8.0 * sigma * math.sqrt(3.0)
        label = "statistical 8*sigma*sqrt(3)"
    print("CAD comparison: %d inlier rows, max residual %.3e mm, bound %.3e mm [%s]" % (len(inliers), worst, bound, label))
    if worst > bound:
        chk.fail("CAD comparison: max residual %.3e mm exceeds %.3e mm" % (worst, bound))
    return worst


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Validate the artifacts written by `scan-to-cad-metrology simulate`.")
    ap.add_argument("--out-dir", required=True, help="the simulate output directory")
    ap.add_argument("--cad", help="CAD STL file, enables the numerical comparison with the scan")
    ap.add_argument("--cad-unit", choices=sorted(UNIT_FACTORS_MM), help="declared unit of the CAD file")
    ap.add_argument("--cad-float32", action="store_true",
                    help="round ASCII STL coordinates to float32 before use (for loaders that read single precision)")
    args = ap.parse_args(argv)
    if (args.cad is None) != (args.cad_unit is None):
        ap.error("--cad and --cad-unit must be given together")

    scan_path = os.path.join(args.out_dir, "scan.ply")
    csv_path = os.path.join(args.out_dir, "simulation", "ground_truth.csv")
    manifest_path = os.path.join(args.out_dir, "simulation", "simulation_manifest.json")
    chk = Checker()
    for p in (scan_path, csv_path, manifest_path):
        if not os.path.isfile(p):
            chk.fail("missing artifact: %s" % p)
    if chk.errors:
        return finish(chk)

    manifest = validate_manifest(manifest_path, chk)
    ply = read_ply(scan_path, chk)
    rows = read_csv(csv_path, chk)
    inliers = check_csv_rows(rows, manifest, chk) if rows is not None else []

    if ply is not None and rows is not None:
        if len(rows) != len(ply):
            chk.fail("ground_truth.csv has %d rows but scan.ply has %d vertices" % (len(rows), len(ply)))
    if manifest is not None and isinstance(manifest.get("simulation_log"), dict) and rows is not None:
        log = manifest["simulation_log"]
        n_in = sum(1 for r in rows if len(r) > 1 and r[1] == "INLIER")
        n_out = sum(1 for r in rows if len(r) > 1 and r[1] == "OUTLIER")
        if log.get("visible_count") != n_in:
            chk.fail("CSV has %d INLIER rows but simulation_log.visible_count is %r" % (n_in, log.get("visible_count")))
        if log.get("outlier_count") != n_out:
            chk.fail("CSV has %d OUTLIER rows but simulation_log.outlier_count is %r" % (n_out, log.get("outlier_count")))
        if isinstance(manifest.get("scan"), dict) and ply is not None and manifest["scan"].get("point_count") != len(ply):
            chk.fail("scan.point_count %r differs from the %d PLY vertices" % (manifest["scan"].get("point_count"), len(ply)))

    if args.cad and not chk.errors:
        try:
            t_c2s = parse_matrix(chk, manifest["transform"]["T_cad_to_scan_true"], "transform.T_cad_to_scan_true")
            compare_with_cad(chk, args.cad, args.cad_unit, args.cad_float32, manifest, inliers, ply, t_c2s)
        except (OSError, ValueError, struct.error) as exc:
            chk.fail("CAD comparison failed: %s" % exc)
    return finish(chk, rows, ply)


def finish(chk, rows=None, ply=None):
    if chk.errors:
        shown = chk.errors[:50]
        for e in shown:
            sys.stderr.write("FAIL: %s\n" % e)
        if len(chk.errors) > len(shown):
            sys.stderr.write("FAIL: ... and %d more\n" % (len(chk.errors) - len(shown)))
        sys.stderr.write("validation failed: %d problem(s)\n" % len(chk.errors))
        return 1
    print("validation passed: %d scan points" % (len(ply) if ply is not None else 0))
    return 0


if __name__ == "__main__":
    sys.exit(main())
