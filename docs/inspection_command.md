# The `inspect` command

`inspect` inspects a scan against an STL CAD reference. It connects the
configuration loader, the CAD loader (SPEC §7), the scan reader (§4.2), the
reusable inspection workflow (`include/cli/inspection_workflow.hpp`) and the
artifact publisher (§18.4). SPEC.md is authoritative; this document describes
the contract that SPEC §4.2, §4.3 and §6.9 refer to.

```
scan-to-cad-metrology inspect --cad <file.stl> --scan <file.ply|file.pcd>
                              --config <file.json> --out-dir <directory>
scan-to-cad-metrology inspect --help
```

All four flags are required, none has a default, none may be repeated. The
output directory must exist, and none of `deviations.csv`, `heatmap.ply`,
`report.html`, `manifest.json` and `result.json` may exist in it (checked before any work; an
existing file is never overwritten).

## Exit codes

| Code | Meaning |
|---|---|
| 0 | PASS |
| 2 | input or configuration error: unreadable or invalid configuration, CAD or scan; unsupported scan format; output directory missing; artifact name already present; registration parameters rejected by a component; asymmetric tolerance in `UNSIGNED_FALLBACK` mode |
| 3 | FAIL |
| 4 | INSUFFICIENT COVERAGE |
| 5 | registration failure: `report.html`, `manifest.json` and `result.json` are published (no `deviations.csv` and no `heatmap.ply`), `verdict` is `null`, never PASS or FAIL |
| 6 | internal error, including failure to publish the artifacts (never an inspection verdict) |
| 7 | INCONCLUSIVE |

The SPEC §8.5 classification decides the class. Exit 5: a mapped status or an
unmapped registration failure (`spec_status` null, category
`UNMAPPED_REGISTRATION_FAILURE`); the component outcome, stage and reason are
always reported. Exit 2: rejected parameters or a configuration error, and an
input file modified between hashing and publication (nothing is published, a
detection and not an immutable snapshot). Exit 6: internal failures. Configuration
and internal errors never publish a registration-failure report.

## Manifest, provenance and unit check

`manifest.json` is published before `result.json` (the completion marker). It
holds input file names, sizes and SHA-256, the command line with path arguments
normalized to base names (`BASENAME_ONLY`, not the verbatim arguments), the seeds,
software versions, the `OMP_NUM_THREADS` setting (not proof of single-threaded
execution) and no timestamps, absolute paths or ground truth. The scan generation
seed is `null` / `NOT_DECLARED`. `result.json` repeats the input identities and
adds `cad_validation`, `versions`, effective `parameters`, the registration
working-cloud accounting and the SPEC §8.5 classification.

The optional configuration blocks are `units.on_suspected_mismatch` (`WARN` default,
`ABORT`) and `outlier_diagnostics.radius_mm`. The unit check compares scan and CAD
bounding-box diagonals against the bound sqrt(3) for a noise-free scan that is a
subset of the CAD geometry; it is one-sided and can be triggered by noise,
clutter, outliers or real changes, while a small ratio proves nothing. Nothing is
rescaled. Outlier diagnostics (`d > radius`, unsigned distance, evaluated valid
points) are non-authoritative and change no other result.

## Configuration (`schema_version` 1)

JSON, strictly validated. A missing field, an unknown field, a duplicate key, a
wrong type, a non-finite or out-of-range number, a count that is not written as
a non-negative integer, and an unsupported `schema_version` are errors that name
the field path (and the line and column for syntax errors). Nesting deeper than
32 levels is rejected. There are no defaults for scientific values; the only
optional fields are marked below. `data/configs/package_demo_candidate.json` is
a complete example: the declared configuration of the semiconductor-package
demonstration with the sampling-aware candidate registration policy
(`docs/package_inspection_demo.md`). It is an example of one validated
configuration, not a recommended default; it was generated from the
demonstration's parameters and a test requires that it still equals them.

| Field | Type, unit | Meaning |
|---|---|---|
| `schema_version` | integer | must be 1 |
| `component_id` | string | identifier shown in the report |
| `units.cad` | `mm`, `cm`, `m`, `um`, `in` | CAD unit; **optional**, absent means mm (SPEC §4.1) |
| `units.scan` | same | scan unit, always explicit (SPEC §4.2) |
| `scan_source` | `REAL` or `SYNTHETIC` | declared provenance of the scan; written to the `point_source` column and the report. It is never inferred from the file format. |
| `tolerance.t_minus_mm`, `t_plus_mm` | mm, finite, ≥ 0 | band `[-t_minus, +t_plus]` (SPEC §9.2); must be equal when the CAD selects `UNSIGNED_FALLBACK` |
| `roi.min_mm`, `roi.max_mm` | `[x, y, z]` mm | **optional** closed axis-aligned box in the CAD frame, `min ≤ max`; absent means the whole CAD surface (SPEC §9.4) |
| `defects.cluster_radius_mm` | mm, > 0 | neighbour radius (SPEC §9.3) |
| `defects.min_region_points` | integer ≥ 1 | minimum region support |
| `coverage.reference_sample_count`, `sampling_seed` | integer ≥ 1, integer | reference samples of SPEC §9.4 |
| `coverage.support_radius_mm`, `min_support_points`, `min_coverage_fraction` | mm > 0, integer ≥ 1, (0, 1] | support rule and minimum coverage |
| `cad_sampling.sample_count`, `seed` | integers | CAD reference cloud used by registration |
| `output.heatmap_range_mm` | mm, > 0 | heatmap colour range; not a tolerance (SPEC §18.3) |
| `registration.method` | `eigen_point_to_point`, `open3d_point_to_point`, `open3d_point_to_plane`, `eigen_trimmed_point_to_point` | explicit local refinement method |
| `registration.voxel_size_mm`, `ransac_seed` | mm > 0, 32-bit integer | one voxel size for preprocessing and global stage |
| `registration.preprocessing.*` | | `normal_radius_factor`, `normal_max_nn`, `fpfh_radius_factor`, `fpfh_max_nn`, `min_downsampled_points`, `rank_relative_tolerance`, `rank_absolute_tolerance`, `orientation_ambiguity_abs_cos`; optional `normal_radius_override_mm`, `fpfh_radius_override_mm`, `max_unsupported_exclusion_fraction` in [0, 1) (SPEC §8.1; presence enables) |
| `registration.global.*` | | `ransac_distance_factor`, `evaluation_distance_factor`, `edge_length_similarity`, `sample_size`, `max_iterations`, `confidence`, `min_mutual_correspondences`, `min_geometric_correspondences`, `min_fitness`, `max_inlier_rmse_mm`, `kabsch{tau_rel, tau_abs, rotation_tolerance}`; optional `ransac_distance_override_mm`, `evaluation_distance_override_mm` |
| `registration.icp.*` | | `correspondence{max_distance_mm, min_correspondences}`, `kabsch{...}`, `max_iterations`, `rotation_threshold_rad`, `translation_threshold_mm`, `min_fitness`, `max_inlier_rmse_mm`, `rmse_increase_tolerance_mm`, `max_translation_from_initial_mm`, `max_rotation_from_initial_rad` |
| `registration.trimmed` | object | `retained_fraction` in (0, 1], `min_retained_correspondences`; required for, and only accepted with, `eigen_trimmed_point_to_point` |
| `registration.point_to_plane` | object | `target_normals{radius_mm, max_nn, rank_relative_tolerance, rank_absolute_tolerance}`, `observability{tau_rel, tau_abs}`; required for, and only accepted with, `open3d_point_to_plane` |
| `units.on_suspected_mismatch` | `WARN` or `ABORT` | **optional**; absent means `WARN` |
| `outlier_diagnostics.radius_mm` | mm, finite, > 0 | **optional**; absent means the diagnostics are not configured (`NOT_CONFIGURED`, SPEC §11.5) |

The registration components validate the ranges of their own parameters; a
rejection is reported as a configuration error (exit 2). The numerical
coordinate scale of SPEC §8.3 is derived from the registration inputs and is not
a field.

## Scan formats

Point clouds only. The pre-check described in SPEC §4.2 runs before Open3D.

| Format | Supported | Rejected explicitly |
|---|---|---|
| PLY | ASCII, binary little/big endian; one `vertex` element of scalar properties including float `x`, `y`, `z`; extra scalar properties | any other element (for example faces), list properties, missing `x`/`y`/`z`, declared count different from the payload, empty cloud |
| PCD | `DATA ascii` (coordinate size 4 or 8), `DATA binary` (coordinate size 4), fields `x y z` of type `F`, `COUNT 1`, `POINTS = WIDTH × HEIGHT` | `binary_compressed`, binary 8-byte coordinates, other `COUNT`, missing fields, count mismatch |

Known limitations: Open3D 0.19.0 rejects an ASCII PLY containing `inf` (use a
binary PLY or a PCD file); it reports failures as a boolean, so a backend
failure has no byte offset or line; the backend's RPly library may write its own
message to standard error; binary float32 files carry float precision.

## Point accounting and provenance

Every point of the file is an input point, in file order, including points with
non-finite coordinates. Units are converted to mm (non-finite values pass
through; an overflow is an error). The registration stage rejects non-finite
coordinates, so it receives a registration-only copy that holds the finite
points; the original scan keeps every point and index for the deviation,
tolerance, defect, coverage, verdict and report stages
(`input_points = excluded_non_finite + excluded_outside_roi + evaluated`). The
number excluded from the registration copy is printed, stored in the workflow
outcome and reported as a warning. `deviations.csv` has one row per input point.

## Reproducibility

`scripts/run_inspect_reproducibility.sh` runs cases A, C and E twice each with
`OMP_NUM_THREADS=1` and compares every artifact byte for byte. Byte identity is
verified under those conditions, not guaranteed unconditionally: with the default
thread count, 2 of 14 repeated runs of one input gave a different registration
(SPEC §22).

Verified through the command: unit-mismatch `WARN` (report published with the suspicion recorded) and `ABORT` (exit 2, nothing published); enabling `outlier_diagnostics` changes no measurement, ledger, defect, coverage or verdict output (verified on a fixed registration, at the model level); scenario F is rejected by registration (exit 5, diagnostics `UNAVAILABLE_REGISTRATION_FAILED`).
