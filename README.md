# Scan-to-CAD Metrology

Automated scan-to-CAD inspection for 3D point clouds: rigid registration of a scan to an STL
reference, point-to-surface deviation measurement, tolerance evaluation, defect and coverage
assessment, and a rule-based verdict with machine-readable and human-readable reports.

The implementation is C++17 (double precision throughout) on Open3D 0.19.0 and Eigen. Registration
combines FPFH features, RANSAC global alignment and ICP refinement, with a custom Eigen
point-to-point ICP (Kabsch/SVD) alongside Open3D ICP variants. Surface deviation, tolerance
classification, defect grouping, coverage and verdicts are project-owned code.

**Status.** A production-oriented, scientifically validated software prototype, evaluated on
**synthetic data only**. It makes no claim of physical-scanner validation, certified dimensional
accuracy, universal registration robustness, real-time performance or industrial production
readiness. [`SPEC.md`](SPEC.md) is the authoritative specification; section references (SPEC §n)
below point into it.

## Contents

1. [Problem and motivation](#1-problem-and-motivation)
2. [Inputs and outputs](#2-inputs-and-outputs)
3. [System workflow](#3-system-workflow)
4. [Algorithms](#4-algorithms)
5. [Registration components](#5-registration-components)
6. [Deviation, tolerance, coverage and verdicts](#6-deviation-tolerance-coverage-and-verdicts)
7. [Semiconductor package demonstration](#7-semiconductor-package-demonstration)
8. [Scientific validation](#8-scientific-validation)
9. [Performance and memory](#9-performance-and-memory)
10. [Build](#10-build)
11. [Quick start](#11-quick-start)
12. [The `inspect` command](#12-the-inspect-command)
13. [Output artifacts](#13-output-artifacts)
14. [Testing and reproducibility](#14-testing-and-reproducibility)
15. [Repository structure](#15-repository-structure)
16. [Known limitations](#16-known-limitations)
17. [Documentation](#17-documentation)

## 1. Problem and motivation

Dimensional inspection of a manufactured part compares a measured surface against its nominal CAD
geometry. With a 3D scan, three questions follow each other: where is the part relative to the CAD
frame (registration), how far does each measured point lie from the nominal surface (deviation), and
is the part acceptable given a tolerance band and enough observed surface (verdict).

The difficulty is that these steps interact. A registration error is indistinguishable from a
deviation: a rigid misalignment of the order of the tolerance changes which points are out of
tolerance, and an ICP fit can absorb part of a genuine defect into the pose. A pipeline that only
reports a number therefore needs to state what it could not establish. This project is built around
that requirement:

- every input point receives exactly one recorded disposition (SPEC §11);
- a registration that does not succeed produces no verdict, never a PASS or FAIL (SPEC §8.5);
- signed deviation is used only when the CAD mesh and a numerical sign check support it, otherwise
  the output is explicitly labelled `UNSIGNED_FALLBACK` (SPEC §7);
- insufficient surface coverage and unresolved measurements block a PASS (SPEC §9.5);
- registration acceptance is reported separately from the quality of the resulting alignment.

## 2. Inputs and outputs

| Input | Format |
|---|---|
| CAD reference | STL, ASCII or binary; units mm by default, `mm`, `cm`, `m`, `um`, `in` configurable (SPEC §4.1) |
| Scan | PLY (ASCII or binary, one `vertex` element) or PCD (`DATA ascii`, or `DATA binary` with 4-byte coordinates); scan unit always declared (SPEC §4.2) |
| Configuration | JSON, `schema_version` 1, strictly validated: units, tolerance band, ROI, defect grouping, coverage, registration parameters, output options. Scientific values have no defaults (SPEC §4.3) |

Output artifacts (`deviations.csv`, `heatmap.ply`, `report.html`, `manifest.json`, `result.json`) are
described in [section 13](#13-output-artifacts). Scan and configuration details, including rejected
file variants, are in [`docs/inspection_command.md`](docs/inspection_command.md).

Conventions (SPEC §2): right-handed frames, column vectors, `p' = R p + t`, millimetres in all data
and outputs, radians internally. `T_scan_to_cad` maps scan points into the CAD frame; in registration
the scan is the source and the CAD reference the target.

## 3. System workflow

```
CAD STL  ──► load, validate mesh, select deviation mode, sample reference points
                                   │
Scan PLY/PCD ──────────────────────┤
                                   ▼
              registration: voxel downsample ► normals ► FPFH ► RANSAC ► ICP
                                   │  status ≠ SUCCESS ► verdict null (exit 5)
                                   ▼
              deviation: closest-point distance per point (signed where eligible)
                                   ▼
              inspection: ROI, tolerance classes, defect regions, coverage, verdict
                                   ▼
              report: deviations.csv, heatmap.ply, report.html, manifest.json, result.json
```

Synthetic data follows a separate path: the `simulate` subcommand and the validation executables
generate scans and keep ground truth in separate files. The inspection path (`registration`,
`deviation`, `inspection`, `report`, `inspect`) includes no simulator header and reads no ground
truth (SPEC §10.4); this is checked by `structure_tests`.

## 4. Algorithms

**Rigid estimation (SPEC §8.3).** For matched points, source and target are centred and the
cross-covariance `H = Σ (p_i − p̄)(q_i − q̄)ᵀ` is decomposed as `H = U Σ Vᵀ`. The rotation is
`R = V diag(1, 1, det(V Uᵀ)) Uᵀ` and `t = q̄ − R p̄`, so `det R = +1` is enforced. Fewer than three
non-collinear correspondences, or a centred source of rank below 2 (`σ₂ ≤ τ_rel σ₁` or
`σ₁ ≤ τ_abs s`), is reported as `ESTIMATOR_DEGENERATE`. Planar non-collinear configurations have
`σ₃ ≈ 0` and are accepted. Thresholds are configuration values.

**Registration pipeline (SPEC §8.1).** Voxel downsampling at size `v`, normal and FPFH radii tied to
`v`, RANSAC on feature correspondences with the scan as source and the CAD samples as target, then
ICP refinement on the full-resolution scan.

**Status model (SPEC §8.5).** `SUCCESS` requires the ICP stopping rule, the final fitness floor, the
inlier-RMSE bound and finite values. All other outcomes (`NO_FEATURE_CORRESPONDENCES`,
`NO_RANSAC_CONSENSUS`, `ESTIMATOR_DEGENERATE`, `ICP_NOT_CONVERGED`, `ICP_QUALITY_FAILED`,
`ICP_DIVERGED`, `NON_FINITE`) are failures that yield `verdict: null`. Convergence to the globally
correct pose is not guaranteed (SPEC §8.6).

**Deviation (SPEC §7, §9.1).** Each aligned point is matched to its closest CAD triangle; the
magnitude is the double-precision point-to-triangle distance. In `SIGNED` mode the sign is
`sign((p − c) · n)`, with `c` the closest point and `n` the angle-weighted pseudonormal of the
feature containing `c`. `SIGNED` requires a watertight, manifold, consistently outward-oriented,
non-self-intersecting single-shell mesh and a numerical sign check on probe points; otherwise the
mode is `UNSIGNED_FALLBACK`. Candidate triangles are selected with Float32 queries in the Open3D
adapter, which is a documented limitation near ties (SPEC §6.10).

**Point accounting (SPEC §11).** `input_points = excluded_non_finite + excluded_outside_roi +
evaluated`. No point is removed because of the size of its deviation; outlier diagnostics are
non-authoritative and change no other result.

## 5. Registration components

| Component | Implementation |
|---|---|
| Custom point-to-point ICP | Eigen, Kabsch/SVD per iteration; correspondences from the adapter KD-tree with a maximum distance; stops when rotation and translation increments are both below their thresholds (logical AND) or at the iteration limit; records per-iteration increments and RMSE (`src/registration/icp_eigen.cpp`, `kabsch.cpp`) |
| Trimmed ICP | Eigen, retains a configured fraction of the closest correspondences (`icp_trimmed.cpp`) |
| Open3D ICP | Point-to-point and point-to-plane, through `adapters/` (`icp_open3d.cpp`) |
| Global registration | Open3D voxel downsampling, normals, FPFH and RANSAC, wrapped with explicit status classification (`preprocessing.cpp`, `ransac_global.cpp`, `auto_registration.cpp`) |

The local method is selected explicitly in the configuration (`registration.method`). Only `adapters/`
includes Open3D headers; Eigen types and plain arrays cross that boundary.

The custom ICP is compared with Open3D point-to-point ICP under a fixed-iteration protocol (SPEC §8.4)
in `tests/registration/test_icp_open3d.cpp`, with fixture-specific tolerances documented in the test
source. In the benchmark on clean synthetic inputs the two gave the same median whole-part
displacement (0.061 mm, 8 runs each); the study has two replicates per cell and fixture and
establishes no ranking (`docs/registration_evaluation.md` §6.2).

## 6. Deviation, tolerance, coverage and verdicts

- **Tolerance (SPEC §9.2).** A two-sided band `[−t_minus, +t_plus]` in mm, inclusive, compared exactly
  in double precision with no guard band. Points with an unusable sign are classified conservatively;
  `Indeterminate`, `query_failed` and non-finite points are never counted as compliant.
- **Defects (SPEC §9.3).** Out-of-tolerance points are grouped by single linkage on their closest CAD
  correspondences within a configured radius. A group is accepted as a defect region from a
  configured minimum point count; smaller groups stay in the ledger as isolated or undersupported
  exceedances and are never labelled noise.
- **Coverage (SPEC §9.4).** The area-weighted fraction of reference samples on the required surface
  with at least `N` evaluated points within radius `r`. It is a sampling-based estimate, not verified
  scanner visibility.
- **Verdicts (SPEC §9.5), in order of precedence:** registration failure (`null`), `INSUFFICIENT
  COVERAGE`, `FAIL`, `INCONCLUSIVE`, `PASS`. Any out-of-tolerance, query-failed or indeterminate
  evaluated point blocks `PASS`. Diagnostic reasons are retained whatever the verdict.

| Exit code | Meaning |
|---|---|
| 0 | PASS |
| 2 | input or configuration error |
| 3 | FAIL |
| 4 | INSUFFICIENT COVERAGE |
| 5 | registration failure (`verdict` is `null`) |
| 6 | internal error |
| 7 | INCONCLUSIVE |

### Registration acceptance is not metrological suitability

`SUCCESS` means the configured quality gates were met (fitness, inlier RMSE, finiteness, stopping
rule). It does not mean the pose is correct to within the tolerance. The evidence shows why the two
must be kept apart:

- ICP can absorb a large-area deviation into the pose. In the package demonstration, case G is
  accepted but its pose is 0.104 mm from the truth against a 0.10 mm tolerance; its FAIL verdict
  agrees with the reference, but the measured peak deviation is 0.153 mm instead of 0.246 mm.
- Wrong-corner and 90° initializations converged to incorrect minima in 8 of 8 stress runs and were
  accepted by the fitness and RMSE gates in all 8 (`docs/package_policy_evaluation.md` §3).
- Symmetric parts can be registered to a symmetry-equivalent pose: the surface deviations are right,
  the physical location is not. In the box regression, 5 of 6 accepted poses were symmetry-equivalent.
- A distance change caused by misregistration equals the normal displacement; shifts above the
  tolerance produced false FAIL verdicts and a 0.15 mm shift turned a non-compliant bump into PASS in
  all five seeds (`docs/registration_metrology_validation.md`).

`inspect` reports registration quality metrics, but it has no ground truth and cannot measure pose
error. Pose error is available only in synthetic validation runs.

## 7. Semiconductor package demonstration

An illustrative, simplified moulded package body inspired by PLCC/QFP outlines: 20 × 14 × 4 mm with
one bevelled corner (10 vertices, 16 triangles), fixture
[`data/fixtures/package_plcc_like_20x14x4.stl`](data/fixtures/package_plcc_like_20x14x4.stl). It is
not a manufacturer specification. Tolerance ±0.10 mm, noise σ 0.012 mm and all other parameters are
illustrative, not manufacturing specifications. Scans carry 36000 points and include the bottom face,
which is optimistic for registration.

Seven cases share one geometry, pose and seed set (`docs/package_inspection_demo.md` §3, §11). Results
with the sampling-aware candidate registration policy, the configuration in
[`data/configs/package_demo_candidate.json`](data/configs/package_demo_candidate.json):

| Case | Condition | Registration | Pose error (max displacement) | Operational verdict |
|---|---|---|---|---|
| A | defect-free | accepted | 0.0040 mm | PASS |
| B | dent −0.04 mm (0.4 × tolerance) | accepted | 0.0048 mm | PASS |
| C | dent −0.20 mm | accepted | 0.0049 mm | FAIL, 1 inward region, 107 points |
| D | bump +0.20 mm | accepted | 0.0041 mm | FAIL, 1 outward region, 107 points |
| E | partial view | rejected (12 mutual correspondences) | not measurable | `null` |
| F | 2 % outliers | rejected (final ICP RMSE above bound) | not measurable | `null` |
| G | large-area recess −0.20 mm | accepted | **0.104 mm (above tolerance)** | FAIL, pose absorbed part of the recess |

Cases A to D agree with the separately stored supplied-alignment references and meet the 0.05 mm
pose-error budget. E and F are rejected and reported as failures, as intended. G is accepted by the
pipeline but is not metrologically suitable.

With the earlier acceptance policy, only 2 of the 7 automatic registrations were accepted (B and C);
A, D, E, F and G were rejected, including the defect-free case A. This outcome and its diagnosis are
kept in the documentation. The candidate criterion is exploratory and sampling-aware, not a universal
accuracy guarantee; it was evaluated on 52 diagnostic runs, which is not a statistically meaningful
sample. The demonstration does not compute flatness, warpage or coplanarity. See
[`docs/package_inspection_demo.md`](docs/package_inspection_demo.md) and
[`docs/package_policy_evaluation.md`](docs/package_policy_evaluation.md).

## 8. Scientific validation

All evidence is synthetic: two small planar fixtures (a 40 × 25 × 10 mm box and an L-prism), simulated
scans, small run counts, and experiment parameters rather than manufacturing specifications.
`docs/validation_summary.md` indexes the studies and lists what is and is not verified.

| Topic | Observation | Source |
|---|---|---|
| Deviation accuracy, true alignment supplied | Agrees with the analytic box distance to round-off: largest signed residual 7.1e-15 mm in five cases (bound 8.9e-13 mm). Near ties the Float32 candidate selection reached 5.5e-9 mm in 3 of 7.25 M points | `docs/deviation_validation.md` §2; `docs/validation_summary.md` |
| Verdict fixtures | PASS, FAIL (outward and inward), INSUFFICIENT COVERAGE, INCONCLUSIVE and registration failure each reproduced in six controlled cases; `INCONCLUSIVE` is exercised with a supplied alignment, not by a command-level run | `docs/inspection_validation.md` §2 |
| Noise | Signed error equals the injected noise (RMS equals σ, bias below 1 % of σ); noise of about a third of the tolerance removes PASS | `docs/scan_quality_validation.md` (330 runs, 66 cells, five seeds per cell) |
| Defect detection | A region needs at least 25 exceedance points (configured); cells with about 20 or fewer gave no region and were INCONCLUSIVE, never PASS. No minimum detectable defect size is claimed | `docs/scan_quality_validation.md` §2.3, §2.9 |
| Outliers | Any outlier fraction of 0.001 or more removed PASS | `docs/scan_quality_validation.md` §2.6 |
| Automatic registration, clean inputs | 10 of 10 geometric successes (7 true pose, 3 symmetry-equivalent); accepted whole-part displacement median 0.045 mm, maximum 0.079 mm | `docs/registration_evaluation.md` §6.1 |
| Registration failure handling | All 51 non-successes among 84 boundary runs were explicit rejections; no incorrect acceptance was observed | `docs/registration_evaluation.md` §6.3 |
| Defect absorption by ICP | Started from the true alignment, ICP absorbed up to 1.5 % of localized defect peaks, 3.5–6.0 % of distributed Gaussian defects and 46–48 % of a face-wide 0.24 mm displacement | `docs/registration_metrology_validation.md` §2.3 |
| Wrong-corner stress tests | 8 of 8 wrong-minimum ICP results accepted by the existing gates, 0 of 8 by the candidate criterion | `docs/package_policy_evaluation.md` §3 |

Not qualified: **no automatic-registration operating envelope**. The screening rule was met by 0 of the
6 intended-condition cells (SPEC §16.4), and acceptance changed with small input changes such as noise
of 0.005 mm. These figures are observations, not performance guarantees, and no empirical threshold is
enforced (SPEC §16.3).

## 9. Performance and memory

Measured on the final committed source, Release build (`-O3 -DNDEBUG`), `inspect` on package case A
([`docs/final_system_verification.md`](docs/final_system_verification.md) §7).

| Condition | Value |
|---|---|
| Machine | WSL2 Linux, 16 logical CPUs, about 7.6 GiB RAM |
| Compiler / libraries | GCC 15.2.0, Open3D 0.19.0 prebuilt |
| Threads | `OMP_NUM_THREADS=1` (one thread setting measured) |
| Workload | 36000 scan points; CAD of 16 triangles sampled to 36000 reference points; 842 points after registration downsampling; 114 ICP iterations; 5000 coverage reference samples |
| Method | `/usr/bin/time -v`; one warm-up and three measured runs |

| Metric | Median of 3 | Range |
|---|---|---|
| Wall time | 4.57 s | 4.29 – 4.57 s |
| User time | 4.48 s | 4.23 – 4.51 s |
| System time | 0.08 s | 0.07 – 0.10 s |
| Peak resident memory | 75560 KiB (about 74 MiB) | 75284 – 75564 KiB |

The same case took 48.3 s with the unoptimized default build (two runs). These are measurements of one
workload on one machine and one thread setting. They are not real-time, throughput or scaling claims.
The command exposes no per-component timing. An earlier unoptimized scalability study found per-point
components growing close to linearly (320000 points: 4.2 s unsigned deviation, 9.7 s report model,
381 MB); it was not repeated with an optimized build (`docs/validation_summary.md`).

## 10. Build

**Prerequisites**

- C++17 compiler (GCC 15.2.0 used) and CMake 3.18 or newer
- Open3D 0.19.0 prebuilt, cxx11-abi, found through `CMAKE_PREFIX_PATH`
- Eigen 3.4.90 headers, taken from the Open3D installation in the verified builds (SPEC §24 D3)
- GoogleTest (build requirement for the test targets; 1.17.0 used)
- Optional: Python 3, standard library only, for artifact checks and plotting scripts

CPU only. No network, GPU or GUI is used at run time. At run time the binary needs the Open3D shared
library and the dependencies it pulls in.

```
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=<OPEN3D_PREFIX>
cmake --build build-release -j4
```

Without `CMAKE_BUILD_TYPE` the build has no optimization flags and records `build_type` as `null` in
the manifest. Verified clean builds of the final source: default 168.6 s and Release 238.3 s at `-j4`,
both with 0 compiler warnings. Build outputs are git-ignored.

## 11. Quick start

The demonstration scans are generated, not tracked: `results/` is git-ignored. From the repository
root, after building, generate the seven demonstration cases (single-thread, with artifact
cross-checks and a byte-for-byte repeat check; the output directory must not exist):

```
scripts/run_package_demo.sh build-release/package_demo results/package_demo_candidate candidate
```

Then inspect the generated defect-free and dented scans through the production command:

```
export OMP_NUM_THREADS=1
mkdir -p out/A out/C
build-release/scan-to-cad-metrology inspect \
    --cad data/fixtures/package_plcc_like_20x14x4.stl \
    --scan results/package_demo_candidate/A_defect_free/input/scan_original.ply \
    --config data/configs/package_demo_candidate.json --out-dir out/A        # exit 0, PASS
build-release/scan-to-cad-metrology inspect \
    --cad data/fixtures/package_plcc_like_20x14x4.stl \
    --scan results/package_demo_candidate/C_deep_dent/input/scan_original.ply \
    --config data/configs/package_demo_candidate.json --out-dir out/C        # exit 3, FAIL
python3 -I scripts/check_inspection_artifacts.py out/A
```

Open `out/A/report.html` in a browser for the human-readable report. Expected outcomes are those of
[section 7](#7-semiconductor-package-demonstration) and `docs/final_system_verification.md` §6
(case A: 36000 = 0 + 13634 + 22366; case C: 36000 = 0 + 13630 + 22370).

Other documented generation commands:

| Purpose | Command |
|---|---|
| Synthetic scan of the box fixture with a defect, noise and outliers | `scripts/run_simulate_demo.sh build-release/scan-to-cad-metrology results/simulate_demo` |
| Deviation validation against the analytic box distance | `scripts/run_deviation_validation.sh build-release/deviation_validation results/deviation_validation` |
| Six verdict fixtures | `scripts/run_inspection_validation.sh build-release/inspection_validation results/inspection_validation` |

The full list of study commands is in `docs/validation_summary.md`.

## 12. The `inspect` command

```
scan-to-cad-metrology inspect --cad <file.stl> --scan <file.ply|file.pcd>
                              --config <file.json> --out-dir <directory>
scan-to-cad-metrology inspect --help
```

All four flags are required. The output directory must exist and must not already contain any of the
five artifacts; existing files are never overwritten. Exit codes are listed in
[section 6](#6-deviation-tolerance-coverage-and-verdicts). The configuration schema, scan format rules
and unit-mismatch handling are documented in [`docs/inspection_command.md`](docs/inspection_command.md).

[`data/configs/package_demo_candidate.json`](data/configs/package_demo_candidate.json) is the declared
configuration of the package demonstration, scaled to a 20 × 14 × 4 mm part. It is an example of one
validated configuration, not a recommended default. Registration parameters, tolerance and coverage
settings must be chosen for the part being inspected.

The same executable provides `simulate` for deterministic synthetic scan generation with separately
recorded ground truth (`scan-to-cad-metrology simulate --help`).

## 13. Output artifacts

| Artifact | Purpose |
|---|---|
| `result.json` | Verdict (or `null`), transform, registration status and metrics, deviation mode and statistics, point ledger, coverage, defect regions, effective parameters, versions. Published last; the completion marker |
| `deviations.csv` | One row per input point with its disposition, aligned CAD-frame coordinates, deviation and tolerance classification |
| `heatmap.ply` | Evaluated points in CAD-aligned coordinates, coloured by deviation over a configured display range (not a tolerance) |
| `report.html` | Self-contained report with the deviation mode, verdict and reasons; generated for every verdict and every registration failure |
| `manifest.json` | Input file names, sizes and SHA-256, normalized command line, seeds, software versions, build type, `OMP_NUM_THREADS`; no timestamps, absolute paths or ground truth |

A registration failure publishes only `report.html`, `manifest.json` and `result.json`. For case A
the output sizes are 10.8 MB (`deviations.csv`), 1.5 MB (`heatmap.ply`), about 15 kB each for
`report.html` and `result.json`, and 2.1 kB for `manifest.json`. Formats are specified in SPEC §18.

## 14. Testing and reproducibility

```
cd build-release && ctest --output-on-failure
```

At the verification of the final source, both the default and Release builds passed all 15 CTest
targets and 745 GoogleTest cases with none failed or skipped in the Release run (Release test time
22.8 s; default build 207.5 s). The skipped-case count of the default build was not enumerated
separately. Labels in use are `unit`, `integration` and `validation`. Tests cover transforms, Kabsch
degeneracy, ICP, the registration status mapping, deviation, tolerance, verdict precedence, the point
ledger, output formats, module separation (`tests/structure`) and the command. Tests are
deterministic: fixed seeds, no `std::random_device` for reported results, and numerical-invariant
checks (orthonormality, `det R = +1`, `T · T⁻¹ ≈ I`, ledger equality). Numerical test bounds (SPEC
§15.1) and manufacturing tolerances are separate domains with no shared constants.

**Single-thread reproducibility.** Byte-identical artifacts are verified only with
`OMP_NUM_THREADS=1`, the same inputs, configuration, binary and machine. With the default thread
count, the same command and input gave a different registration in 2 of 14 runs; with
`OMP_NUM_THREADS=1` all 14 were byte-identical (SPEC §22). The variation arises before ICP in code the
project does not parallelize itself and was not isolated further. This multithreading limitation is
retained: multi-thread results should not be assumed reproducible. For package cases A, C and E, the
default and Release builds produced byte-identical `deviations.csv`, `heatmap.ply`, `report.html` and
`result.json`; only `manifest.json` differs, by the recorded build type. That is an observation for
those three single-thread cases, not a guarantee across build types.

```
scripts/run_inspect_reproducibility.sh build-release/scan-to-cad-metrology
```

This runs cases A, C and E twice, checks exit codes, artifact consistency, input hashes against
`sha256sum` and the ledger identity, and compares artifacts byte for byte. It reads the generated
demonstration inputs from [section 11](#11-quick-start).

## 15. Repository structure

```
SPEC.md             authoritative specification
CMakeLists.txt      build and CTest registration
src/, include/      modules: core, io, cad, sim, registration, deviation, inspection,
                    report, cli, validation
adapters/           the only code that includes Open3D headers
apps/               validation and demonstration executables
tests/              GoogleTest sources, one directory per module
data/               fixtures (STL) and the example inspection configuration
scripts/            run scripts; Python 3 checks and plotting (standard library only)
docs/               validation reports, command reference, figures
```

## 16. Known limitations

- Evidence is synthetic and limited to small planar fixtures. There is no physical scanner validation,
  no accuracy against a physical reference and no certified dimensional accuracy.
- No automatic-registration operating envelope is qualified. Acceptance is sensitive to small input
  changes, and partial views and outliers were not accepted in the evaluated package runs.
- Registration acceptance does not establish pose accuracy; absorbed poses and symmetry-equivalent
  poses can be accepted. `inspect` cannot measure pose error.
- Symmetric parts can be registered to a symmetry-equivalent pose that gives correct deviations at the
  wrong physical location.
- Byte-identical results hold only with `OMP_NUM_THREADS=1`; multithreaded runs can change the
  registration.
- Performance was measured for one case, one thread setting and one machine. It is not a real-time or
  throughput claim.
- The pipeline computes point-to-surface deviation, not flatness, warpage, coplanarity or other GD&T
  characteristics. Coverage is a sampling-based estimate, and the unit check is one-sided.
- Float32 candidate selection in the distance query is a documented limitation near ties.
- Open3D 0.19.0 rejects an ASCII PLY containing `inf`; use binary PLY or PCD.
- `INCONCLUSIVE` is not exercised by a command-level run; the outlier scenario (F) is rejected by
  registration, so outlier retention through deviation is verified at fixture level.
- The manifest input recheck detects modification during a run and is not an immutable snapshot.
- The documentation of every fixture tolerance and a build with the simulator excluded were not
  re-verified in the final verification (`docs/final_system_verification.md` §12).
- Scan and CAD inputs are limited to the formats in [section 2](#2-inputs-and-outputs); STEP, IGES,
  B-rep, GPU execution and a graphical interface are out of scope (SPEC §1.3).

## 17. Documentation

| Document | Content |
|---|---|
| [`SPEC.md`](SPEC.md) | Authoritative specification, acceptance criteria (§22), traceability (§23) |
| [`docs/final_system_verification.md`](docs/final_system_verification.md) | Build, test, command-level and performance verification of the final source |
| [`docs/inspection_command.md`](docs/inspection_command.md) | `inspect` contract: exit codes, configuration schema, scan formats, provenance |
| [`docs/validation_summary.md`](docs/validation_summary.md) | Index and synthesis of all validation studies and reproduction commands |
| [`docs/registration_evaluation.md`](docs/registration_evaluation.md) | Automatic registration, comparative ICP, robustness screening, runtime |
| [`docs/deviation_validation.md`](docs/deviation_validation.md) | Deviation accuracy against an analytic reference |
| [`docs/inspection_validation.md`](docs/inspection_validation.md) | Six controlled verdict fixtures |
| [`docs/scan_quality_validation.md`](docs/scan_quality_validation.md) | Noise, outliers, density, defect size and coverage |
| [`docs/registration_metrology_validation.md`](docs/registration_metrology_validation.md) | Alignment sensitivity and ICP defect absorption |
| [`docs/package_inspection_demo.md`](docs/package_inspection_demo.md) | Semiconductor package demonstration |
| [`docs/package_policy_evaluation.md`](docs/package_policy_evaluation.md) | Evaluation of the candidate registration acceptance policy |
| [`docs/registration_demonstrations.md`](docs/registration_demonstrations.md) | Earlier registration demonstration executables |
