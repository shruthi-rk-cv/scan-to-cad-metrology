# 3D Scan-to-CAD Inspection & Dimensional Metrology

![C++17](https://img.shields.io/badge/C%2B%2B-17-00599C?logo=cplusplus&logoColor=white)
![Open3D](https://img.shields.io/badge/Open3D-0.19.0-0A66C2)
![Eigen](https://img.shields.io/badge/Eigen-3-1F8FA8)
![CMake](https://img.shields.io/badge/CMake-%E2%89%A5%203.18-064F8C?logo=cmake&logoColor=white)
![GoogleTest](https://img.shields.io/badge/GoogleTest-CTest-4C6A8A)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

Dimensional inspection compares a measured surface with its nominal CAD geometry. This project does
it with **classical 3D computer vision and geometric inspection** in **C++17**: a point-cloud scan is
**rigidly registered** to an STL CAD reference, the **point-to-surface deviation** of the scan is
measured, and the result is evaluated against a **tolerance band** to produce defect regions, a
surface-coverage estimate and a rule-based verdict with machine-readable and human-readable reports.

Registration combines FPFH features, RANSAC global alignment and ICP refinement, with a custom Eigen
point-to-point ICP compared against the Open3D implementations. The pipeline is built to state what
it could not establish: a registration that is not accepted yields **no verdict**, and signed
deviation is used only when the CAD mesh qualifies for it. [`SPEC.md`](SPEC.md) is the authoritative
specification.

> [!IMPORTANT]
> **Synthetic validation only.** All evidence comes from simulated scans of small CAD fixtures. There
> is no physical-scanner validation, no certified dimensional accuracy and no qualified
> automatic-registration operating envelope. Details: [Limitations](#limitations).

## Demonstration: synthetic semiconductor package

An illustrative moulded package body, 20 × 14 × 4 mm with one bevelled corner
([`package_plcc_like_20x14x4.stl`](data/fixtures/package_plcc_like_20x14x4.stl), 16 triangles). It is
not a manufacturer specification. The tolerance (±0.10 mm), noise (σ 0.012 mm) and every other
parameter are **illustrative**, and the scans (36000 points) include the bottom face, which favours
registration. The figures are shown at full width because their axis labels and annotations are not
legible at half size.

### Before and after registration

![Case A scan before registration](docs/figures/demo/02_scan_unaligned.svg)

*Before: the simulated scan in its own frame, rotated and translated against the CAD body.*

![Case A scan after registration](docs/figures/demo/03_registered_overlay_case_A.svg)

*After (case A): the scan at the estimated pose `T_scan_to_cad`. Final inlier RMSE **0.0850 mm**;
maximum displacement against the simulated truth **0.0040 mm** (a validation-side check; `inspect`
has no access to ground truth).*

### Nominal part (PASS) and defective part (FAIL)

![Case A heatmap: PASS](docs/figures/demo/04_heatmap_case_A_nominal.svg)

*Nominal part, verdict **PASS**: 36000 input points = 0 non-finite + 13634 outside the region of
interest + 22366 evaluated, all within ±0.10 mm.*

![Case C heatmap: FAIL](docs/figures/demo/05_heatmap_case_C_inward_defect.svg)

*Part with a −0.20 mm dent, verdict **FAIL**: one inward defect region of 107 points among 22370
evaluated points.*

### Seven cases, sampling-aware (candidate) registration policy

| Case | Condition | Registration | Pose error (max displacement) | Verdict |
|---|---|---|---|---|
| A | defect-free | accepted | 0.0040 mm | **PASS** |
| B | dent −0.04 mm | accepted | 0.0048 mm | **PASS** |
| C | dent −0.20 mm | accepted | 0.0049 mm | **FAIL**, 1 inward region |
| D | bump +0.20 mm | accepted | 0.0041 mm | **FAIL**, 1 outward region |
| E | partial view | rejected (12 mutual correspondences) | not measurable | `null` |
| F | 2 % outliers | rejected (final ICP RMSE above bound) | not measurable | `null` |
| G | large-area recess −0.20 mm | accepted | **0.104 mm, above the 0.10 mm tolerance** | FAIL; the pose absorbed part of the recess ([figure](docs/figures/demo/06_case_G_registration_limitation.svg)) |

A to D agree with the separately stored supplied-alignment references; E and F are reported as
registration failures; G is accepted by the pipeline but **not metrologically suitable**. Original
policy results and details: [package inspection demonstration](docs/package_inspection_demo.md).

## Engineering highlights

| Verified result | Value |
|---|---|
| Test run (latest, commit `057db0e`) | **749** GoogleTest cases passed in each of the default and Release configurations, 0 failed, 0 skipped |
| CTest targets | **15 of 15** passed in both the default and the Release configuration |
| Inspection runtime | **4.57 s** median (range 4.29–4.57 s), 36000 scan points |
| Peak resident memory | about **74 MiB** (75560 KiB) |

The runtime and memory figures apply to **synthetic package case A** through `inspect`, in the
Release build on one tested CPU configuration (WSL2 Linux, 16 logical CPUs, about 7.6 GiB RAM) with
`OMP_NUM_THREADS=1`: median of three measured runs after one warm-up. They are not throughput,
scalability, real-time or production claims. The test counts are from the latest incremental-build
verification; the runtime and memory figures are from the earlier clean Release build. Record:
[final system verification](docs/final_system_verification.md).

## Inspection workflow

```mermaid
flowchart TD
    CAD[/"CAD reference (STL)"/] --> V["Mesh validation<br/>reference sampling<br/>SIGNED or UNSIGNED_FALLBACK"]
    SCAN[/"Scan (PLY or PCD)"/] --> PRE
    V --> PRE["Preprocessing<br/>voxel downsample, normals"]
    PRE --> FPFH["FPFH features"] --> RAN["RANSAC global registration"] --> ICP["ICP refinement"]
    ICP --> ACC{"Registration<br/>accepted?"}
    ACC -- "no (status other than SUCCESS)" --> FAIL["Registration failure<br/>verdict null, exit 5"]
    FAIL --> OUTF[/"report.html, manifest.json, result.json"/]
    ACC -- "yes" --> DEV["Surface deviation<br/>signed or unsigned"]
    DEV --> TOL["Tolerance classification"] --> DEF["Defect grouping"] --> COV["Coverage assessment"] --> VER{"Verdict"}
    VER --> OUT[/"deviations.csv, heatmap.ply, report.html,<br/>manifest.json, result.json"/]

    classDef input fill:#e7f1fb,stroke:#0a66c2,color:#10253f
    classDef proc fill:#e6f6fa,stroke:#1f8fa8,color:#10253f
    classDef decision fill:#eef0f3,stroke:#5b6675,color:#1c2430
    classDef output fill:#dbe7f5,stroke:#064f8c,color:#10253f
    classDef failure fill:#fde8e8,stroke:#c0392b,color:#4a1111
    class CAD,SCAN input
    class V,PRE,FPFH,RAN,ICP,DEV,TOL,DEF,COV proc
    class ACC,VER decision
    class OUT output
    class FAIL,OUTF failure
```

Inputs are a CAD STL and a scan (PLY, or PCD in the supported variants), with the configuration
(JSON, schema version 1) supplying tolerance band, region of interest, defect and coverage
parameters, which have no scientific defaults. The verdict is one of **PASS**, **FAIL**,
**INSUFFICIENT COVERAGE** or **INCONCLUSIVE** ([verdict rules](SPEC.md#95-verdicts)). Conventions:
right-handed frames, column vectors, `p' = R p + t`, millimetres in all data and outputs;
`T_scan_to_cad` maps scan points into the CAD frame ([conventions](SPEC.md#2-conventions)).

## Core technical capabilities

- **Registration.** FPFH features and RANSAC global alignment, then ICP refinement, with explicit
  acceptance criteria (fitness floor, inlier-RMSE bound, stopping rule, finite values) and a status
  model in which anything other than `SUCCESS` is a failure
  ([status handling](SPEC.md#85-registration-status-and-failure-handling)).
- **Custom ICP.** Point-to-point ICP in Eigen using Kabsch/SVD with reflection guard and degeneracy
  reporting ([estimation](SPEC.md#83-kabschsvd-estimation-and-degeneracy-handling)), compared with
  Open3D point-to-point and point-to-plane ICP under a fixed-iteration protocol
  ([comparison](SPEC.md#84-open3d-comparison)).
- **CAD mesh validation and deviation.** Watertightness, manifold, orientation, shell and
  self-intersection checks plus a numerical sign probe select `SIGNED` mode, otherwise the labelled
  `UNSIGNED_FALLBACK` ([mode selection](SPEC.md#7-cad-processing-and-deviation-mode-selection)).
  Open3D's `RaycastingScene` selects the candidate triangle in **Float32**; the closest point and
  distance are recomputed in **double precision with Eigen** on the original triangle, and near ties
  between coplanar triangles can still select the neighbour ([adapters](SPEC.md#610-adapters)).
- **Tolerance, defects and coverage.** Inclusive two-sided band in double precision, single-linkage
  defect-region grouping and an **area-weighted, sampling-based** coverage estimate
  ([tolerance](SPEC.md#92-tolerance-limits), [defects](SPEC.md#93-defects),
  [coverage](SPEC.md#94-coverage)).
- **Accounting and separation.** Every input point receives exactly one disposition (non-finite,
  outside the region of interest, or evaluated); deviation is measured only for evaluated points,
  and no deviation-based exclusion is applied ([point accounting](SPEC.md#11-point-disposition-and-counts)).
  The inspection path includes no simulator code and reads no ground truth
  ([separation rule](SPEC.md#104-separation-of-ground-truth)); `structure_tests` checks this.

## Architecture

A modular C++17 code base: `core` (transforms, status, no dependencies, no file I/O) underlies `cad`,
`io`, `registration`, `deviation`, `inspection` and `report`. Geometry and numerical computation use
Eigen types throughout. **Only `adapters/` includes Open3D headers** and only Eigen types and plain
arrays cross it. The `inspect` command composes the modules through a workflow library with no
algorithm of its own. Synthetic generation (`sim`) and the validation executables sit outside the
inspection path, which never links them. Results are published as structured artifacts with a
provenance manifest. Module and execution-order diagrams: [architecture](docs/architecture.md).

## Validation and experimental evidence

Observations from small synthetic fixtures (three to five runs per condition), not performance
guarantees. Cross-study summary and limits: [validation summary](docs/validation_summary.md).

| Topic | Finding | Source |
|---|---|---|
| Numerical deviation | With the true alignment supplied, signed deviations match the analytic box distance to round-off (largest residual 7.1e-15 mm over five cases). Float32 candidate selection near coplanar ties reached 5.5e-9 mm in 3 of 7,253,499 evaluated points. Numerical residuals, not physical accuracy | [deviation](docs/deviation_validation.md) §2; [scan quality](docs/scan_quality_validation.md) §2.8 |
| Automatic registration and failure handling | Clean inputs: 10 of 10 geometric successes (7 true pose, 3 symmetry-equivalent), median whole-part displacement 0.045 mm. Of 84 boundary runs, 33 were accepted (all geometrically correct) and 51 were explicit rejections. No operating envelope is qualified | [registration evaluation](docs/registration_evaluation.md) §6.1, §6.3, §6.5 |
| Custom Eigen ICP vs Open3D | On clean inputs both point-to-point implementations gave the same median displacement, 0.061 mm, over four runs per method (two fixtures, two replicates): agreement, not a ranking | [registration evaluation](docs/registration_evaluation.md) §6.2 |
| Tolerance-based inspection | Controlled fixtures reproduce PASS, FAIL (outward and inward), INSUFFICIENT COVERAGE, INCONCLUSIVE and registration failure (INCONCLUSIVE with a supplied alignment). Signed error equals injected noise (bias below 1 % of σ); noise near a third of the tolerance removes PASS | [inspection validation](docs/inspection_validation.md) §2; [scan quality](docs/scan_quality_validation.md) §2.2, §2.6 |
| Defect detection | A region needs 25 connected exceedance points (configured). Over 330 runs **no PASS was issued for a non-compliant reference** (0 of 205), but 68 of those 205 were INCONCLUSIVE or INSUFFICIENT COVERAGE: this is not a detection rate and no minimum detectable defect size is claimed | [scan quality](docs/scan_quality_validation.md) §2.3, §2.5 |
| Registration sensitivity | Distance changes by the normal component of a pose error. A −0.15 mm shift turned a non-compliant bump into PASS in 5 of 5 seeds; shifts above the tolerance gave false FAIL on a compliant part | [registration-metrology](docs/registration_metrology_validation.md) §2.2 |
| ICP defect absorption | Started at the true alignment, ICP absorbed up to 1.5 % of localized defect peaks, 3.5–6.0 % of distributed Gaussian defects and 46–48 % of the peak of a face-wide 0.5 mm displacement (a shift of about 0.25 mm that moved the unaffected faces by up to 0.26 mm) | [registration-metrology](docs/registration_metrology_validation.md) §2.3 |
| Candidate acceptance policy | *Original demonstration:* 5 of 7 cases accepted instead of 2 (A, D and G newly accepted). *Independent trials (24 runs, new seeds):* 15 accepted instead of 18, no gain. *Wrong-minimum stress (16 ICP runs):* original gates accepted 8 of 8 incorrect minima, the candidate criterion 0 of 8. The benefit is rejection of wrong minima, not higher acceptance | [policy evaluation](docs/package_policy_evaluation.md) §3, §4; [summary](docs/validation_summary.md) §6.2 |

**Registration acceptance, correct physical pose and metrological suitability are different
properties.** `SUCCESS` means the configured gates were met. It does not mean the pose is correct,
and a correct pose is not necessarily suitable for the tolerance:

| Case | Accepted | Physical pose | Suitable for the tolerance |
|---|---|---|---|
| Wrong-corner and 90° initializations, original gates | yes | wrong | no |
| Box, symmetry-equivalent alignments | yes | surface fit correct, location at a symmetric image | deviations and verdicts correct, defect localized at its image |
| Package case G | yes | correct corner, 0.104 mm from the truth | **no**: 1.04 tolerances |

`inspect` has no ground truth and cannot measure pose error; pose error exists only in synthetic
validation runs.

## Build and quick start

**Requirements.** C++17 compiler (GCC 15.2.0 in the final verification); CMake, minimum **3.18**
(`CMakeLists.txt`; **4.2.3** in the final verification); Open3D **0.19.0** prebuilt (cxx11-abi), found
through `CMAKE_PREFIX_PATH`, including its **bundled Eigen headers**, which the build requires;
GoogleTest for the test targets. Python 3 (standard library only) is optional. Execution is
**CPU-only** with no network or GUI.

```bash
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=<OPEN3D_PREFIX>
cmake --build build-release -j4
```

Without `CMAKE_BUILD_TYPE` the build has no optimization flags and `manifest.json` records
`build_type` as `null`. The historical clean builds reported zero warnings under their original
compiler flags. A later stricter warning assessment found 14 warnings: one genuine test lifetime
defect was corrected and 13 non-blocking warnings were retained. Build times and the warning history
are in [final system verification](docs/final_system_verification.md).

**Quick start.** The demonstration scans are generated, not tracked (`results/` is git-ignored). From
the repository root, generate the seven cases, then inspect two of them. The script runs
single-thread, cross-checks the artifacts and compares a repeated run; its output directory must not
exist.

```bash
scripts/run_package_demo.sh build-release/package_demo results/package_demo_candidate candidate
export OMP_NUM_THREADS=1
mkdir -p results/quickstart/A results/quickstart/C
build-release/scan-to-cad-metrology inspect --cad data/fixtures/package_plcc_like_20x14x4.stl \
    --scan results/package_demo_candidate/A_defect_free/input/scan_original.ply \
    --config data/configs/package_demo_candidate.json --out-dir results/quickstart/A   # exit 0, PASS
build-release/scan-to-cad-metrology inspect --cad data/fixtures/package_plcc_like_20x14x4.stl \
    --scan results/package_demo_candidate/C_deep_dent/input/scan_original.ply \
    --config data/configs/package_demo_candidate.json --out-dir results/quickstart/C   # exit 3, FAIL
python3 -I scripts/check_inspection_artifacts.py results/quickstart/A
```

Open `results/quickstart/A/report.html` for the inspection summary. Expected ledgers: case A
36000 = 0 + 13634 + 22366, case C 36000 = 0 + 13630 + 22370. All four flags are required and the
output directory must exist. Existing artifact names are rejected by a precheck before any work; this
is not a protection against concurrent writers. The configuration schema, scan format rules and
unit-mismatch handling are in the [`inspect` command reference](docs/inspection_command.md); the
package configuration is one validated example, not a recommended default. `simulate` generates
synthetic scans (`scan-to-cad-metrology simulate --help`); commands for the validation studies are in
[reproduction](docs/validation_summary.md#10-reproduction).

**Tests.** `cd build-release && ctest --output-on-failure`. Tests use fixed seeds and no
`std::random_device`, and check invariants numerically (orthonormality, `det R = +1`, `T · T⁻¹ ≈ I`,
ledger equality). Fixed seeds do not by themselves make execution deterministic: byte-identical
artifacts were verified with `OMP_NUM_THREADS=1` on the demonstration cases A, C and E, not under the
default thread setting, where 2 of 14 repeated runs of one input gave a different registration. A
single-thread setting is not a reproducibility guarantee for every input and configuration
([record](docs/final_system_verification.md#8-dependencies-and-reproducibility)).

## Output artifacts and verdicts

| Artifact | Content |
|---|---|
| `result.json` | Verdict (or `null`), transform, registration status and metrics, deviation mode and statistics, point accounting, coverage, defect regions, parameters, versions. Published last; the completion marker |
| `deviations.csv` | One row per input point: disposition, measurement status, aligned coordinates, deviation, tolerance classification |
| `heatmap.ply` | Evaluated points in CAD-aligned coordinates, coloured over a configured display range. **The display range is a visualization setting, not the inspection tolerance.** Absent when no vertex is eligible |
| `report.html` | Single-file HTML inspection summary (deviation mode, verdict and reasons) that links to the associated artifacts |
| `manifest.json` | Input names, sizes and SHA-256, normalized command line, seeds, software versions, build type, `OMP_NUM_THREADS`; no timestamps, absolute paths or ground truth |

Publication order: `deviations.csv`, `heatmap.ply`, `report.html`, `manifest.json`, `result.json`. A
registration failure publishes only `report.html`, `manifest.json` and `result.json`. Formats:
[output formats](SPEC.md#18-output-formats).

| Exit code | Outcome |
|---|---|
| 0 | PASS |
| 3 | FAIL |
| 4 | INSUFFICIENT COVERAGE |
| 7 | INCONCLUSIVE: unresolved measurements (for example out-of-tolerance points outside any accepted defect region) and no confirmed defect |
| 5 | registration failure; `verdict` is `null` |
| 2 | input or configuration error |
| 6 | internal error, including a failure to publish the artifacts |

Precedence: registration failure (no verdict), INSUFFICIENT COVERAGE, FAIL, INCONCLUSIVE, PASS. Any
out-of-tolerance, query-failed or indeterminate evaluated point blocks PASS.

## Limitations

- **Evidence scope.** Two small planar fixtures and one convex package body with simulated scans:
  no physical-scanner validation, no certified dimensional accuracy, and parameters that are
  experiment parameters rather than manufacturing specifications.
- **Registration.** No automatic-registration operating envelope is qualified; acceptance changed
  with small input changes. Acceptance does not establish the correct physical pose. Symmetric parts
  can be accepted at a symmetry-equivalent pose with the defect localized at its image, and ICP can
  absorb genuine surface deformation into the pose.
- **Measurement.** Point-to-surface deviation only: no flatness, warpage, coplanarity or other GD&T
  characteristic. Float32 candidate-triangle selection can pick a neighbouring triangle near ties.
  Coverage is a sampling-based estimate, not scanner visibility. The unit check is one-sided, and
  the input recheck in the manifest detects modification during a run; it is not a snapshot.
- **Inputs.** Open3D 0.19.0 rejects an ASCII PLY containing `inf` (use binary PLY or PCD). STEP, IGES
  and B-rep input, learned models, GPU execution and a graphical interface are out of scope.
- **Reproducibility and performance.** Byte-identical results were verified only single-threaded;
  performance was measured for one case, one thread setting and one machine.
- **Verification gaps.** INCONCLUSIVE is not exercised by a command-level run (the outlier scenario
  is rejected by registration), and a build with the simulator excluded from the inspection build
  was not performed ([record](docs/final_system_verification.md#12-known-limitations-and-remaining-risks)).

## Documentation

| Document | Description |
|---|---|
| [Specification](SPEC.md) | Authoritative requirements, acceptance criteria and traceability |
| [Architecture](docs/architecture.md) | Module structure and `inspect` execution order |
| [`inspect` command reference](docs/inspection_command.md) | Exit codes, configuration schema and scan formats |
| [Validation summary](docs/validation_summary.md) | Cross-study evidence, limits and reproduction commands |
| [Final system verification](docs/final_system_verification.md) | Build, test, command-level and runtime records |
| [Package demonstration](docs/package_inspection_demo.md) and [policy evaluation](docs/package_policy_evaluation.md) | Seven-case demonstration and candidate acceptance policy |
| [Registration evaluation](docs/registration_evaluation.md) and [registration-metrology experiments](docs/registration_metrology_validation.md) | Automatic registration, comparative ICP, alignment sensitivity and ICP defect absorption |
| [Deviation](docs/deviation_validation.md), [inspection](docs/inspection_validation.md) and [scan-quality](docs/scan_quality_validation.md) validation | Deviation accuracy, verdict fixtures, noise, outliers, density and coverage |

## License

The original source code, tests, scripts and documentation of this project are released under the
[MIT License](LICENSE). Open3D, Eigen and GoogleTest are external build dependencies. They are not
distributed in this repository and remain under their own licenses.
