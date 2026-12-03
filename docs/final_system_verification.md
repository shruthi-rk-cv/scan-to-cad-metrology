# Final system verification

Date of the clean-build verification: 2026-12-02 (sections 1 to 12, historical, at `24ca5b9` plus the
corrections noted in section 3). A later release-candidate verification at `057db0e` is recorded in
section 13. SPEC.md is authoritative; this document records the result of verifying the committed
application against it and references the existing evidence instead of repeating it. All evidence is synthetic (SPEC §16); nothing here is a physical-scanner accuracy
statement, a real-time claim or an industrial throughput qualification.

## 1. Repository baseline

| Item | Value |
|---|---|
| Verified baseline | `24ca5b9` ("complete inspection manifests, diagnostics and reproducibility") on `main` |
| Changes applied during verification | five include-only corrections (section 3), committed afterwards as `16b7c05`; the verified source is `24ca5b9` plus those corrections |
| Existing build directories | `build`, `build-tests`: identical cache settings, `CMAKE_BUILD_TYPE` empty (no optimization flags), preserved unmodified |
| Compiler | GCC 15.2.0 (`-std=gnu++17`) |
| CMake | 4.2.3 (project minimum 3.18) |
| Open3D | 0.19.0 prebuilt, cxx11-abi, located through `CMAKE_PREFIX_PATH` (not rebuilt) |
| Eigen | headers taken from the Open3D installation (3.4.90, `Open3D::3rdparty_eigen3`, SPEC §24 D3); system Eigen 3.4.0 is also present |
| GoogleTest | system package 1.17.0 |
| Resources | 16 logical CPUs, about 7.6 GiB RAM (WSL2); builds used `-j4` |

## 2. Build environment and exact commands

```
cmake -S . -B <BUILD_DIR> -DCMAKE_PREFIX_PATH=<OPEN3D_PREFIX>                              # unoptimized (as the existing directories)
cmake -S . -B <BUILD_DIR> -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=<OPEN3D_PREFIX>   # optimized: -O3 -DNDEBUG
cmake --build <BUILD_DIR> -j4
ctest --output-on-failure                                                                  # run inside <BUILD_DIR>
```

`<BUILD_DIR>` was a fresh directory outside the repository for each configuration;
`<OPEN3D_PREFIX>` is the installed Open3D 0.19.0 prefix. `CMakeLists.txt` is unchanged.

## 3. Clean build results

| Configuration | Configure exit | Build exit | Compiler warnings (original flags) | Build time (`-j4`) |
|---|---|---|---|---|
| default (no build type) | 0 | 0 | 0 | 168.6 s |
| Release (`-O3 -DNDEBUG`) | 0 | 0 | 0 | 238.3 s |

**Defect found and corrected (committed as `16b7c05`).** The first Release builds failed at link time (exit 2) with an
undefined reference to `Eigen::MatrixBase<...>::cross`. Cause: five translation units call
`Vector3d::cross` while including only `<Eigen/Core>` or relying on transitive includes; the
member is defined in `<Eigen/Geometry>`. The unoptimized build linked only because another
translation unit emitted the weak symbol; the optimizer inlines it away and the dependency became
visible. Correction: one `#include <Eigen/Geometry>` line in each of `src/cad/mesh_pseudonormals.cpp`,
`adapters/mesh_distance_query.cpp`, `tests/cad/test_closest_point_on_triangle.cpp`,
`tests/sim/test_scan_simulator.cpp` and `tests/validation/test_package_demo.cpp`. No logic, CMake,
threshold or assertion changed. Both configurations were then rebuilt from scratch on this
corrected source (`24ca5b9` plus the five corrections, as committed in `16b7c05`); the results
above are from those builds.

## 4. Complete test results

| | default (unoptimized) | Release |
|---|---|---|
| CTest targets | 15 | 15 |
| Passed / failed / not run | 15 / 0 / 0 | 15 / 0 / 0 |
| Individual GoogleTest cases | 745 | 745 (745 passed, 0 failed, 0 skipped) |
| Total test time | 207.5 s | 22.8 s |

Per-target case counts: deviation 33, core 84, cad 58, io 48, cli 32, sim 50, simulate_cli 37,
registration 169, validation 12, registration_demo 7, registration_benchmark 35, report 47,
inspection 69, structure 8, deviation_validation 56. Labels in use: `unit` (15), `integration` (4),
`validation` (1). Targets that need single-thread Open3D carry `OMP_NUM_THREADS=1` through their
CTest properties. No test was skipped, disabled or added; no assertion or numerical bound was
changed. No optional check was unavailable. The skipped-case count for the default configuration
was not enumerated separately (CTest reported all 15 targets passed; the case-level pass/skip
tally was taken from the Release run).

## 5. Specification acceptance status (SPEC §22, §23)

Legend: **V** implemented and verified; **VL** implemented and verified with documented
limitations; **NV** not verified in this pass; none of the items is not implemented.

| # | Requirement | Status | Implementation and evidence |
|---|---|---|---|
| 1 | Builds with existing Open3D configuration, no CMake change | V | Two clean builds above; `CMakeLists.txt` has no modification |
| 2 | Section 15.1 numerical tests pass, fixture tolerances documented | VL | `core_tests`, `deviation_tests`, `registration_tests` and others pass in both builds; documentation of every fixture tolerance was not re-audited here |
| 3 | PASS / FAIL / INSUFFICIENT COVERAGE / INCONCLUSIVE fixtures | VL | `tests/inspection/test_inspection_verdict.cpp`, `tests/validation/test_inspection_validation.cpp`; INCONCLUSIVE is exercised by supplied-alignment fixtures and exit-code mapping, not by a command run (SPEC §22.1) |
| 4 | Every §8.5 status yields no verdict | V | `tests/registration/test_registration_status.cpp`, `tests/cli/test_inspect_command.cpp`; `ICP_MAX_ITERATIONS` is superseded by `ICP_NOT_CONVERGED` (SPEC §8.5); command-level: case E exit 5, `NO_FEATURE_CORRESPONDENCES`, `verdict` null |
| 5 | Kabsch degenerate cases; planar non-collinear accepted | V | `KabschDegenerate.*` in `test_kabsch.cpp`; `PlanarNonCollinearConfigurationIsAccepted` in `test_ransac_global.cpp` |
| 6 | Repeatable fixed-seed results; byte identity single-thread only | VL | `scripts/run_inspect_reproducibility.sh` re-run on both builds: A, C, E byte-identical across repeats. Multi-thread variation (2 of 14 runs) is a retained limitation, not re-measured |
| 7 | Outliers kept, not removed by label; no `simulation/` read | VL | Structure tests; scenario F is rejected by registration at command level, so outlier retention through deviation is verified at fixture level (SPEC §22.1) |
| 8 | Ledger identity; CSV rows = `input_points`; `EVALUATED` rows = PLY vertices | V | Command level on A (36000 = 0 + 13634 + 22366) and C (36000 = 0 + 13630 + 22370); CSV rows 36000, `EVALUATED` rows and PLY vertices 22366 and 22370; `scripts/check_inspection_artifacts.py` passed |
| 9 | Ground truth separate from inspection | VL | `tests/structure/test_module_separation.cpp` (include scan and library link closure). A literal build with the simulator excluded was not performed here |
| 10 | No ground truth in manifest or `report.html` | V | No ground-truth identifiers in any artifact of cases A, C, E |
| 11 | Output validity | V | Strict-JSON, CSV and HTML cross-check by `check_inspection_artifacts.py`; no external references in the three reports; PLY vertex headers match the ledger. Loading the PLY in Open3D with colours is covered by `report_tests` |
| 12 | `report.html` for every verdict and failure run, shows deviation mode | V | Present for A, C and E; deviation mode shown in all three |
| 13 | Empirical metrics with seeds and dispersion | V (existing evidence) | `docs/validation_summary.md` and the documents it indexes; not re-run |
| 14 | No Docker, DVC, MLflow, W&B or S3 configuration | V | No tracked file or reference found |

Traceability rows (§23) map to the same targets; DEP-1 (Open3D headers confined to `adapters/`)
holds for all production sources. Three test sources under `tests/` include Open3D directly for
PLY loading and ICP comparison; they are not part of the inspection path. SPEC.md was not modified.

## 6. Production command verification

Binary: Release build. Command: `scan-to-cad-metrology inspect --cad ... --scan ... --config
data/configs/package_demo_candidate.json --out-dir ...`, `OMP_NUM_THREADS=1`, separate output
directory per case, registration parameters unchanged, ground truth not read.

| Case | Exit | Verdict | Registration | Point accounting | Artifacts |
|---|---|---|---|---|---|
| A nominal | 0 | PASS | `SUCCESS` | 36000 = 0 + 13634 + 22366 | 5 |
| C out-of-tolerance | 3 | FAIL | `SUCCESS` | 36000 = 0 + 13630 + 22370 | 5 |
| E registration failure | 5 | none (`null`) | `NO_FEATURE_CORRESPONDENCES` | not applicable | 3 (`report.html`, `manifest.json`, `result.json`) |

Input SHA-256 and sizes in `manifest.json` and `result.json` matched an independent `sha256sum`
of the CAD and scan files, and the configuration hashes agreed, for all three cases. Each case was
run twice; all artifacts were byte-identical across repeats. The unoptimized and Release builds
produced byte-identical `deviations.csv`, `heatmap.ply`, `report.html` and `result.json` for A, C and E;
only `manifest.json` differs, by the recorded build type (`Release` against `null`). This is an
observation for these three single-thread cases, not a general guarantee across build types.

## 7. Optimized runtime and peak memory

Case A, Release, `OMP_NUM_THREADS=1`, `/usr/bin/time -v`, one warm-up and three measured runs.

| Run | Wall (s) | User (s) | System (s) | Peak RSS (KiB) |
|---|---|---|---|---|
| warm-up | 4.56 | 4.40 | 0.18 | 73044 |
| 1 | 4.57 | 4.51 | 0.08 | 75560 |
| 2 | 4.57 | 4.48 | 0.10 | 75564 |
| 3 | 4.29 | 4.23 | 0.07 | 75284 |
| median (measured) | 4.57 | 4.48 | 0.08 | 75560 (about 74 MiB) |
| range (measured) | 4.29 to 4.57 | 4.23 to 4.51 | 0.07 to 0.10 | 75284 to 75564 |

Workload: 36000 scan points; CAD reference of 16 triangles and 10 vertices, sampled to 36000
points (`cad_sampling.sample_count`), with 5000 coverage reference samples and 842 points after
registration downsampling. Input sizes: scan 2008646 B, CAD 2066 B, configuration 2111 B. Output
sizes: `deviations.csv` 10765022 B, `heatmap.ply` 1523504 B, `report.html` 14838 B, `result.json`
14997 B, `manifest.json` 2138 B. The command exposes no per-component timing; none was added. The
registration runs 114 ICP iterations in this case.

Earlier measurements in the repository come from unoptimized builds and are not comparable in
magnitude. For the same case A, the unoptimized binary of this verification took 48.3 s wall
(script wall-clock, two runs: 48.32 s and 48.39 s) against 4.6 s optimized. The larger-population
scalability study (`docs/registration_metrology_validation.md` §2.5: 320000 points, 4.2 s unsigned
deviation and 9.7 s report model, 381 MB, unoptimized build) was not repeated with an optimized build. Only one thread
setting and one machine were measured. These figures are not real-time or throughput claims.

## 8. Dependencies and reproducibility

**Build:** C++17 compiler (GCC 15.2.0 used), CMake 3.18 or newer, Open3D 0.19.0 prebuilt
(cxx11-abi) with its bundled Eigen headers, GoogleTest (build requirement for the test targets).
**Optional:** Python 3, standard library only, for `scripts/check_inspection_artifacts.py` and the
plot and analysis scripts.
**Runtime** (from the linked binary): the Open3D shared library and its dependencies, TBB,
libgomp, X11, GL, udev and libc++ as pulled in by Open3D. No network, GPU or GUI is used.

**Independence from simulation, validation and ground truth.** The `inspect` code path
(`registration`, `deviation`, `inspection`, `report`, the inspection workflow and the `inspect`
command libraries) includes and links no `sim` or validation target, verified by
`structure_tests`. The single executable also hosts the `simulate` subcommand (SPEC §6.9), so
simulator code is present in the binary but is reached only through `simulate`; `inspect` does not
call it.

**Reproducibility conditions.** Byte-identical output is claimed only with `OMP_NUM_THREADS=1`,
the same inputs, configuration, binary and machine. With the default thread count, 2 of 14
repeated runs of one input gave a different registration (SPEC §22); this limitation is retained
and was not investigated further. Documented commands match the repository: `inspect --help` and
`docs/inspection_command.md` agree, and the existing build directories are configured through
`CMAKE_PREFIX_PATH` as in section 2.

## 9. Supported inputs and outputs

Inputs: CAD as STL; scan as PLY (ASCII or binary, one `vertex` element) or PCD (`DATA ascii`, or
`DATA binary` with 4-byte coordinates); configuration as JSON (`schema_version` 1). Details and
rejected variants: `docs/inspection_command.md`. Outputs: `deviations.csv`, `heatmap.ply`,
`report.html`, `manifest.json`, `result.json` (the completion marker); registration failures publish
only `report.html`, `manifest.json` and `result.json`. Exit codes: 0 PASS, 2 input or configuration
error, 3 FAIL, 4 INSUFFICIENT COVERAGE, 5 registration failure, 6 internal error, 7 INCONCLUSIVE.

## 10. Existing scientific validation evidence

`docs/validation_summary.md` indexes: `registration_evaluation.md`, `deviation_validation.md`,
`inspection_validation.md`, `scan_quality_validation.md`, `registration_metrology_validation.md`,
`package_inspection_demo.md` and `package_policy_evaluation.md` (the earlier registration demonstration
executable is described in `registration_evaluation.md`, section 11). None of these experiments was
re-run for this verification.

## 11. Verified capabilities

Command-level inspection of a scan against an STL reference with automatic registration, signed
deviation, tolerance evaluation, defect and coverage assessment, verdict precedence, explicit
registration-failure reporting, complete point accounting, input hashing and provenance
manifest, and artifact consistency, on the semiconductor demonstration inputs, in both an
unoptimized and an optimized build.

## 12. Known limitations and remaining risks

- Evidence is synthetic and limited to small planar fixtures; no registration operating envelope
  is qualified (`docs/validation_summary.md`).
- Multi-thread runs can change the registration; reproducibility holds only single-thread.
- Optimized timing covers one case, one thread setting and one machine; larger populations rely on
  earlier unoptimized measurements.
- INCONCLUSIVE is not exercised by a command-level run; scenario F (outliers) is rejected by
  registration, so outlier retention is verified at fixture level.
- The default configuration used by the existing build directories has no optimization flags and
  records `build_type` as `null`.
- The manifest input recheck detects modification during a run; it is not an immutable snapshot.
- Open3D 0.19.0 rejects an ASCII PLY containing `inf`.
- The Eigen include defect was latent for unoptimized builds; other implicit-include dependencies
  were not audited beyond `cross`.
- Fixture-tolerance documentation (SPEC §22 item 2) and a build with the simulator excluded
  (item 9) were not re-verified in this pass.

## 13. Release-candidate verification at `057db0e` (2026-12-03)

Verification only; no source, test, configuration or documentation change was made during it. It
follows the HTML report presentation commit and is **separate from the historical clean-build
results above**, which are retained unchanged, including the performance measurements of section 7.

**Builds.** The existing `build` (default) and `build-release` directories were reconfigured and
rebuilt incrementally (`-j4`, exit 0), so only the changed report sources were recompiled; these are
not clean builds. No warnings were emitted in the recompiled sources. **Warning history:** the
historical clean builds reported zero warnings under their original flags; a subsequent stricter
warning assessment identified 14 warnings, of which one genuine test lifetime defect was corrected
and 13 non-blocking warnings were retained. The incremental builds do not re-audit those 13.

| | default | Release |
|---|---|---|
| CTest targets passed | 15 of 15 | 15 of 15 |
| GoogleTest cases | 749 passed, 0 failed, 0 skipped | 749 passed, 0 failed, 0 skipped |
| Total test time (`OMP_NUM_THREADS=1`) | 135.0 s | 12.2 s |

The case count is 745 (section 4) plus four report tests. Runtimes are lower than in section 4
because the targets ran serially on an otherwise idle machine; this was not investigated further.

**Production commands** (Release binary, `OMP_NUM_THREADS=1`, `scripts/run_inspect_reproducibility.sh`):
case A exit 0, PASS, `SUCCESS`, 36000 = 0 + 13634 + 22366; case C exit 3, FAIL, `SUCCESS`,
36000 = 0 + 13630 + 22370; case E exit 5, no verdict (`null`), `NO_FEATURE_CORRESPONDENCES`. All six
`check_inspection_artifacts.py` checks (three cases, two runs each) passed, input hashes and
manifests were consistent, and the artifacts of the two runs were byte-identical for each case
(5, 5 and 3 files). This holds for these cases, this machine and binary, under single-thread
conditions only.

**HTML contract.** `report.html` carries no embedded JSON and no `data-*` attributes, but it is not
free-form: `scripts/check_inspection_artifacts.py` consumes existing element IDs and their exact text
values, including values held in `hidden` elements, and compares them with `result.json` (for example
`verdict`, `registration-succeeded`, `deviation-mode`, ledger counts, coverage and link targets).
These IDs and values form the machine-checked HTML contract.

**Manifest `deviation_mode`.** `manifest.json` records `deviation_mode` (`mode`, `reasons`,
`topology_prerequisites_met`, `sign_verification`) from the decision made by
`select_deviation_mode` when the CAD reference is loaded (`src/cli/inspection_workflow.cpp`), which
uses mesh validation and probe checks on the CAD mesh alone; the field is documented as a "CAD fact,
independent of registration" (`include/report/inspection_manifest.hpp`). It therefore describes CAD
eligibility, not a completed deviation measurement. For case E it reads `SIGNED` / `PASS` while
`result.json` has no deviation mode and the report states deviation mode `UNAVAILABLE`, because no
measurement was made.

**Not established.** No suitable pre-HTML production artifacts were available (the only other
production output, `results/html_check_caseC`, was generated with the new report code, and
demonstration-harness outputs are not equivalent), and no historical commit was rebuilt. Byte
equivalence of `result.json`, `deviations.csv`, `heatmap.ply` and `manifest.json` before and after
the HTML change is therefore **not established**; the change is confined to
`src/report/inspection_report.cpp` and its test. The remote state of `origin/main` was not freshly
verified. All limitations of section 12 remain in force, including the synthetic validation scope, the
absence of physical metrology qualification, the multi-thread variation, and the acceptance gaps for
fixture-tolerance documentation (SPEC §22 item 2) and a build with the simulator excluded (item 9).
