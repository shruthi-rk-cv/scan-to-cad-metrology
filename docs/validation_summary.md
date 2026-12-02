# Validation summary

Index and synthesis of the synthetic validation of the scan-to-CAD inspection pipeline. It links the
detailed reports and does not repeat them. Everything here is a **synthetic engineering observation**
on two small planar fixtures (a 40 × 25 × 10 mm box and an L-prism) with simulated scans: it is not a
statement about physical scanner accuracy, not an industrial qualification and not a claim of
production readiness. No empirical threshold is enforced (SPEC §16.3), and **no automatic registration
operating envelope has been qualified** (`docs/registration_evaluation.md`, SPEC §16.4).

## Evidence documents

| Document | Content |
|---|---|
| `docs/registration_evaluation.md` | automatic registration (FPFH, RANSAC, trimmed ICP): nominal feasibility, comparative ICP, robustness screening, accuracy, runtime, failure mechanisms |
| `docs/deviation_validation.md` | deviation measurement against an analytic reference with the true alignment supplied |
| `docs/inspection_validation.md` | six controlled verdict fixtures (PASS, FAIL outward and inward, INSUFFICIENT COVERAGE, INCONCLUSIVE, registration failure) |
| `docs/scan_quality_validation.md` | 330 runs in 66 cells: noise, outliers, sampling density, defect size, coverage (true alignment supplied) |
| `docs/registration_metrology_validation.md` | alignment sensitivity, ICP defect absorption, automatic registration into inspection, component runtime |
| `docs/package_inspection_demo.md` | synthetic semiconductor-package inspection demonstration: seven cases, operational and ground-truth-aligned reports, candidate registration acceptance policy (section 9) |
| `docs/package_policy_evaluation.md` | validation-only evaluation of the candidate acceptance policy: coarse diagnostic, wrong-initialization stress tests, 24 independent package runs, fixture regression, production-path verification; raw outputs under `docs/package_policy_evaluation/` |
| `docs/registration_demonstrations.md` | purpose and reproduction of the earlier `registration_demo` and `auto_registration_validation` executables |

Figures: `docs/figures/` (registration, scan-quality and registration-metrology figures). The semiconductor
demonstration writes its own SVG figures into its output root (`scripts/plot_package_demo.py`).

## Synthesis

| Topic | Demonstrated (synthetic) | Unresolved or limited | Source |
|---|---|---|---|
| Registration recovery | Nominal feasibility passed: 10 of 10 clean runs were geometric successes (7 true pose, 3 symmetry-equivalent); accepted-run whole-part displacement median 0.045 mm, maximum 0.079 mm. | Not a qualification: the screening rule was met by 0 of the 6 intended-condition cells. | registration evaluation §1, §6.4 |
| Custom ICP against Open3D ICP | On clean inputs the custom Eigen and Open3D point-to-point ICP agreed (same displacement 0.061 mm median) and the trimmed and point-to-plane variants also succeeded. | Two replicates per cell and fixture: no ranking. The non-robust variants were rejected under 5 % outliers where the trimmed and point-to-plane variants completed. | registration evaluation §6.2 |
| Robustness and failure boundaries | Every non-success of the 84 boundary runs was an explicit rejection (51 of 84, all at global registration); no incorrect acceptance was observed. In this study 8 of 30 attempts were rejected at the coarse RMSE bound, with no acceptance of an inaccurate pose. | **No operating envelope.** Acceptance changed with tiny input changes (noise 0.005 mm; the presence of a pocket); box alignments are often symmetry-equivalent. | registration evaluation §6.3, §6.5; registration-metrology §2.4 |
| Surface deviation accuracy | With the true alignment supplied, the measurement reproduces the analytic distance to round-off (about 1e-15 mm); three near-tie points of 7.25 M reached 5.5e-9 mm, and 13 rows of the alignment study reached 2.9e-10 mm, all explained by the documented Float32 candidate-selection limitation. | The limitation is documented, not removed; the analytic reference exists for the box only. | deviation validation; scan quality §2.2, §2.8; registration-metrology §2.1 |
| Defect detection limits | An accepted region needs a connected component of at least 25 exceedance points (configured); cells with seed-mean exceedance counts of about 20 or fewer gave no region and were INCONCLUSIVE, never PASS. | No minimum detectable size is claimed; the configured support, radius and sampling density trade off. Five seeds per cell. | scan quality §2.3, §2.9 |
| Noise and outlier sensitivity | Signed error equals the injected noise (RMS equals σ, bias below 1 % of σ); unsigned error is biased by about 0.8 σ near the surface; noise of about a third of the tolerance removes PASS; any outlier fraction of 0.001 or more removes PASS. | Isotropic Gaussian noise and uniform in-volume outliers only. | scan quality §2.2, §2.6 |
| Tolerance classification | The classifier agrees with the analytic classification of the observed point in every run (also under perturbed alignment: 0 misclassified points in 195 rows); errors against the underlying surface equal the noise. | Boundary handling uses exact comparison and no guard band (SPEC §9.2). | scan quality §2.4; registration-metrology §2.1 |
| Coverage behaviour | The estimated coverage follows sampling density and the support parameters (0.077 to 0.997 against a fully visible surface) and exceeded the nominal facing fraction by about 0.03 under partial views; INSUFFICIENT COVERAGE overrode detection at N = 5000. | A sampling-based estimate, not scanner visibility. | scan quality §2.7 |
| ICP defect absorption | ICP started at the true alignment absorbed at most 1.5 % of the peak of the localized defects and 3.5–6.0 % of the distributed Gaussian defects (defect-induced pose change 0.002–0.013 mm and 0.027–0.046 mm, against a sampling-only drift of 0.010–0.016 mm), and 46–48 % of the face-wide displacement (a 0.24 mm shift), which then moved the unaffected faces by the tolerance. Reduced residual did not indicate smaller measurement error. | One amplitude, one planar fixture, noise-free scans; the experimental initialization is not an operational procedure. | registration-metrology §2.3 |
| Registration-induced metrology error | The distance change equals the normal displacement, not the rigid displacement magnitude; errors below the tolerance left the defect-free verdict unchanged, errors above it gave FAIL (false alarm) in every seed; a 0.15 mm shift turned a non-compliant bump into PASS in all five seeds. Accepted L-prism alignments (12 true-pose attempts of 22) did not change any classification or verdict; accepted symmetry-equivalent box alignments relocated the defect (10–22 mm). | Small matrix (12 + 12 perturbations), one box fixture. | registration-metrology §2.2, §2.4 |
| Runtime scalability | Per-point components grow close to linearly with the number of scan points; 320000 points took 4.2 s (unsigned deviation) and 9.7 s (report model) in a 381 MB process. | Existing build **without optimization flags**, single thread, one machine, three measured passes: absolute values are not representative of an optimized build. Registration runtime is only from the earlier evidence and the attempts of this study. | registration-metrology §2.5; registration evaluation §6.4 |

## What is demonstrated, what is limited, what is not verified

* **Demonstrated (synthetic, fixed parameters):** the measurement chain reproduces an analytic distance
  to round-off; every point has one disposition and the ledger identities hold; failures are explicit and
  never reported as PASS or FAIL; unresolved and sign-ambiguous points are retained in every table; the
  behaviour of the classification, region acceptance, coverage and verdict policy under the studied noise,
  density, defect and alignment conditions is measured and documented, including unfavourable
  outcomes (spurious regions, masked defects, a false PASS under alignment error).
* **Four different statements about automatic registration** are kept apart: *acceptance* (the pipeline's quality gates were met; no
  claim about correctness), *true pose* (the accepted alignment agrees with the known truth within the accuracy criteria), *symmetry-equivalent pose*
  (it agrees only after a verified symmetry of the CAD; surface deviations and verdicts are right) and *physical defect localization* (evaluated in the true
  CAD frame, where a symmetry-equivalent pose places the defect at its image, 10–22 mm away in the box study; a symmetry-adjusted figure is a
  validation comparison only and is never applied operationally).
* **Empirical limitations:** the evidence comes from five seeds per cell, two planar fixtures and one set of
  inspection parameters that are experiment parameters, not manufacturing specifications; automatic
  registration is not qualified and its acceptance is sensitive to small input changes; symmetric parts can be
  registered to a symmetry-equivalent pose that gives the right surface deviations and the wrong physical
  location.
* **Not verified:** physical scanner noise, outliers, occlusion and calibration; real parts and real
  CAD; accuracy against a physical reference; the effect of other geometry (curved, thin or non-convex
  parts), tolerance values, thread counts and optimized builds; any industrial qualification or production
  readiness.

## Reproduction

All commands run from the repository root after building; every driver refuses an output directory that
already exists.

| Study | Command | Notes |
|---|---|---|
| Synthetic scan demonstration | `scripts/run_simulate_demo.sh build/scan-to-cad-metrology results/simulate_demo` | byte-identical repeat check |
| Deviation measurement | `scripts/run_deviation_validation.sh build/deviation_validation results/deviation_validation` | byte-identical repeat check |
| Inspection verdict fixtures | `scripts/run_inspection_validation.sh build/inspection_validation results/inspection_validation` | repeat check and cross-artifact check (Python 3) |
| Registration benchmark | `scripts/run_registration_benchmark.sh <smoke\|nominal\|comparative\|boundary> results/benchmark/<set>` | 138 runs over the nominal, comparative and boundary sets |
| Scan quality | `scripts/run_scan_quality_experiments.sh build/scan_quality_experiments results/scan_quality [pilot\|full]` | `full` is 330 runs |
| Registration-induced metrology | `scripts/run_registration_metrology_experiments.sh build/registration_metrology_experiments results/metrology [pilot\|full]` | |
| Semiconductor demonstration | `scripts/run_package_demo.sh build/package_demo results/package_demo_candidate candidate` | `original` selects the first policy; repeat and cross-artifact checks |
| Candidate policy evaluation | `build/package_policy_evaluation stress\|package\|fixtures\|verify` | about 22, 16, 3 and 4 minutes (`docs/package_policy_evaluation.md`); no script |
| Earlier demonstrations | see `docs/registration_demonstrations.md` | |

Raw outputs are git-ignored under `results/`; each document lists its configuration, seeds and commands.
The repository does not contain the raw benchmark `results/`: the tables in the documents are the retained
record (see the reproducibility note in `docs/registration_evaluation.md`).

## Figure generation

The tracked SVG files in `docs/figures/` were written by the standard-library analysis scripts from the
recorded runs and copied into the repository by passing `docs/figures` as the figure directory. Without a
second argument each script writes into `<results root>/figures`. No check ties the tracked files to a
particular run; regenerating them requires the corresponding raw results.

| Figures | Command |
|---|---|
| `automatic_registration_by_condition.svg`, `comparative_icp.svg`, `registration_runtime.svg` | `python3 -I scripts/analyze_registration_results.py results/benchmark docs/figures > summary.md` |
| `scan_quality_*.svg` (five files) | `python3 -I scripts/analyze_scan_quality_results.py results/scan_quality docs/figures` |
| `registration_metrology_*.svg` (four files) | `python3 -I scripts/analyze_registration_metrology_results.py results/metrology docs/figures` |
