# Validation summary

Index and synthesis of the validation of the scan-to-CAD inspection pipeline: numerical correctness,
registration, signed deviation, defect detection, robustness, the semiconductor-package demonstration,
registration-induced measurement error, and the build, test and runtime verification of the final
source. It links the detailed reports and states only the headline figures of each; every row names its
source.

## 1. Scope and how to read the evidence

**All evidence is synthetic.** Scans are simulated from two small planar fixtures (a 40 × 25 × 10 mm
box and an L-prism) and one illustrative convex package body (20 × 14 × 4 mm). There is no physical
scanner validation, no accuracy against a physical reference and no industrial qualification. Noise,
tolerance and defect parameters are experiment parameters, not manufacturing specifications. Counts per
condition are small (three to five runs), so results are descriptive observations, not rates, and no
empirical threshold is enforced. **No automatic-registration operating envelope has been qualified.**

The following distinctions and terms are used throughout:

| Distinction | Meaning |
|---|---|
| Numerical correctness vs industrial measurement accuracy | Agreement with an analytic distance to round-off shows the arithmetic is right on a noise-free fixture. It says nothing about scanner noise, calibration or real parts. |
| Registration acceptance | The configured quality gates were met (finite, rigid, fitness floor, inlier RMSE bound, stopping rule). It makes no claim about correctness. |
| Correct physical pose | The accepted alignment agrees with the known truth within the accuracy criteria. Only available in validation runs with ground truth; the `inspect` command cannot measure it. |
| Symmetry-equivalent pose | Agrees with the truth only after a verified symmetry of the CAD. Surface deviations and verdicts are right; the physical location is not. |
| Metrological suitability | The pose error is small enough relative to the tolerance for the verdict and defect localisation to be trusted. A pose 1.04 tolerances from the truth is accepted but unsuitable (section 6). |

Three experimental configurations are kept apart (section 2). Results from different configurations
or builds are not combined into one figure.

## 2. Evidence documents and configurations

| Document | Content |
|---|---|
| [registration evaluation](registration_evaluation.md) | automatic registration (FPFH, RANSAC, trimmed ICP): nominal feasibility, comparative ICP, robustness screening, accuracy, runtime, failure mechanisms; the earlier `registration_demo` executable (section 11) |
| [deviation validation](deviation_validation.md) | deviation measurement against an analytic reference with the true alignment supplied |
| [inspection validation](inspection_validation.md) | six controlled verdict fixtures (PASS, FAIL outward and inward, INSUFFICIENT COVERAGE, INCONCLUSIVE, registration failure) |
| [scan-quality validation](scan_quality_validation.md) | 330 runs in 66 cells: noise, outliers, sampling density, defect size, coverage (true alignment supplied) |
| [registration-metrology validation](registration_metrology_validation.md) | alignment sensitivity, ICP defect absorption, automatic registration into inspection, component runtime |
| [package inspection demonstration](package_inspection_demo.md) | seven synthetic package cases, operational and supplied-alignment reports, candidate acceptance policy |
| [package policy evaluation](package_policy_evaluation.md) | validation-only evaluation of the candidate policy; raw outputs under `docs/package_policy_evaluation/` |
| [final system verification](final_system_verification.md) | clean builds, full test run, command-level checks and Release runtime of the final source |
| [inspect command reference](inspection_command.md), [architecture](architecture.md) | command contract, module structure and execution order |

| Configuration | Used by | Build | Notes |
|---|---|---|---|
| **Historical study configuration** | registration evaluation, scan-quality and registration-metrology studies | unoptimized (no build type) | Box and L-prism, frozen box parameters (voxel 3 mm). Timings are not representative of a Release build. |
| **Package policies** | package demonstration and policy evaluation, run through validation executables | unoptimized | The *original* policy used a coarse inlier RMSE bound of 0.6 mm; the *candidate* policy replaces it with a sampling-aware final bound (section 6). The candidate was developed after the original policy rejected five of seven cases. |
| **Final production configuration** | `inspect` command, [`package_demo_candidate.json`](../data/configs/package_demo_candidate.json) | default and Release | Command-level verification of cases A, C and E only (section 7). |

**Fixture provenance.** The three CAD fixtures in `data/fixtures/` are original geometry created for this
project; none is taken from an external source. `package_plcc_like_20x14x4.stl` is serialized by
`serialize_package_stl` in `src/validation/package_demo_scenarios.cpp`, and a test checks the committed
file against it. `package_box_40x25x10.stl` (vertices `(0,0,0)` to `(40,25,10)`) and
`l_prism_40x25x10.stl` (hexagonal outline `(0,0), (40,0), (40,12), (18,12), (18,25), (0,25)`, height
10 mm) were written during implementation by short Python scripts that are not kept in the repository;
the generation is recorded in the local development session records. Re-running those scripts as
recorded reproduces both committed files byte for byte.

## 3. Numerical and geometric correctness

| Observation | Value | Source |
|---|---|---|
| Deviation against the analytic box distance, true alignment supplied, five cases | largest signed residual 7.1e-15 mm, largest unsigned residual 1.42e-14 mm; numerical bound 8.9e-13 mm (1.1e-12 mm in one case); sign agreement 473/473 in each of the four defect cases | [deviation validation](deviation_validation.md), section 2 |
| Same chain over 330 scan-quality runs (7,253,499 evaluated points) | algorithm error at round-off (maximum 1.8e-15 mm) except three near-tie points: 2.7e-11, 4.6e-9 and 5.5e-9 mm | [scan-quality validation](scan_quality_validation.md), sections 2.2, 2.8 |
| Near-tie exceedances | A single-precision candidate-triangle selection near the diagonal between two coplanar triangles selects the neighbour triangle. 13 of 135 alignment-study rows reached up to 2.9e-10 mm (4.1e-10 mm in the absorption study). Documented limitation, not removed. | [scan-quality validation](scan_quality_validation.md), 2.8; [registration-metrology validation](registration_metrology_validation.md), 2.1 |
| Rigid transforms of accepted automatic registrations (138 benchmark runs) | no NaN or Inf; orthonormality error ≤ 3.6e-14, determinant error ≤ 4.3e-14, against a documented bound of 1e-12 (safety factor about 23); every rejected run delivered no transform | [registration evaluation](registration_evaluation.md), 6.6 |
| Point accounting and classification | per-run ledger identities held in 330 of 330 scan-quality runs; classifier disagreed with the analytic classification of the observed point in 0 of 195 alignment and absorption rows | [scan-quality validation](scan_quality_validation.md), 2.1; [registration-metrology validation](registration_metrology_validation.md), 2.1 |
| Six verdict fixtures | all six reproduced their predicted outcome; the outward and inward exceedance sets (94 and 473 points) equal the analytic sets | [inspection validation](inspection_validation.md), section 2 |

Limits: the analytic reference exists for the box only; the registration-failure fixture is a
harness-supplied failed gate, not a measured registration failure; the numerical bound is a consistency
convention of these fixtures, not a proven nearest-surface accuracy bound.

## 4. Registration

### 4.1 Custom Eigen ICP and Open3D ICP

Controlled local registration from an identical initial pose (10° and 6 mm about the CAD centroid), four
runs per method and condition (two fixtures, two replicates). Displacement is the whole-part maximum
displacement against the truth, median of accepted runs.

| Condition | Method | Accepted / rejected | Median displacement (mm) | Median iterations |
|---|---|---|---|---|
| clean | Eigen point-to-point | 4 / 0 | 0.061 | 52 |
| clean | Open3D point-to-point | 4 / 0 | 0.061 | 52 |
| clean | Open3D point-to-plane | 4 / 0 | 0.007 | 10 |
| clean | trimmed point-to-point | 4 / 0 | 0.058 | 65 |
| 5 % outliers | Eigen point-to-point | 1 / 3 | 0.106 | 52 |
| 5 % outliers | Open3D point-to-point | 1 / 3 | 0.106 | 52 |
| 5 % outliers | Open3D point-to-plane | 4 / 0 | 0.088 | 10 |
| 5 % outliers | trimmed point-to-point | 4 / 0 | 0.059 | 70 |

Source: [registration evaluation](registration_evaluation.md), 6.2. All six rejections were diverged
point-to-point ICP runs; no accepted run was inaccurate. The two point-to-point implementations agree on
clean inputs. In the automatic pipeline on clean inputs (four runs per method) all four methods gave four
of four geometric successes, with maximum displacements of 0.098 mm (Eigen and Open3D point-to-point),
0.012 mm (point-to-plane) and 0.079 mm (trimmed). With two replicates per cell and fixture, the study
establishes agreement and the outlier behaviour above, **not a ranking**. Runtime was measured in an
unoptimized build and is not a Release comparison. The custom ICP is also compared with Open3D
point-to-point ICP under a fixed-iteration protocol in `tests/registration/test_icp_open3d.cpp`, where
fixture-specific tolerances and observed residuals are documented in the test source.

![Comparative ICP evaluation: outcomes of four ICP methods and accuracy of accepted runs](figures/comparative_icp.svg)

*Controlled local registration and automatic pipeline outcomes per method, and the whole-part maximum
displacement of accepted correct runs; rejected runs are not plotted. Synthetic, unoptimized-build study
configuration.*

### 4.2 Automatic registration: accuracy, acceptance and rejection

Fully automatic FPFH, RANSAC and trimmed-ICP registration with the frozen box configuration.

| Observation | Value | Source |
|---|---|---|
| Nominal feasibility, clean inputs, 6000 points | 10 of 10 geometric successes (exact 95 % interval 0.69–1.00): 7 true pose, 3 symmetry-equivalent; whole-part maximum displacement median 0.045 mm, maximum 0.079 mm; maximum rotation 0.0029 rad | [registration evaluation](registration_evaluation.md), 6.1, 6.4 |
| Robustness screening (84 boundary runs) | 33 accepted, 51 rejected; every rejection at global registration (23 coarse inlier RMSE bound, 20 too few feature correspondences, 8 coarse fitness floor); no accepted run was inaccurate. Accepted boundary runs: maximum displacement 0.268 mm, maximum rotation 0.0104 rad | [registration evaluation](registration_evaluation.md), 6.3–6.5 |
| Screening criterion (6 of 6 successes per cell) | met by 0 of 6 intended-condition cells and 1 of 14 screening cells; geometric successes 17/36 (intended), 16/30 (boundary), 0/18 (severe) | [registration evaluation](registration_evaluation.md), 1, 6.3 |
| Sensitivity | noise of 0.005 mm, 1 % outliers, 24000 points or removal of the support face rejected individual cases; support-face removal and a single view rejected all cases | [registration evaluation](registration_evaluation.md), 9 |
| Acceptance bound not a guarantee | with an earlier non-restrictive 3 mm coarse bound, 8 accepted-but-inaccurate results occurred (none with the 1.5 mm bound); a 2 mm voxel variant still accepted 2 inaccurate poses under a single view | [registration evaluation](registration_evaluation.md), 6.5 |
| Accuracy criterion | whole-part displacement ≤ 0.67–0.74 mm and rotation ≤ 0.8–0.9° are pose-accuracy labels, far coarser than manufacturing tolerances | [registration evaluation](registration_evaluation.md), 4, 9 |

Linked figures (not embedded): [automatic registration by condition](figures/automatic_registration_by_condition.svg) and
[registration runtime](figures/registration_runtime.svg) (unoptimized-build timing).

## 5. Deviation accuracy, defect detection and robustness

All results in this section use the box fixture, a **supplied true alignment** (registration error is
zero by construction), tolerance ±0.25 mm, defect grouping radius 1.0 mm with a minimum of 25 connected
exceedance points, and five seeds per cell (330 runs, 66 cells).
Source: [scan-quality validation](scan_quality_validation.md).

### 5.1 Signed deviation accuracy under noise

| Quantity | Value | Section |
|---|---|---|
| Signed error against the underlying surface | RMSE equals the injected noise σ (0.0200, 0.0500, 0.0998 mm for σ = 0.02, 0.05, 0.10 mm); bias within 1.1e-3 mm (below 1 % of σ) | 2.2 |
| Unsigned magnitude | positively biased by 0.78–0.80 σ (folded-normal value 0.798 σ) | 2.2 |
| Classifier against the noisy observation | no misclassified, unresolved or boundary point in any run | 2.4 |
| Classifier against the underlying surface | degrades with noise: at σ = 0.10 mm, 1.2–1.5 % of compliant points are flagged; at a defect depth of 0.275 mm, recall is 0.70 (σ = 0.05 mm) and 0.63 (σ = 0.10 mm) | 2.4 |

### 5.2 Defect detection and verdict distribution

A region is accepted only when a connected component of at least 25 exceedance points exists. Cells with
a mean of 20.4 or fewer exceedance points gave no region in any run, and cells with 26.6 or more gave a
region in every run except one low-density cell (2 of 5). Exceedance without an accepted region is
reported as INCONCLUSIVE, never PASS. **No minimum detectable defect size is claimed**; extent,
amplitude, density, clustering radius and minimum support trade off.

Verdicts of all 330 runs against the sampled reference of the part (section 2.5):

| Reference | Runs | PASS | FAIL | INCONCLUSIVE | INSUFFICIENT COVERAGE |
|---|---|---|---|---|---|
| non-compliant | 205 | 0 | 137 | 38 | 30 |
| compliant | 125 | 49 | 13 | 48 | 15 |

The configured policy never returned PASS for a non-compliant part, but **68 of the 205 non-compliant runs
were INCONCLUSIVE or INSUFFICIENT COVERAGE**, so the table is not a detection rate. The matrix
deliberately includes sub-threshold and low-density cells. The 13 FAIL verdicts on compliant references
arose in two stress conditions: 8 where the underlying surface is within tolerance but the noisy
observation exceeded it (a 0.225 mm pocket at σ = 0.05 and 0.10 mm, four of five runs each), and 5 on the
defect-free part at σ = 0.125 mm with 80000 points (spurious regions). These are properties of these
synthetic noise and density settings, **not an industrial false-alarm rate**. Only 49 of the 125 compliant
runs gave PASS; the others were unresolved.

![Detection of the tolerance violation against the expected exceedance count](figures/scan_quality_detection.svg)

*Accepted violation-detecting region (filled) and FAIL verdict (hollow) against the expected exceedance
count, with the configured minimum support of 25 points marked; five runs per cell.*

### 5.3 Noise, outliers, coverage and sampling density

| Condition | Observation | Section |
|---|---|---|
| Noise, defect-free part | PASS only at σ = 0.05 mm (10 of 10 runs); σ = 0.075 mm (0.3 of the tolerance) and above gave INCONCLUSIVE except the spurious-region corner above | 2.6 |
| Density at fixed noise | at σ = 0.125 mm, 20000 points gave INCONCLUSIVE (about 896 exceedances, no region); 80000 points gave FAIL in 5 of 5 runs (about 3530 exceedances per run, 170 spurious regions over the five runs) | 2.6 |
| Outliers | any fraction of 0.001 or more removed PASS (15 of 15 defect-free runs INCONCLUSIVE); about 92–93 % of in-volume outliers exceeded the band; no accepted false region up to 0.05; with a real defect the verdict stayed FAIL and a few outlier points joined the real region | 2.6 |
| Coverage against density | estimated coverage 0.077, 0.442, 0.862, 0.997 for 1000, 2500, 5000, 10000 points on a fully visible surface; below the 0.95 minimum the verdict was INSUFFICIENT COVERAGE even where a defect region was accepted (2 runs) | 2.7 |
| Partial views | estimated coverage exceeded the nominal facing fraction by about 0.03; all three views gave INSUFFICIENT COVERAGE with the defect region retained | 2.7 |

Coverage is a sampling-based estimate, not scanner visibility. Noise was isotropic Gaussian and outliers
uniform in the bounding volume only. Linked figures (not embedded):
[measurement error](figures/scan_quality_measurement_error.svg),
[verdicts](figures/scan_quality_verdicts.svg),
[classification](figures/scan_quality_classification.svg),
[coverage](figures/scan_quality_coverage.svg).

## 6. Semiconductor package demonstration and registration acceptance policy

An illustrative, simplified moulded body (20 × 14 × 4 mm, one bevelled corner; 10 vertices, 16 triangles),
tolerance ±0.10 mm, noise σ = 0.012 mm, 36,000 scan points, one pose and one seed set, one attempt per
case. The scans include the bottom face, which is optimistic for registration. Parameters are
illustrative, not a manufacturer specification. Pose error is the maximum displacement against the truth.

### 6.1 Results by policy

| Case | Condition | Original policy | Candidate policy (pose error; verdict) | Supplied-alignment reference |
|---|---|---|---|---|
| A | defect-free | rejected | accepted; 0.0040 mm; PASS | PASS |
| B | dent −0.04 mm | accepted | accepted; 0.0048 mm; PASS | PASS |
| C | dent −0.20 mm | accepted | accepted; 0.0049 mm; FAIL, 1 inward region of 107 points, peak 0.223 mm | FAIL |
| D | bump +0.20 mm | rejected | accepted; 0.0041 mm; FAIL, 1 outward region of 107 points, peak 0.215 mm | FAIL |
| E | partial view | rejected | rejected (12 mutual correspondences); `null` | INSUFFICIENT COVERAGE |
| F | 2 % outliers | rejected | rejected (final RMSE above the bound); `null` | INCONCLUSIVE |
| G | recess −0.20 mm, 13 mm radius | rejected | accepted; **0.104 mm (1.04 tolerances)**; FAIL | FAIL |

Source: [package demonstration](package_inspection_demo.md), sections 7 and 11. The original policy
completed 2 of 7 cases (B and C). Under the candidate policy, A to D are on the correct bevel corner and
within the declared 0.05 mm pose-error budget with verdicts equal to the references. E and F stay rejected
and are reported as failures with no verdict.

![Case C: localized inward defect, signed deviation heatmap](figures/demo/05_heatmap_case_C_inward_defect.svg)

*Case C, operational automatic registration: 36,000 input points = 0 non-finite + 13,630 outside the
region of interest + 22,370 evaluated; 107 points out of tolerance in one inward region, peak 0.223 mm.
Synthetic data.*

### 6.2 Candidate policy: benefit is rejection of wrong minima

Three different evidence sets must be kept apart: the **original demonstration** (section 6.1: the same seven
cases under both policies, where the candidate accepted three cases, A, D and G, that the original had rejected), the
**independent trials** (new seeds, below: no gain in acceptance) and the **wrong-minimum rejection**
(stress runs, below: where the candidate criterion differs from the original gates). The candidate policy sets the final inlier RMSE bound to B = 0.131 mm (from the sampling density, the
noise and one tolerance of shape residual) and makes the coarse bound non-blocking. It was derived after
the original policy had rejected cases A, D, E, F and G, and with the earlier diagnostic values known, so
cases A to D do not independently validate it. It was evaluated on 52 diagnostic runs
([policy evaluation](package_policy_evaluation.md)):

| Evaluation | Original gates | Candidate |
|---|---|---|
| Wrong-initialization stress (16 ICP runs): 8 converged to an incorrect minimum (14.6–24.4 mm, or 90° about z) | **accepted 8 of 8** (final RMSE 0.33–0.61 mm) | **accepted 0 of 8** |
| Same stress runs: recovered / rejected from the start | 4 recovered, 4 rejected | same |
| 24 independent package runs (new seeds, three per condition) | accepted 18 | accepted 15; no GROSS pose accepted by either |
| Recess −0.40 mm probe | accepted 3 of 3 at 0.28–0.37 mm from the truth | rejected 3 of 3 |
| Fixture regression, L-prism | 4 of 6 accepted | 6 of 6 accepted, true pose within 0.012 mm |
| Fixture regression, box | 5 of 6 accepted | 6 of 6 accepted: 1 true pose, 5 symmetry-equivalent |

**The benefit is better rejection of wrong minima, not higher registration acceptance.** On the
independent package runs the candidate accepted three fewer (18 to 15): exactly the three recess probes
that the original policy accepted at an inaccurate pose. The 12 defect-free, shallow-dent, deep-dent and
bump runs were accepted by both policies within 0.0082 mm. Partial views and outliers were not accepted by
either policy in any evaluated run, which is conservative and not a robustness claim. The criterion is an
exploratory, sampling-aware quality gate, not a universal accuracy guarantee.

### 6.3 Registration acceptance is not correct pose, and correct pose is not suitability

| Case | Accepted | Physical pose | Suitable for measurement |
|---|---|---|---|
| Wrong-corner and 90° initializations, original gates | yes (8 of 8) | wrong | no |
| Box, symmetry-equivalent alignments | yes (5 of 6 in the policy regression; 10 of 12 in the metrology study) | surface fit correct; raw displacement 27–47 mm | deviations and verdicts correct; defect localised at its symmetric image |
| Package case G | yes | correct corner, 0.104 mm from the truth | **no**: 1.04 tolerances |

In case G the alignment absorbed part of the large-area recess: the measured peak deviation is 0.153 mm
instead of 0.246 mm, the region has 6500 points (direction MIXED) instead of 11,758 (NEGATIVE), and the
verdict FAIL equals the reference. That agreement is a separate fact and not evidence of suitability. The
same behaviour appeared in independent runs: recess −0.20 mm was accepted at 0.1006–0.1067 mm.

![Case G: registration accepted, metrology unsuitable](figures/demo/06_case_G_registration_limitation.svg)

*Operational (automatic registration) against supplied-alignment reference for a 0.20 mm recess over a
13 mm radius. Synthetic data.*

Linked, not embedded: [case A registered overlay](figures/demo/03_registered_overlay_case_A.svg),
[case A heatmap](figures/demo/04_heatmap_case_A_nominal.svg),
[nominal CAD](figures/demo/01_cad_nominal.svg), [unaligned scan](figures/demo/02_scan_unaligned.svg).
The demonstration computes point-to-surface deviation only: no flatness, warpage or coplanarity.

## 7. Registration-induced error and deformation absorption

Box fixture, noise-free scans, tolerance ±0.25 mm (five seeds per condition).
Source: [registration-metrology validation](registration_metrology_validation.md).

| Observation | Value | Section |
|---|---|---|
| Alignment error changes the distance by its normal component | on face-interior points the distance change equals the normal displacement to 3.6e-15 mm; the rigid displacement magnitude is larger for rotations (0.412 against 0.347 mm) | 2.2 |
| Defect-free part, 12 perturbations | maximum normal displacement 0.217 mm or less: PASS in every seed; 0.300 mm or more: FAIL in every seed (false alarm from 2–4 artificial regions) | 2.2 |
| Genuine defect under alignment error | both masking and amplification occurred; a −0.15 mm z-shift of a 0.35 mm bump removed all 50 genuine exceedance points and gave **PASS on a non-compliant part in 5 of 5 seeds**; a +0.30 mm shift hid the pocket (115 to 0 genuine exceedance points) while artificial regions still gave FAIL | 2.2 |
| ICP absorption of a defect (ICP started at the true alignment, an experimental initialization) | peak attenuation: localised defects at most 1.5 %; distributed Gaussian defects 3.5–6.0 % (seed maximum 6.9 %); face-wide 0.5 mm displacement of the top face 46–48 % | 2.3 |
| Pose change induced by the defect | localised 0.002–0.013 mm and distributed 0.027–0.046 mm, against a sampling-only drift of 0.010–0.016 mm; face-wide 0.255–0.260 mm | 2.3 |
| Effect on unaffected faces | face-wide case: maximum deviation 0.253–0.258 mm on unaffected faces, equal to the tolerance; 0 unaffected points out of tolerance in every other condition | 2.3 |
| ICP residual | not a measure of accuracy: it followed the defect, not the registration quality | 2.3 |
| Automatic registration into inspection (30 attempts) | 22 accepted, 8 rejected at the coarse RMSE bound; 0 of 22 inaccurate | 2.4 |
| Accepted true-pose alignments (12: L-prism 10, box 2) | registration error 0.006–0.018 mm changed no classification, exceedance count or verdict | 2.4 |
| Accepted symmetry-equivalent box alignments (10 of the 12 accepted box alignments) | verdicts unchanged, defect localised 10.0–22.4 mm from its true position in the 9 pocket scans (0.06–0.19 mm when the symmetry is accounted for, a validation-only comparison) | 2.4 |

Absorption of this size changed no verdict, because the defects exceeded the band by a wide margin. The
face-wide case is an idealised displacement of the top-face sample population, not necessarily a
physically consistent thinner solid. The studies used one amplitude per defect and one planar box fixture.
Linked figures (not embedded): [alignment sensitivity](figures/registration_metrology_alignment.svg),
[defect absorption](figures/registration_metrology_absorption.svg),
[automatic registration](figures/registration_metrology_automatic.svg).

## 8. Final build, tests, command verification and performance

Source: [final system verification](final_system_verification.md), which holds the complete build, test,
command-level and runtime records. The verified source is commit `24ca5b9` plus five include-only
corrections for a missing `<Eigen/Geometry>` include that surfaced in the first Release link (committed as
`16b7c05`; no logic, CMake or test change).

| Item | Result |
|---|---|
| Toolchain | GCC 15.2.0, CMake 4.2.3, Open3D 0.19.0 prebuilt, Eigen 3.4.90 (Open3D-bundled), GoogleTest 1.17.0 |
| Clean build, `-j4` | default 168.6 s, Release (`-O3 -DNDEBUG`) 238.3 s; 0 compiler warnings in both |
| CTest | 15 of 15 targets passed in both builds |
| GoogleTest cases | 745 of 745 passed in the Release run (0 failed, 0 skipped); total test time 22.8 s Release, 207.5 s default; the skipped-case count of the default build was not enumerated separately |
| Command level (Release, `OMP_NUM_THREADS=1`, configuration of section 2) | case A exit 0, PASS, 36,000 = 0 + 13,634 + 22,366; case C exit 3, FAIL, 36,000 = 0 + 13,630 + 22,370; case E exit 5, `verdict` null, `NO_FEATURE_CORRESPONDENCES`; input hashes matched an independent `sha256sum`; repeats byte-identical |
| Default against Release | `deviations.csv`, `heatmap.ply`, `report.html` and `result.json` byte-identical for A, C and E; only `manifest.json` differs by the recorded build type (an observation for these three cases, not a guarantee) |

Only cases A, C and E were run through the production `inspect` command. Cases B, D, F and G come from
the validation executable of section 6, and pose error is available only there.

### Release runtime and memory

Package case A through `inspect` in the Release build (`-O3 -DNDEBUG`), one thread setting
(`OMP_NUM_THREADS=1`) on one machine: median wall time 4.57 s (range 4.29 to 4.57 s) and peak resident
memory about 74 MiB over three measured runs after one warm-up; the unoptimized default build took
48.3 s. The workload, the machine and the per-run values are in
[final system verification](final_system_verification.md), section 7. These figures are not real-time,
throughput or scaling claims.

Earlier unoptimized, single-thread measurements, **not comparable with the Release figures**
([registration-metrology validation](registration_metrology_validation.md), 2.5;
[registration evaluation](registration_evaluation.md), 6.4): per-point components grew close to linearly
(factors 3.9–4.3 per fourfold increase in points); at 320,000 points the unsigned deviation took 4.2 s and
the report model 9.7 s in a 381 MB process; automatic registration took a median 0.39 s at 1500 points and
10.1 s at 24,000 points. Neither was repeated with an optimized build. Linked figure (not embedded):
[component runtime](figures/registration_metrology_runtime.svg) (unoptimized).

## 9. Reproducibility and known limitations

**Reproducibility.** Tests and experiments use fixed seeds, and no result depends on
`std::random_device`. Byte-identical artifacts are established only with `OMP_NUM_THREADS=1`, the same
inputs, configuration, binary and machine. At the default thread count one input gave a different
registration in 2 of 14 runs; all 14 single-thread runs were identical ([README, build and quick start](../README.md#build-and-quick-start); [final system verification](final_system_verification.md), section 8). The variation arises before ICP in
code the project does not parallelise and was not isolated further. Raw experiment results are git-ignored
and not in the repository: the documents retain the tables, the 138 registration benchmark runs came from
an uncommitted working tree (its differences from commit `78773e5` were not recorded) and are not claimed
to be exactly reconstructible, and no check ties a tracked figure to a particular run.

**Not verified:** physical scanner noise, outliers, occlusion and calibration; real parts and CAD; accuracy
against a physical reference; curved, thin or non-convex geometry; other tolerance values and thread
counts; any industrial qualification or production readiness.

**Operating limitations:**

- Evidence is synthetic, from two planar fixtures and one convex package, with three to five runs per
  condition. No automatic-registration operating envelope is qualified; acceptance changed with small
  input changes.
- Registration acceptance does not establish pose accuracy. Absorbed and symmetry-equivalent poses can be
  accepted, and `inspect` cannot measure pose error.
- Partial views and outlier contamination were not accepted in the evaluated package runs. Command-level
  INCONCLUSIVE is not exercised (the outlier case is rejected by registration), so outlier retention and
  INCONCLUSIVE are verified at fixture level.
- Coverage is a sampling-based estimate; flatness, warpage, coplanarity and other geometric tolerancing
  characteristics are not computed.
- Distance candidate selection uses single precision near coplanar-triangle ties (effect below 1e-8 mm in
  the recorded cases).
- Open3D 0.19.0 rejects an ASCII PLY containing `inf`.
- Performance was measured for one case on one machine; multithreaded runs are not reproducible.
- Not re-verified in the final verification: the documentation of every fixture tolerance and a build with
  the simulator excluded.

## 10. Reproduction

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
| Candidate policy evaluation | `build/package_policy_evaluation stress\|package\|fixtures\|verify` | about 22, 16, 3 and 4 minutes; no script |
| Production command check | `scripts/run_inspect_reproducibility.sh build-release/scan-to-cad-metrology` | cases A, C and E twice; needs the demonstration inputs |
| Earlier demonstration | `scripts/run_registration_demo.sh build/registration_demo results/registration_demo` | current; the removed `auto_registration_validation` utility is noted in [registration evaluation](registration_evaluation.md), section 11 |

## 11. Figure generation

The tracked SVG files in `docs/figures/` were written by the standard-library analysis scripts from the
recorded runs and copied into the repository by passing `docs/figures` as the figure directory. Without a
second argument each script writes into `<results root>/figures`. No check ties the tracked files to a
particular run; regenerating them requires the corresponding raw results. The six files under
`docs/figures/demo/` are synthetic demonstration figures of the package cases; each carries a
"synthetic data" label.

| Figures | Command |
|---|---|
| `automatic_registration_by_condition.svg`, `comparative_icp.svg`, `registration_runtime.svg` | `python3 -I scripts/analyze_registration_results.py results/benchmark docs/figures > summary.md` |
| `scan_quality_*.svg` (five files) | `python3 -I scripts/analyze_scan_quality_results.py results/scan_quality docs/figures` |
| `registration_metrology_*.svg` (four files) | `python3 -I scripts/analyze_registration_metrology_results.py results/metrology docs/figures` |
| `demo/*.svg` | `python3 -I scripts/render_portfolio_figures.py results/package_demo_candidate data/fixtures/package_plcc_like_20x14x4.stl docs/figures/demo` (reads a completed candidate-policy result set; `scripts/plot_package_demo.py` writes the separate per-run figures) |
