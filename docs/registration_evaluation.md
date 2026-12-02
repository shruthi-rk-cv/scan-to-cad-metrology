# Registration evaluation

Internal engineering evaluation of the fully automatic registration of a synthetic scan to an
STL reference, for an early-stage scan-to-CAD metrology prototype. It is not a certification,
it does not qualify an industrial operating envelope, and it does not establish final
dimensional measurement accuracy (SPEC §16.3, §16.4). The evaluation demonstrates nominal
automatic registration feasibility on two synthetic fixtures and characterizes the limitations
listed below.

## 1. Objective and disposition

- Establish whether the selected automatic registration (FPFH, RANSAC, trimmed ICP) recovers
  the pose of a scan with unknown initial pose on clean inputs (nominal feasibility), compare
  the retained ICP methods, and characterize behavior under measurement noise, outliers,
  incomplete surface coverage and lower or higher sampling density.
- **Nominal feasibility: met** (10 of 10 runs).
- **Intended-condition screening: not met.** None of the 6 intended-condition cells reached
  6/6 geometric successes; 1 of the 14 screening cells did (1500 points, a boundary cell).
- **Independent qualification: not executed**, because the screening criteria were not met.
  No operating envelope is declared, the criteria were not modified afterwards, and no
  industrial qualification or production readiness is claimed.

## 2. Selected registration architecture

Fully automatic global-to-local registration of the scan (source) to the CAD reference
samples (target); no initial transformation is supplied (SPEC §8.1).

1. Voxel downsampling, normal estimation and FPFH features.
2. Optional scan-only exclusion of unsupported downsampled points, restricted to the scan
   working cloud (SPEC §8.1); the CAD cloud uses the strict policy.
3. Mutual feature matching and RANSAC global registration, accepted only if the coarse fitness
   and coarse inlier RMSE gates pass (coarse configuration A, RMSE bound 1.5 mm).
4. Local refinement from the accepted coarse transform on the original clouds: custom trimmed
   point-to-point ICP (selected). Three methods are retained for comparison: custom Eigen
   point-to-point, Open3D point-to-point and Open3D point-to-plane ICP.
5. Independent final assessment on the original clouds. Any other outcome is a registration
   failure with no usable transform (SPEC §8.5).

## 3. Frozen configuration

`make_frozen_auto_parameters` (`src/validation/validation_helpers.cpp`); values are pinned by a
unit test. The configuration was not changed after the results were seen.

| Group | Values |
|---|---|
| Preprocessing | voxel 3 mm; normal radius 7.5 mm (2.5 v, at most 50 neighbours); FPFH radius 15 mm (5 v, at most 300 neighbours); at least 20 downsampled points; rank tolerances 0.01 (relative) and 0.01 (absolute, times normal radius); orientation ambiguity cosine 0.05; scan-only exclusion cap 0.10 |
| RANSAC | distance 1.5 v, evaluation distance 1.0 v; edge-length similarity 0.9; sample size 3; at most 100000 iterations; confidence 0.999; at least 20 mutual and 20 geometric correspondences; fitness floor 0.5; coarse inlier RMSE at most 1.5 mm; Kabsch tolerances 1e-3 (relative), 1e-6 (absolute); seed per case |
| ICP, all methods | correspondence distance 6 mm; at least 3 correspondences; at most 1000 iterations; rotation threshold 1e-8 rad and translation threshold 1e-6 mm (both required, SPEC §8.2); fitness floor 0.5; final inlier RMSE at most 2.0 mm; transform bounds 100 mm and 1.0 rad from the initial pose; Kabsch tolerances 1e-3 and 1e-3 with the input-derived coordinate scale |
| Trimmed ICP (selected) | retained fraction 0.90; at least 20 retained correspondences; RMSE-increase tolerance 0.15 mm |
| Other methods | RMSE-increase tolerance 100 eps s (point-to-point, s the coordinate scale) and 0.15 mm (point-to-plane); point-to-plane normals radius 7.5 mm, observability tolerances 1e-4 and 1e-6 |

## 4. Synthetic fixtures and scan conditions

- Fixtures: an L-prism (asymmetric, no verified symmetry) and a box (three verified two-fold
  rotational symmetries), both 40 x 25 x 10 mm bounding boxes. The CAD reference and the scan
  are independent area-weighted surface samples with the same nominal point count.
- Pose: Haar-uniform rotation conditioned on an angle of at most 90 degrees and translation
  uniform in +-25 mm per axis (SPEC §10.2). The pose is never given to the registration.
- Conditions are synthetic stress levels, not validated scanner specifications: Gaussian
  noise (0.005 to 0.1 mm), uniform outliers as a fraction of all scan points (1 to 15 percent),
  1500 to 24000 points and two coverage models. Coverage models are synthetic surface
  filters, not ray-cast occlusion: *support face removed* drops the CAD minimum-z face at
  unchanged sampling density (coverage 0.697 for the box, 0.738 for the L-prism); *single
  view* is the simulator's facing-only model for one direction (coverage 0.500 for the box).
  On the L-prism that model keeps front-facing but physically hidden samples.
- Accuracy criteria (benchmark labels, unchanged): whole-part maximum displacement at most
  h = sqrt(area / 6000) and rotation error at most h / L, with L the bounding-box diagonal
  (48.218 mm). They are pose-accuracy labels, not manufacturing tolerances.

| Fixture | Area (mm^2) | h (mm) | h / L (rad) | h / L (deg) |
|---|---|---|---|---|
| L-prism | 2728.0 | 0.6743 | 0.01398 | 0.801 |
| box | 3300.0 | 0.7416 | 0.01538 | 0.881 |

A result is a *geometric success* if it is accepted and either a true pose or a verified
symmetry-equivalent pose; the two are counted separately. A symmetry-equivalent pose aligns
the surface exactly as well as the true pose but does not establish the physical orientation
or unambiguous region-specific inspection of the box.

## 5. Methodology

Three sets of the benchmark (`registration_benchmark --set`), each case generated once and run
with the frozen configuration; the single-thread setting `OMP_NUM_THREADS=1` is used.

| Set | Content | Runs |
|---|---|---|
| nominal | clean inputs, 6000 points, both fixtures, 5 replicates each, automatic, trimmed ICP | 10 |
| comparative | four ICP methods on matched inputs: controlled local registration (identical initial perturbation of 10 degrees and 6 mm about the CAD centroid per case; clean and 5 percent outliers; 2 fixtures, 2 replicates) and the automatic pipeline for the three other methods on the first two nominal cases per fixture | 44 |
| boundary | 14 one-factor and combined cells, both fixtures, 3 replicates each, automatic, trimmed ICP | 84 |

Seeds follow `seed = base + 1000 * replicate + stream` (development base 10000). Development
replicates 5 to 9 are used; replicates 0 to 4 are the cases on which the configuration was
selected. Replicates are reused across conditions, methods and fixtures (matched inputs).
The 138 runs were executed once on an uncommitted working tree based on commit `78773e5`
(`code_revision` column); the plans and the frozen configuration are those of the retained
benchmark. Counts are small and descriptive; no statistical significance is claimed.

Reproducibility limitation: the working-tree differences of that execution relative to `78773e5` were
not recorded, and the raw `results/` directories are git-ignored and not part of the repository. The
tables in this document are the retained record. A new run of the same sets from the current commit
uses the same plans, seeds and frozen configuration but records its own `code_revision`; it is a
repetition, and the 138 runs are not claimed to be exactly reconstructible from the repository. The
benchmark script records the revision as `unknown` when git is unavailable.

The screening rule for a cell was fixed before the boundary runs: 6 of 6 geometric successes and
no incorrect acceptance. Intended cells are noise 0.005 and 0.03 mm, 1 percent outliers, support
face removed, 24000 points and the intended combination (0.03 mm, 1 percent, support face).
Boundary cells are noise 0.1 mm, 2 and 5 percent outliers, 1500 points and the boundary
combination (0.1 mm, 2 percent, support face). Severe cells are 15 percent outliers, single
view and the severe combination (0.1 mm, 5 percent, single view).

## 6. Results

All tables are produced by `scripts/analyze_registration_results.py` from the three `runs.csv`
files. Run counts: nominal 10, comparative 44, boundary 84 (138 in total).

### 6.1 Nominal feasibility

| Fixture | Runs | True pose | Symmetry-equivalent | Accepted, inaccurate | Rejected | Max displacement (mm) | Max rotation (rad) | Coarse RMSE (mm) |
|---|---|---|---|---|---|---|---|---|
| L-prism | 5 | 5 | 0 | 0 | 0 | 0.079 | 0.0029 | 1.257-1.377 |
| box | 5 | 2 | 3 | 0 | 0 | 0.072 | 0.0019 | 1.259-1.405 |

10 of 10 geometric successes (exact 95 percent interval 0.69-1.00). Maximum displacement is at
least 8.5 times smaller than the threshold h. On the box, 3 of 5 recovered poses are
symmetry-equivalent: the surface fit is correct, the physical orientation is ambiguous.

### 6.2 Comparative ICP evaluation

Controlled local registration (identical inputs and initial pose; 6 mm correspondence distance).
Each cell below has **four runs per method and condition** (two fixtures, two replicates); a method
has eight runs over both conditions. The displacement column is the median over the accepted runs
of the cell (four for every clean cell; for the 5 % outlier cells of the two point-to-point methods
it is the single accepted run). Iterations are medians over the same accepted runs. The runtime
column is the wall-clock median over all four runs of the cell, rejected runs included, from an
unoptimized build (section 6.4).

| Condition | Method | L-prism | box | Rejected | Median max displacement (mm) | Median iterations | Median runtime (s) |
|---|---|---|---|---|---|---|---|
| clean | Eigen point-to-point | 2/2 | 2/2 | 0 | 0.061 | 52 | 1.72 |
| clean | Open3D point-to-point | 2/2 | 2/2 | 0 | 0.061 | 52 | 2.54 |
| clean | Open3D point-to-plane | 2/2 | 2/2 | 0 | 0.007 | 10 | 1.32 |
| clean | Trimmed point-to-point | 2/2 | 2/2 | 0 | 0.058 | 65 | 2.80 |
| 5% outliers | Eigen point-to-point | 1/2 | 0/2 | 3 | 0.106 | 52 | 0.81 |
| 5% outliers | Open3D point-to-point | 1/2 | 0/2 | 3 | 0.106 | 52 | 1.20 |
| 5% outliers | Open3D point-to-plane | 2/2 | 2/2 | 0 | 0.088 | 10 | 1.42 |
| 5% outliers | Trimmed point-to-point | 2/2 | 2/2 | 0 | 0.059 | 70 | 3.28 |

The 0.061 mm median of the two point-to-point methods is therefore a median over four clean runs
per method, not over eight. All six rejections are `Diverged` ICP outcomes; no accepted run was
inaccurate. Automatic pipeline on clean inputs (4 runs per method, the coarse result is identical
for all methods):
all four methods gave 4/4 geometric successes (L-prism 2 true pose of 2; box 1 true pose and 1
symmetry-equivalent of 2), maximum displacement 0.098 mm (Eigen and Open3D point-to-point),
0.012 mm (point-to-plane) and 0.079 mm (trimmed). With two replicates per cell and fixture these
counts show that the methods agree on clean inputs and that the trimmed and point-to-plane
methods completed all 5 percent outlier cases of the controlled comparison; they do not
establish a ranking.

### 6.3 Robustness characterization (automatic pipeline, trimmed ICP)

| Category | Cell | L-prism | box | True pose | Symmetric | Rejected | Screening rule |
|---|---|---|---|---|---|---|---|
| intended | noise 0.005 mm | 2/3 | 2/3 | 2 | 2 | 2 | not met |
| intended | noise 0.03 mm | 2/3 | 2/3 | 3 | 1 | 2 | not met |
| intended | outliers 1% | 2/3 | 2/3 | 2 | 2 | 2 | not met |
| intended | support face removed | 0/3 | 0/3 | 0 | 0 | 6 | not met |
| intended | 24000 points | 3/3 | 2/3 | 4 | 1 | 1 | not met |
| intended | combined: intended | 0/3 | 0/3 | 0 | 0 | 6 | not met |
| boundary | noise 0.1 mm | 2/3 | 3/3 | 3 | 2 | 1 | not met |
| boundary | outliers 2% | 2/3 | 2/3 | 2 | 2 | 2 | not met |
| boundary | outliers 5% | 1/3 | 0/3 | 1 | 0 | 5 | not met |
| boundary | 1500 points | 3/3 | 3/3 | 4 | 2 | 0 | met |
| boundary | combined: boundary | 0/3 | 0/3 | 0 | 0 | 6 | not met |
| severe | outliers 15% | 0/3 | 0/3 | 0 | 0 | 6 | not met |
| severe | single view | 0/3 | 0/3 | 0 | 0 | 6 | not met |
| severe | combined: severe | 0/3 | 0/3 | 0 | 0 | 6 | not met |

Aggregates of the screening matrix (not nominal rates): intended 17/36, boundary 16/30,
severe 0/18 geometric successes. There were no incorrect acceptances in the 84 runs: every
non-success was an explicit rejection. The noise, outlier (up to 5 percent) and 24000-point cells
failed through rejections at the coarse RMSE bound (see 6.5); small changes of the input
(for example noise of 0.005 mm, far below the 3 mm voxel, on the same replicates that passed
without noise) moved individual cases across that bound.

### 6.4 Registration accuracy and runtime

Accepted correct runs (symmetry-adjusted whole-part maximum displacement):

| Set | Protocol | Runs | Median (mm) | Max (mm) | Max rotation (rad) | Min margin to h |
|---|---|---|---|---|---|---|
| nominal | automatic | 10 | 0.045 | 0.079 | 0.0029 | 8.5 |
| comparative | controlled local | 26 | 0.066 | 0.106 | 0.0040 | 6.4 |
| comparative | automatic | 12 | 0.053 | 0.098 | 0.0035 | 6.9 |
| boundary | automatic | 33 | 0.047 | 0.268 | 0.0104 | 2.8 |

Runtime (wall-clock, single thread, **unoptimized build without optimization flags**; rejected
runs stop at the failing component). The aggregates differ in population and must not be mixed:
the controlled-local rows include both conditions (clean and 5 % outliers) and all four methods;
the per-method medians below cover both conditions (eight runs per method); the clean-only medians
are those of the table in section 6.2 (four runs per method and condition). Release-build timings
of the production command are in `docs/final_system_verification.md` §7 and are not comparable.

| Set | Protocol | Runs | Mean (s) | Median (s) | Max (s) | Median accepted (s) | Median rejected (s) |
|---|---|---|---|---|---|---|---|
| nominal | automatic | 10 | 1.83 | 1.92 | 2.39 | 1.92 | - |
| comparative | controlled local | 32 | 1.98 | 1.66 | 4.56 | 2.05 | 0.85 |
| comparative | automatic | 12 | 1.53 | 1.45 | 2.37 | 1.45 | - |
| boundary | automatic | 84 | 1.33 | 0.34 | 12.82 | 2.06 | 0.19 |

Controlled local medians over both conditions (eight runs per method, rejected runs included):
Eigen 1.48 s, Open3D point-to-point 2.19 s, Open3D point-to-plane 1.36 s, trimmed 3.06 s
(including normal estimation for point-to-plane). The automatic pipeline takes a median of
0.39 s at 1500 points and 10.1 s at 24000 points (the boundary cells of those sizes: six runs
each, two fixtures and three replicates, accepted and rejected runs).

### 6.5 Failure mechanisms

Of the 51 rejected boundary runs, all were rejected at global registration: 23 at the coarse
inlier RMSE bound (coarse RMSE 1.524-2.017 mm against the 1.5 mm limit; accepted boundary runs
had 1.205-1.500 mm), 20 for insufficient feature correspondences and 8 for a coarse fitness
below the floor. Insufficient correspondences occurred for the single view (6 runs), 15 percent outliers (4) and
the support-face and combined cells (10). Noise, outliers up to 5 percent and the 24000-point
case were rejected only at the coarse RMSE bound (apart from combinations). The six comparative rejections were diverged point-to-point ICP runs
under 5 percent outliers. Earlier observations that remain relevant (read from the earlier
benchmark files before they were removed; incomplete, duplicate and preliminary executions were
not analysed):

- With the non-restrictive 3 mm coarse bound of an earlier baseline, all 8 accepted-but-
  inaccurate automatic results (5 percent outliers: marginal rotation exceedance of
  0.0157-0.0235 rad against 0.0154 rad; one oblique single view: flipped pose, about 179 degrees
  and 30 mm) had a coarse RMSE of 1.61-1.97 mm; none occurred with the 1.5 mm bound. A rejected
  2 mm voxel variant nevertheless accepted 2 inaccurate results under the single view with
  that bound, so the bound is not a guarantee.
- Controlled local ICP accepted inaccurate poses under 15 percent outliers, under combined
  imperfections and for a one-axis view of about 26 percent of the surface (0.009-0.025 rad,
  0.9-1.3 mm); trimmed ICP was not immune (4 cases). That a weakly constrained geometry explains
  the one-axis cases is an interpretation the data do not verify.
- Combined imperfections and 5 percent outliers frequently ended in `InsufficientGeometry` at
  scan preprocessing in the earlier baseline, which motivated the scan-only exclusion; 30
  percent outliers and the one-axis view were rejected in every earlier run.
- Earlier evidence for the selected configuration covered the L-prism only. On the box, 4 of
  10 earlier clean baseline runs gave the true pose and 6 a symmetry-equivalent pose.

### 6.6 Numerical and failure-result integrity

Checked on every one of the 138 runs: no NaN or Inf in any result cell; every accepted
transform finite, with orthonormality error at most 3.6e-14 and determinant error at most
4.3e-14 (bound 1e-12; see below); every rejected run reported a failing component and
outcome, and left the caller's result object, set to a sentinel transform before the call,
unmodified (no usable transform delivered); 0 inconsistencies between acceptance and result
class. Verdict behaviour after a registration failure is not evaluated in this benchmark. It is
covered by the registration-failure fixtures and the `inspect` command checks
(`docs/inspection_validation.md`, `docs/final_system_verification.md` §6): a registration failure
yields `verdict: null` and never PASS or FAIL.

The bound 1e-12 is the rotation tolerance of `RigidTransform` and of the ICP configuration. It
replaces the default multiplier c = 100 of SPEC §15.1 (2.2e-14) with written justification in
the test source: an accepted rotation is the product of up to 1000 incremental rotations; the
observed errors, up to 4.3e-14, exceed the default, and 1e-12 leaves a safety factor of about
23. These numerical bounds are independent of the accuracy labels and of any manufacturing
tolerance (SPEC §12).

## 7. Figures

- `docs/figures/automatic_registration_by_condition.svg`: automatic registration outcomes per
  condition and fixture (true pose, symmetry-equivalent, accepted-inaccurate, rejected).
- `docs/figures/comparative_icp.svg`: controlled local and automatic outcomes per ICP method and
  the accuracy of accepted correct runs (rejected runs are not plotted; their number is printed).
- `docs/figures/registration_runtime.svg`: runtime per method (controlled local) and per
  condition (automatic); rejected runs are drawn hollow.

The figures are written by the analysis script as dependency-free SVG; their numbers are the
tables above. They were validated as well-formed and deterministic; they have not been rendered
and visually inspected.

## 8. Reproduction

```
cmake --build build-tests -j                      # an existing CMake build directory (SPEC §20)
scripts/run_registration_benchmark.sh nominal     results/benchmark/nominal     build-tests/registration_benchmark
scripts/run_registration_benchmark.sh comparative results/benchmark/comparative build-tests/registration_benchmark
scripts/run_registration_benchmark.sh boundary    results/benchmark/boundary    build-tests/registration_benchmark
python3 -I scripts/analyze_registration_results.py results/benchmark docs/figures > summary.md
python3 -I scripts/analyze_registration_results.py --selftest
```

`registration_benchmark --set <set> --plan-only` prints the plan counts without executing. The
output roots must not exist. Timing columns are the only non-reproducible columns; all other
columns are repeatable in the same build under `OMP_NUM_THREADS=1` (SPEC §14).

## 9. Known limitations

- Two simple 40 x 25 x 10 mm fixtures; synthetic scans only (isotropic Gaussian noise, uniform
  outliers, facing-only or support-face coverage filters, no occlusion, no systematic scanner
  error). The CAD target is sampled with the same count as the scan.
- 3 to 5 runs per fixture and cell: the results are descriptive and have wide uncertainty.
- Sensitivity near the coarse RMSE bound: noise of 0.005 to 0.03 mm, 1 to 2 percent outliers,
  24000 points and removal of the support face each caused rejections of individual cases; removal
  of the support face or a single view caused rejection in all cases. The prototype is therefore
  not shown to be robust to these conditions, and no operating envelope is declared.
- The box pose is determined only up to its three verified two-fold rotations.
- Pose accuracy is not dimensional accuracy: the criteria are about 0.67-0.74 mm and 0.8-0.9
  degrees, far coarser than manufacturing tolerances; clean residuals were below 0.08 mm and
  0.003 rad. Defect preservation, deviation computation and verdict behaviour are not evaluated
  here; see `docs/registration_metrology_validation.md` and `docs/package_inspection_demo.md`.
- Poses are limited to rotations of at most 90 degrees and translations of at most 25 mm per axis.
- Registration suitability for a specific part and tolerance is not established by this
  benchmark; the demonstration in `docs/package_inspection_demo.md` shows an accepted registration
  that is not suitable for the stated tolerance.
- The timings of this document come from an unoptimized build (section 6.4).

## 10. Independent qualification

Not executed. The screening criteria for the intended conditions were not met (0 of 6 intended
cells), so the planned independent qualification was not run, no operating envelope is declared,
and the criteria were not changed. The qualification-specific plan and its configuration were
removed from the benchmark; the reusable benchmark infrastructure is retained.

## 11. Earlier demonstration executables

Two validation executables predate the benchmark. Both are validation code: they may use `sim` and
ground truth (SPEC §10.4), they are not part of the inspection path, and the registration
components they call receive only the two clouds, an initial transform where applicable and the
explicit configuration. Neither makes an operating-envelope claim, and the benchmark of sections 5
to 8 supersedes both for evaluation purposes.

| Executable | Status in the current repository |
|---|---|
| `registration_demo` | Built and covered by a CTest target (`registration_demo_tests`); the reproduction command below is supported |
| `auto_registration_validation` | **Superseded.** Its command in section 11.2 is a historical reproduction record, not the supported evaluation entry point (the benchmark of section 8 is) |

### 11.1 `registration_demo` (current)

Controlled local-registration demonstration of the custom Eigen point-to-point ICP on the asymmetric
L-prism fixture (`data/fixtures/`). The initial pose is constructed from the recorded true
transform and a declared perturbation, so the experiments are not blind-initialization tests.
Cases cover exact point pairing, exact pairing with several perturbations and an independent
target sample. Per case it writes the CAD and scan clouds as PLY, `convergence.csv` and
`registration_summary.json` (the completion marker). The frame, scale and output-safety
conventions are documented in `include/validation/registration_demo.hpp`.

```
scripts/run_registration_demo.sh [build/registration_demo] [results/registration_demo]
```

The script runs the demonstration twice (second run into `<root>_repeat`) and compares every
artifact byte for byte. The output root must not exist. Unit coverage:
`tests/validation/test_registration_demo.cpp` (CTest target `registration_demo_tests`).

### 11.2 `auto_registration_validation` (superseded)

Integrated global-to-local registration (FPFH, RANSAC, then Eigen, Open3D point-to-point or Open3D
point-to-plane ICP) on one L-prism sample pair, RANSAC seeds 101 to 110, two coarse-RMSE
configurations (A and B). The declared configuration and the acceptance criteria are written at
the head of `src/validation/auto_registration_validation.cpp` and were not adjusted after
observation. The result is a set of observations on one fixture, not a robustness benchmark and
not a success-rate claim (SPEC §8.6, §16.1, §22 item 13). It writes `summary.txt`, `per_run.csv`
and PLY clouds per seed, configuration and method. The raw outputs are git-ignored and are not
retained in the repository; no table of its results is kept in the documentation, and the
benchmark of this document is the retained evidence for automatic registration.

Historical reproduction record:

```
scripts/run_auto_registration_validation.sh [build/auto_registration_validation] [results/auto_registration]
```

The output root must not exist and `OMP_NUM_THREADS=1` is set for the run only. The executable has
no dedicated test target. Its declared baseline configuration and other shared helpers were
extracted unchanged into `validation_helpers`, which the registration benchmark (including the
frozen configuration of section 3) and the package tests also use; those helpers are not part of
the utility. The reproducible entry point for automatic registration evaluation is the benchmark of
section 8.
