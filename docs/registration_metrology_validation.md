# Registration-induced metrology experiments

Exploratory synthetic characterization of how alignment error propagates into surface deviation,
tolerance classification, defect regions and verdicts; whether rigid ICP refinement absorbs real
geometric defects; how an automatically estimated alignment performs downstream; and the runtime of the
metrology and inspection components (SPEC §16.1, §16.3). It is not an industrial qualification, not a
physical scanner accuracy statement and not a registration qualification: **no automatic registration
operating envelope has been qualified** (`docs/registration_evaluation.md`, SPEC §16.4), and nothing here
changes that. No empirical threshold is enforced (SPEC §16.3, §22.13). The inspection parameters are
fixed experiment parameters, not production defaults or manufacturing specifications (SPEC §12,
§24 D7). Nothing in this document is tuned to observed results.

Section 1 was recorded before the first execution of the pilot and of the full matrices. Later sections
report what was observed. Completed registration and scan-quality experiments are cited, not repeated.

## 1. Design and expectations (recorded before execution)

### 1.1 Baseline and reused evidence

Historical baseline of this study: commit `fb949ca`, with both configured builds (`build`,
`build-tests`) passing 14 of 14 CTest suites (642 test cases in each) before the experiments were
added. These counts describe that baseline only; the final source has 15 CTest targets and 745
test cases (`docs/final_system_verification.md` §4). Reused, not repeated: the 330 scan-quality runs in 66 cells (`docs/scan_quality_validation.md`),
the registration evaluation and the comparative ICP evidence (`docs/registration_evaluation.md`), the
analytic deviation validation (`docs/deviation_validation.md`) and the six verdict fixtures
(`docs/inspection_validation.md`). The documented Float32 nearest-triangle candidate limitation
(SPEC §6.10) is preserved, not re-characterized; the numerical bound `B = 100 ε s` and guard `2B`
(SPEC §15.1) are conventions of the fixtures, not an accuracy bound.

### 1.2 Fixed configuration

| Item | Value |
|---|---|
| Inspection parameters | those of `docs/scan_quality_validation.md` §1.1: symmetric tolerance 0.25 mm (inclusive), cluster radius 1.0 mm, **minimum region support 25 connected exceedance points**, coverage 5000 samples / seed 7 / radius 1.0 mm / minimum 3 points / minimum fraction 0.95, no ROI |
| CAD fixtures | `package_box_40x25x10.stl` (A, B, C, D; `SIGNED` mode), `l_prism_40x25x10.stl` (C) |
| Box defect centre | face 3, barycentric (0.25, 0.25, 0.5), **(10, 12.5, 10) mm** on the top face (checked at run time) |
| L-prism defect centre | (10, 9, 10) mm on the top face, located on a top triangle with strictly positive barycentric weights (checked at run time) |
| Gaussian profile | shifted, renormalized Gaussian truncated at R, σ = R / 2.5 (as in the scan-quality experiments) |
| Flat profile | constant displacement for every sample of the coplanar patch with r ≤ R; amplitude must be negative (simulator constraint) |
| Alignment in A, B, D | the demo transform of the scan-quality group A (non-trivial rotation and translation) |
| Threads / build | `OMP_NUM_THREADS=1`; the existing `build` directory, **configured without optimization flags** (`CMAKE_BUILD_TYPE` and `CMAKE_CXX_FLAGS` are empty), so absolute runtimes are not representative of an optimized Release build |
| Seeds | sampling 1000 + k, noise 2000 + k (k = 1..5, as in the scan-quality experiments); experiment C: 50000 + 1000 k + stream (cad 1, scan 2, noise 3, pose 5, ransac 7); fixed CAD reference cloud of B: 20000 points, seed 5000 |

Numerical consistency bound, guard and manufacturing tolerance are separate domains with no shared
constant (SPEC §12).

### 1.3 Transformation conventions

`T_scan_to_cad` maps scan points into the CAD frame (SPEC §2). A perturbation is a rigid transform
`ΔT` acting on **CAD coordinates** (left perturbation) and the estimated alignment is

`T_est = ΔT ∘ T_true`, i.e. `p_est = ΔT(p_true)` with `p_true = T_true p_scan`.

A rotation `R = R(a, θ)` about the CAD point `c`, followed by the translation `δt`, is
`ΔT(p) = R (p − c) + c + δt = R p + (c − R c + δt)`. The same rigid motion expressed about another
centre `c′` has the translation parameter **`δt′ = δt + (R − I)(c′ − c)`**. The focused test
`MetrologyTransforms.RotationCentreRepresentationIdentity` verifies this identity and verifies that
the opposite sign gives a different transform. The parameters depend on the centre; the
displacement field does not, which is why displacements, not parameters, are reported.

Four quantities are kept apart:

| Quantity | Definition |
|---|---|
| exact rigid displacement | `δp = p_est − p_true = (R − I)(p − c) + δt` (vector and norm) |
| first-order displacement | `δp₁ = δt + ω × (p − c)`, `ω = θ a`; the residual `‖δp − δp₁‖` is O(θ² ‖p − c‖) |
| normal displacement | `δn = δp · n`, only where a unique closest face exists (below) |
| actual signed-distance change | `Δd = sd(p_est) − sd(p_true)` (independent analytic box SDF) and the pipeline value `d̂_est − d̂_ref` (determined signs) |

`Δd = δn` holds on **face-interior points**: points whose closest feature is the same face in both
alignments, with the closest foot strictly inside that face (analytic classification with tolerance
1e-9 mm). Edge, corner, equidistant (ambiguous) and feature-changed points are counted and reported
separately; no unique normal is assigned to them (`feat_*` columns; they sum to the valid pairs).

### 1.4 Experiment A: alignment sensitivity (box, N = 20000, noise-free)

Scan conditions: **D0** defect-free; **D1** flat pocket −0.5 mm, R 2.5 mm; **D2** Gaussian bump +0.35 mm,
R 5 mm. Perturbations (centre "bbox" = (20, 12.5, 5) mm, "origin" = (0, 0, 0)):

| id | perturbation | D0 | D1, D2 |
|---|---|---|---|
| P01 | +z translation 0.05 mm | ✓ | |
| P02 | +z translation 0.15 mm | ✓ | ✓ |
| P03 | +z translation 0.30 mm | ✓ | ✓ |
| P04 | −z translation 0.15 mm | ✓ | ✓ |
| P05 | −z translation 0.30 mm | ✓ | ✓ |
| P06 | +x translation 0.30 mm | ✓ | |
| P07 | x-axis rotation 1° about bbox | ✓ | |
| P08 | y-axis rotation 1° about bbox | ✓ | ✓ |
| P09 | z-axis rotation 1° about bbox | ✓ | |
| P10 | y-axis rotation 1° about origin | ✓ | ✓ |
| P11 | y-axis rotation 0.25° about bbox | ✓ | |
| P12 | y-axis rotation 0.5° about bbox | ✓ | |

12 perturbations on D0 plus 6 on each of D1 and D2 = 24 configurations × 5 seeds = **120 perturbed
inspections**, plus **15 true-alignment reference inspections** (row `P00`, an identity perturbation
that also acts as a zero-change check). Every perturbed inspection reuses the identical scan and
identical inspection parameters of its reference; alignment is the only controlled variable. No
perturbation equals the tolerance (such a value would test round-off, not alignment). Rotation of 1°
is 17.5 mrad; the registration evaluation observed up to 0.0104 rad (0.6°) in boundary cells and
typically about 0.003 rad.

**Reference labels** (as in the scan-quality study): geometric defect membership (a defect identifier is
present); *underlying exceedance* (the analytic distance of the noiseless defected point exceeds the
band by more than the guard); *observed exceedance* (the analytic distance of the aligned scan point,
here the point actually evaluated). The classifier agreement with the observed exceedance is a
correctness check (`m1_misclassified`); the comparison with the underlying exceedance is the
alignment-induced classification error (`m2_*`). A region is **localizing** when at least 50 % of its
members are geometric members (a descriptive association rule, not proof of violation detection);
**violation-detecting** when at least 50 % of its members are underlying exceedances; otherwise
**artificial** (no majority of underlying exceedances; here alignment-induced). The sampled and continuum
component references are kept separate where they apply: in this noise-free design the sampled
exceedance defines the label; the continuum amplitude is stated in each condition. PASS, FAIL,
INCONCLUSIVE and INSUFFICIENT COVERAGE are kept distinct.

**Populations.** *Pairs*: points with a valid measurement in both alignments. *G*: geometric defect
members. *U*: unaffected points (not members). *Signed*: determined sign in both alignments.
*E* (eligible for the attenuation): G with a determined sign in both alignments. All unresolved,
ambiguous and unavailable counts are in the rows (`unresolved`, `sign_ambiguous`, `cls_*_unresolved`).

**Attenuation.** With `s = sign(amplitude)`, `peak_true = max_E s·d̂_true`, `peak_est = max_E s·d̂_est`,

`atten_peak = 1 − peak_est / peak_true` (defined only when `peak_true > 0`), and
`atten_mean = 1 − mean_E(s·d̂_est) / mean_E(s·d̂_true)` (defined only when the denominator is > 0).

Values are never clipped. A negative value is amplification of the corresponding statistic; a value above
one means that the aggregate directional statistic is reversed (not necessarily every point). The
eligible population is reported (`elig_signed_pairs`, `geo_points`), so changes in it are visible.

### 1.5 Experiment B: ICP defect absorption (box, N = 20000, noise-free)

**Experimental initialization, not an operational registration procedure:** the ICP is started at the
known true alignment so that later pose drift is attributable to the ICP objective, the sampling and the
defect geometry, not to global registration. Conditions at the box defect centre (10, 12.5, 10) mm:

| id | defect |
|---|---|
| C0 | none (paired defect-free control) |
| Lp | localized flat pocket, R 2.5 mm, −0.5 mm |
| Lb | localized Gaussian bump, R 2.5 mm, +0.5 mm |
| Wd | distributed Gaussian dent, R 9 mm, −0.5 mm |
| Wb | distributed Gaussian bump, R 9 mm, +0.5 mm |
| F | flat pocket of R 35 mm, −0.5 mm: every top-face sample (the farthest corner is 32.5 mm from the centre) is displaced |

F is an idealized extreme: it is the displacement of the **top-face sample population** along the
outward normal, not necessarily a physically consistent thinner solid. Every profile is accepted by the
existing simulator without modification (checked by the pilot). Five seeds give **30 scans**; each is
registered by two ICP variants (**60 ICP attempts**) and inspected under the true alignment and after each
accepted ICP (**up to 90 inspections**):

* M1: the selected trimmed point-to-point ICP (frozen configuration: 6 mm correspondence distance,
  retained fraction 0.90, at least 20 retained correspondences, RMSE-increase tolerance 0.15 mm);
* M2: the custom Eigen point-to-point ICP (non-robust comparator, same correspondence distance). One
  comparator tests whether trimming changes the absorption; it is not a ranking of implementations.

Scan sampling seeds and the **CAD reference cloud (20000 area-weighted points, seed 5000, shared by all
runs)** are matched across conditions, so C0 is the sampling-only control; the paired fingerprint
discipline of the scan-quality experiments applies (the same sampling seed gives the same sample
identities and nominal positions; a defect displaces only its patch).

**Pose measures.** For two alignments `A`, `B` (both `T_scan_to_cad`) the relative transformation in the
CAD frame is `Δ = T_A ∘ T_B⁻¹` (identity for equal alignments). It is reported by the geodesic rotation
angle of `Δ` (never a difference of angles), the displacement of the bbox centre `c0 = (20, 12.5, 5)`, the
displacement vector and norm at the defect centre (10, 12.5, 10), and the RMS and maximum displacement of
the scan points `‖T_A p − T_B p‖` (origin independent). `truth_*`: ICP against the true alignment (pose
error, sampling drift plus any defect effect). `ctrl_*`: the same ICP variant on the defective scan
against the same variant on the C0 control of the same seed (**defect-induced bias**: the sampling
identities are matched, so sampling-induced drift is common to both).

**Deviation measures** (against the same scan inspected with the true alignment): signed `d̂_ICP − d̂_true`
and unsigned `a_ICP − a_true` on G and U (RMS, maximum), attenuation of the peak and of the mean over E
(§1.4), the number of geometric members and of unaffected points classified out of tolerance in each
alignment, in→out and out→in counts, accepted regions, artificial regions, verdicts. The unaffected
population keeps the deviation of every non-member (`unaff_dev_*`). The ICP residual (`icp_rmse_mm`) is
recorded for reference only; reduced residual is not accuracy.

**Observability (qualitative intuition only, not a computed stiffness or conditioning analysis).** The
box has three orthogonal face-normal directions, so a rigid motion is constrained in every direction,
but the face areas differ (z-faces 2000 mm², y-faces 800 mm², x-faces 500 mm²), so some directions are
supported by more surface than others. A defect on the top face acts mostly on the z translation and the
two tilts. The three two-fold rotational symmetries of the box do not matter for refinement started at
the true pose; they matter in experiment C.

### 1.6 Experiment C: automatic registration and inspection (N = 24000)

Fixtures: L-prism (asymmetric, no verified symmetry) and box (three verified two-fold symmetries).
Conditions: clean defect-free; clean with a flat pocket −0.5 mm, R 2.5 mm; the pocket with Gaussian noise
σ = 0.03 mm (an existing intended noise cell of the registration evaluation). Outliers are not used (any
outlier blocks PASS regardless of alignment). Five seeds → **30 attempts**. Scans are generated with the
benchmark's intended pose range (rotation up to 90°, translation up to 25 mm per axis); registration
receives only the scan cloud, a 24000-point CAD cloud and the **frozen** automatic configuration
(`make_frozen_auto_parameters`, trimmed ICP), untuned. This is the **original registration
acceptance policy**, with the coarse inlier RMSE bound of 1.5 mm; the sampling-aware candidate policy of
`docs/package_inspection_demo.md` §9 was developed later and is not used in this experiment, so the
rejections of section 2.4 are rejections under the original policy and do not transfer to the
candidate policy. 24000 points is an existing evaluated density
(boundary cell); at 6000 points the pocket holds about 36 samples and the coverage estimate is near its
limit.

Per attempt: *attempted*, *accepted* (`AutoRegistrationOutcome::Success`) or *rejected* with the failed
component and its component outcome. Accepted alignments are labelled by the existing assessment
(§16.4 criteria): **true pose**, **symmetry-equivalent** or **inaccurate**. A rejected attempt stays in the
denominator, has no pose label, no downstream measurement and no verdict (`verdict: null`, SPEC §8.5);
no ground-truth transform is ever used as an operational fallback. A separate **true-alignment
inspection of the same scan is computed for scientific comparison** and is labelled `ref_*` (never used
operationally). Physical defect localization is evaluated in the **true CAD frame** (`loc_err_mm`: the
centroid of the region with most geometric members against the true defect centre). A symmetry-adjusted
localization (`loc_err_sym_adjusted_mm`, with `symmetry_applied`) is reported separately and is only a
validation comparison: an accepted symmetry-equivalent box alignment may be a geometrically valid fit of
the CAD while placing the defect at its symmetric image; no symmetry correction is applied to any
operational input. Because the L-prism has no analytic distance in the harness, the underlying-exceedance
columns of experiment C are `NA` for it; paired comparisons against the true alignment are available for
both fixtures.

### 1.7 Experiment D: runtime

Box, sizes N ∈ {5000, 20000, 80000, 320000}; noise-free and Gaussian noise σ = 0.125 mm (about 4.5 %
exceedances, exercising the defect grouping; the existing noise null); the demo alignment. Per cell one
warm-up and three measured repetitions: **32 passes, 8 warm-ups and 24 measured**. Each pass times with
`std::chrono::steady_clock`, through public interfaces only (no production instrumentation): distance-index
build, unsigned deviation, signed deviation, tolerance classification, population (ledger), defect
grouping, coverage, verdict, the full inspection orchestration, report model, JSON and HTML
serialization. The orchestration repeats the population, grouping, coverage and verdict work, so its time
**overlaps** those components and the component times are **not summed into an end-to-end runtime**.
Median, minimum and maximum of the measured passes are reported. Peak resident set size is the
process-level value from `/usr/bin/time -v` of one process per size (it covers the scan, the records and
the report, and is not a per-component figure). Timing files are separate from the deterministic
result files. Registration runtime is taken from the existing evidence (`docs/registration_evaluation.md`
§6.4) and from the registration times recorded in experiments B and C.

### 1.8 Expectations (predictions, not acceptance requirements)

First-order estimates for the box (tolerance 0.25 mm; z-faces carry 60.6 % of the points, the x-faces
15 %, the y-faces 24 %). They are predictions; a different observed outcome is a finding, not a defect.

* **A, D0.** A face-interior point moves by `δn` in distance, not by `‖δp‖`; the tangential part of a rigid
  displacement does not change the distance except near edges. Translations of 0.05 and 0.15 mm (P01,
  P02, P04) and rotations with a maximum normal displacement below 0.25 mm (P07: 0.22 mm; P11: 0.087 mm;
  P12: 0.17 mm) give PASS. The translations of 0.30 mm (P03, P05, P06) and the 1° rotations about y or
  z (P08, P09: 0.35 mm at the far ends, onset at 14.3 mm from the axis) and P10 (0.70 mm) displace the
  faces normal to the shift beyond the band and give accepted artificial regions and FAIL on a
  defect-free part (false alarm). Exceedance sets: P03, P05 the two z-faces; P06 the two x-faces;
  P08 four patches at the far ends of the z-faces; P09 four patches on the y-faces; P10 the far 64 % of
  the z-faces.
* **A, D1 (pocket, peak 0.50 mm).** ±0.15 mm z-translation attenuates (+z: `atten_peak` about 0.30) or
  amplifies (−z: about −0.30) the peak without changing FAIL. At 0.30 mm the +z shift moves the pocket
  to −0.20 mm (within tolerance, genuine exceedance masked) while the surrounding surface exceeds, so
  the FAIL then arises from artificial regions. P08 shifts the pocket by +0.17 mm (attenuation about
  0.35) and P10 by −0.17 mm (amplification about −0.35).
* **A, D2 (bump, sampled peak about 0.34 mm).** P04 (−0.15 mm) lowers the peak below the band: the
  genuine defect is masked and **PASS (a missed detection)** is predicted in every seed; P02 (+0.15 mm)
  amplifies it (about −0.43); P10 lowers it (about 0.5, masked) while far parts of the top face exceed
  (artificial FAIL).
* **A, general.** The pipeline signed and unsigned values reproduce the analytic distance of the aligned
  point to round-off (algorithm error about 1e-15 mm, Float32 near-tie exceptions as documented); on
  face interiors `Δd − δn` is at round-off; edge, corner and feature-changed points deviate from `δn`.
  The exact and first-order displacements coincide for translations and differ by O(θ²) for rotations.
* **B.** Sampling-only drift (C0) is of the order of the earlier clean ICP displacements (about
  0.05–0.1 mm at 6000 points; the density here is higher). A localized defect (Lp, Lb) affects a small
  part of the registered surface and is expected to be attenuated little compared with the sampling
  drift; the distributed defects (Wd, Wb) are expected to be absorbed more; F, which displaces the whole
  top-face population, is expected to be absorbed most, with artificial deviations of the same order on
  the unaffected faces. Positive and negative cases are expected to differ in the sign of the absorbed
  shift. No direction is predicted for the trimmed against the Eigen variant. Reduced ICP residual is not
  expected to imply a smaller deviation error.
* **C.** No success rate is predicted and the earlier rejection counts are not assumed to repeat under
  these conditions. For accepted true-pose alignments, downstream measurements are expected to differ from
  the true-alignment reference at the level of the registration error (tenths of a millimetre at most, as
  observed); an accepted symmetry-equivalent box alignment is expected to leave the surface deviations of
  a defect-free scan unchanged and to move a defect to its symmetric image (large `loc_err_mm`, small
  `loc_err_sym_adjusted_mm`).
* **D.** The per-point components (unsigned and signed deviation, classification) are expected to grow
  roughly linearly with N; the distance index of the 12-triangle box is independent of N; grouping
  depends on the number of exceedances (negligible without noise).

### 1.9 Limitations

One planar box for A, B and D, with analytic distance; the L-prism only in C (no analytic reference
there). Noise-free scans in A and B (noise and alignment are not combined). One amplitude per defect in B
(linearity is not tested). Five seeds give wide intervals (5 of 5 has an exact 95 % lower bound of 0.48),
so cell differences of one or two runs are not reliable. ICP started at the true pose says nothing about
convergence from a realistic initial offset. Experiment C is a small illustration; it does not establish
an operating envelope. Timings come from an unoptimized build on a shared WSL2 machine. Everything is
synthetic: no physical scanner accuracy, qualification or production readiness is implied.

### 1.10 Reproduction

```
cmake --build build -j4 --target registration_metrology_experiments
scripts/run_registration_metrology_experiments.sh build/registration_metrology_experiments results/metrology
```

Outputs (git-ignored under `results/`): `experiment_config.json`, `alignment_runs.csv`,
`absorption_runs.csv`, `auto_runs.csv`, `runtime_results.csv` (deterministic) and `*_timing.csv`,
`runtime_N*.time` (not deterministic).

## 2. Results

Seed 1 of every path was executed twice as a pilot, then the full matrices were executed once. All
numbers come from `scripts/analyze_registration_metrology_results.py`; the complete tables are
`results/metrology/tables.md` (git-ignored). With five seeds per cell the results are exploratory; they
are not a qualification and no result is a statement about other geometry, parameters or real scanners.
The pilot produced no accounting violation and showed that every defect profile of experiment B is
accepted by the simulator and that the L-prism defect location is valid; no condition, parameter or
expectation was changed after the pilot or after the full runs.

### 2.1 Execution

| Item | Value |
|---|---|
| Pilot | seed 1 of every path (A: D0, D2; B: all six conditions; C: both fixtures, pocket condition; D: N = 5000); executed twice, 108.4 s and 109.8 s wall; `alignment_runs.csv`, `absorption_runs.csv`, `auto_runs.csv`, `runtime_results.csv` and `experiment_config.json` byte-identical |
| A | 15 scans, 135 inspections (15 reference rows `P00`, 120 perturbed); 1 min 39 s wall; 135 rows × 124 columns |
| B | 30 scans, 60 ICP attempts (all 60 accepted by the ICP quality gates), 90 inspections (30 true-alignment reference, 60 after ICP); 5 min 04 s wall; 60 rows × 142 columns |
| C | 30 automatic registration attempts (22 accepted, 8 rejected) with 30 true-alignment reference inspections and 22 downstream inspections; 5 min 21 s wall; 30 rows × 135 columns |
| D | 8 cells (4 sizes × 2 conditions), 32 passes (8 warm-ups, 24 measured); one process per size, 2.6 s / 9.3 s / 35.5 s / 150.9 s wall for N = 5000 / 20000 / 80000 / 320000 |
| Total | 15 min 23 s wall (15 min 19 s user), single thread, existing build without optimization flags; 416 KB of results; peak resident set size 55–59 MB for A, B, C and 381 MB for N = 320000 |
| Accounting | per-run identities held in every run (a violation aborts the run); no non-finite value was written; no run was unresolved at the classification level in A and B (`unresolved` 0); classifier agreement with the analytic classification of the observed point: 0 misclassified points in 135 + 60 rows |

Float32 candidate-selection limitation (SPEC §6.10), observed again: in 13 of the 135 rows of A
(all in seed 5, the ±z translations P01–P05) the pipeline value differs from the analytic distance by more
than the bound `B ≈ 9e-13 mm`: 2.9e-10, 9.8e-11 and 4.9e-11 mm for translations of 0.05, 0.15 and 0.30 mm.
The product error × distance is constant (1.4631e-11 mm², relative spread 6e-7) across the three, which is
consistent with a single point per scan at a lateral distance of about 5.4e-6 mm from the diagonal shared by two
coplanar triangles (about the Float32 spacing of 3.8e-6 mm at 40 mm), for which the neighbouring triangle is
selected and the distance is overestimated by roughly (lateral distance)² / (2 d).
*Supporting evidence:* all 13 rows are seed 5 (three scans, D0, D1 and D2, sharing the sampling seed, each re-observed under
the ±z translations P01–P05: 5 + 4 + 4 rows), the reference arms of those scans never exceed 1.8e-15 mm, and the
constant product. *Inferred, not recorded:* the harness stores only the maximum error per row, not the scan index or the number of
points above the bound, so it is not established that the 13 rows are the same sample point or that only one point per row
exceeds B; the diagonal mechanism is an inference from the 1/d scaling. It is the documented limitation, not a new
defect, and no classification was affected. The maximum in B was 4.1e-10 mm. The true-alignment
reference arms never exceeded 1.8e-15 mm.

Sign-ambiguous points (not an error): with the non-trivial demo alignment the reference distance of a
point lying on the surface is a round-off value (about 1e-15 mm) and, being nonzero but within the
Float32 allowance, its sign is `Ambiguous` (SPEC §9.1). In the defect-free reference arm of experiment A
(noise-free scan, demo alignment, 20000 points per scan) about 7150 of 20000 points (36 %) are in this
class. This percentage has a different population from the sign-ambiguity percentages of
`docs/scan_quality_validation.md` (§2.1 and §2.2) and is not comparable with them; they keep their unsigned measurement and their classification
(symmetric band), and are excluded from signed statistics, from the eligible population E and from the
unaffected-surface deviation statistics. Their numbers are in the rows (`ref_sign_ambiguous`,
`sign_ambiguous`). Unsigned statistics, the classification and the unresolved counts use **all** valid pairs, ambiguous ones included:
in every row of A the unsigned-error populations equal the 20000 pairs (D2, seed 1: 480 geometric members + 19520 non-members) and
the classification table plus unresolved pairs equals 20000 with 0 unresolved, because a point with an ambiguous sign is
classified by its unsigned magnitude, which is valid for the symmetric band (SPEC §9.2). Only signed comparisons are restricted
to points whose sign is determined in both alignments: geometric membership is a property of the simulated defect, signed eligibility is
a property of the measurement. In D2 seed 1 all 480 members are eligible (`|E|` = 480; D1: 125 of 125) while the signed unaffected
population is 12552 of 19520 non-members (6968 ambiguous, all non-members); in B the eligible count is within 0–4 points of the
member count (for example Wd 1527 against 1530). Peaks, means and attenuations are computed over `|E|` only.

### 2.2 Experiment A: alignment-induced error

Mean over five seeds (every seed gave the same verdict in every cell below). `|δp|`: maximum exact rigid
displacement; `δn`: maximum normal displacement on face-interior points; `|Δd|`: maximum analytic
signed-distance change on face-interior points; classification changes are points resolved in both
alignments; artificial regions are accepted regions with no majority of underlying exceedances.

| id | perturbation | `‖δp‖` max | `δn` max | `‖Δd‖` max | D0 verdict (reference PASS) | D0 in→out points | D0 regions (artificial) |
|---|---|---|---|---|---|---|---|
| P01 | +z 0.05 mm | 0.050 | 0.050 | 0.050 | PASS 5/5 | 0 | 0 |
| P02 | +z 0.15 mm | 0.150 | 0.150 | 0.150 | PASS 5/5 | 0 | 0 |
| P03 | +z 0.30 mm | 0.300 | 0.300 | 0.300 | FAIL 5/5 | 11 948 | 2 (2) |
| P04 | −z 0.15 mm | 0.150 | 0.150 | 0.150 | PASS 5/5 | 0 | 0 |
| P05 | −z 0.30 mm | 0.300 | 0.300 | 0.300 | FAIL 5/5 | 11 948 | 2 (2) |
| P06 | +x 0.30 mm | 0.300 | 0.300 | 0.300 | FAIL 5/5 | 2 971 | 2 (2) |
| P07 | rot x 1°, bbox | 0.235 | 0.217 | 0.217 | PASS 5/5 | 0 | 0 |
| P08 | rot y 1°, bbox | 0.360 | 0.348 | 0.348 | FAIL 5/5 | 3 336 | 4 (4) |
| P09 | rot z 1°, bbox | 0.412 | 0.347 | 0.347 | FAIL 5/5 | 1 319 | 4 (4) |
| P10 | rot y 1°, origin | 0.720 | 0.698 | 0.698 | FAIL 5/5 | 7 770 | 2 (2) |
| P11 | rot y 0.25°, bbox | 0.090 | 0.087 | 0.087 | PASS 5/5 | 0 | 0 |
| P12 | rot y 0.5°, bbox | 0.180 | 0.174 | 0.174 | PASS 5/5 | 0 | 0 |

* **The three displacement quantities are not interchangeable.** For translations they coincide at the
  maximum. For rotations the rigid displacement exceeds the normal displacement (P09: 0.412 against
  0.347 mm, the tangential part), and the actual distance change equals the normal displacement on face
  interiors to round-off (maximum `|Δd − δn|` 3.6e-15 mm; pipeline against normal displacement 1.1e-16 mm).
  The maximum over non-face points (edge, corner, equidistant, feature-changed pairs; 43 003 of the
  2.4 M pairs of the 120 perturbed rows) is below the rigid displacement and is reported separately; no
  normal was assigned to them. The same alignment error P10 (rotation about the origin) displaces the
  part about twice as far as P08 (rotation about the bbox centre) although both are 1° about y: the
  lever arm, not the angle, sets the measurement error (the equivalent translation parameters differ by
  `(R − I)(c′ − c)`).
* **First-order relation.** For translations the first-order and exact displacement coincide
  (residual below 5e-15 mm); for rotations the residual is O(θ²‖p − c‖): 0.002, 0.003, 0.004, 0.006 mm for
  P07, P08, P09, P10 (against 0.2–0.7 mm of displacement), 2.0e-4 mm (P11) and 7.9e-4 mm (P12).
* **A rigid displacement below the tolerance does not change the verdict of the defect-free part;
  above it, the verdict is FAIL (false alarm), not INCONCLUSIVE.** Exceedances of 1 300–12 000 points
  formed 2 or 4 large accepted artificial regions in every seed. Onset in the rotations is set by the
  maximum normal displacement (0.217 mm PASS, 0.347 mm FAIL), as predicted.

Defect conditions (peak: maximum over E of `s·d̂`, mm; `atten_peak` and `atten_mean` are dimensionless fractions, not clipped).
Relative to the true-alignment reference, the ±0.15 mm z-translation changes the D1 pocket peak by ∓0.150 mm (0.500 → 0.350 and
0.500 → 0.650), i.e. `atten_peak` = +0.300 and −0.300 (0.29999999999999505 and −0.29999999999999494 in every seed, round-off of 5e-15). The
difference between the two opposite perturbations is 0.300 mm in the peak (0.350 against 0.650) and 0.600 in `atten_peak`; the value 0.30
is the attenuation fraction 0.15 / 0.50, not a 0.30 mm change:

| cond | id | peak true → est | `atten_peak` | `atten_mean` | verdict (reference FAIL) | genuine exceedance points (ref → est) | note |
|---|---|---|---|---|---|---|---|
| D1 | P02 +z 0.15 | 0.500 → 0.350 | 0.300 | 0.300 | FAIL 5/5 | 115 → 115 | attenuated, region kept, 0 artificial |
| D1 | P03 +z 0.30 | 0.500 → 0.200 | 0.600 | 0.600 | FAIL 5/5 | 115 → **0** | genuine exceedance masked; FAIL from 2 artificial regions |
| D1 | P04 −z 0.15 | 0.500 → 0.650 | −0.300 | −0.300 | FAIL 5/5 | 115 → 115 | amplified |
| D1 | P05 −z 0.30 | 0.500 → 0.800 | −0.600 | −0.600 | FAIL 5/5 | 115 → 115 | amplified; merged into artificial regions |
| D1 | P08 rot y 1° bbox | 0.500 → 0.369 | 0.263 | 0.349 | FAIL 5/5 | 115 → 115 | peak at the end with the smaller shift |
| D1 | P10 rot y 1° origin | 0.500 → 0.719 | −0.437 | −0.351 | FAIL 5/5 | 115 → 115 | amplified |
| D2 | P02 +z 0.15 | 0.348 → 0.498 | −0.431 | −1.564 | FAIL 5/5 | 50 → 176 | amplified; 126 points in→out |
| D2 | P03 +z 0.30 | 0.348 → 0.648 | −0.863 | −3.128 | FAIL 5/5 | 50 → 475 | amplified |
| D2 | P04 −z 0.15 | 0.348 → 0.198 | 0.431 | 1.564 | **PASS 5/5** | 50 → **0** | **missed detection**: 50 genuine exceedances masked, no region, verdict PASS |
| D2 | P05 −z 0.30 | 0.348 → 0.048 | 0.863 | 3.131 | FAIL 5/5 | 50 → 213 | peak masked, aggregate mean reversed (> 1); FAIL from artificial regions |
| D2 | P08 rot y 1° bbox | 0.348 → 0.524 | −0.505 | −1.826 | FAIL 5/5 | 50 → 268 | amplified |
| D2 | P10 rot y 1° origin | 0.348 → 0.174 | 0.500 | 1.821 | FAIL 5/5 | 50 → 7 | genuine defect largely masked; FAIL from 2 artificial regions |

* **Masking and amplification are both observed**, and the same alignment error attenuates the defect at
  one place and amplifies it at another (P08 and P10 on the same pocket). A defect shifted into the band
  is masked only while the rest of the part stays inside the band: P04 on D2 gave a **false PASS** on a
  non-compliant part (5 of 5 seeds), the only verdict in this matrix that turned a defect into PASS; the
  other masked cases still FAIL because the same alignment error pushed other surface out of
  tolerance (artificial regions), so the verdict does not show whether the genuine defect was found.
* An attenuation of the mean above 1 (D2: 1.564, 3.131, 1.821) means that the aggregate directional mean over E
  is reversed in sign; it does not mean that every point reversed.
* The pocket-peak prediction of about 0.35 for P08 and −0.35 for P10 was for the defect centre; the
  peak statistic differs (0.263, −0.437) because the tilt changes the shift across the 5 mm wide pocket, the
  mean statistic (0.349, −0.351) agrees with the centre estimate.
* Underlying exceedance points retained in accepted regions equal the genuine count only where the
  region is not merged with artificial exceedances (the column `ldef_positive_in_regions` of the rows).

### 2.3 Experiment B: ICP defect absorption

All 60 ICP attempts (started at the true alignment, an experimental initialization) were accepted by the
existing quality gates. Pose of the ICP result against the true alignment, mean [min, max] over five seeds
(`truth`), and against the same ICP variant on the defect-free control of the seed (`ctrl`, the
defect-induced bias; relative transformation `T_ICP,defect ∘ T_ICP,control⁻¹` in the CAD frame):

| cond | ICP | `truth` rot (mrad) | `truth` max disp (mm) | `ctrl` rot (mrad) | `ctrl` defect-centre dz (mm) | `ctrl` max disp (mm) |
|---|---|---|---|---|---|---|
| C0 | trimmed | 0.26 | 0.0097 | – | – | – |
| C0 | Eigen | 0.43 | 0.0164 | – | – | – |
| Lp | trimmed | 0.26 | 0.0094 | 0.04 | −0.0001 | 0.0018 |
| Lp | Eigen | 0.57 | 0.0209 | 0.35 | 0.0082 | 0.0127 |
| Lb | trimmed | 0.27 | 0.0095 | 0.08 | −0.0013 | 0.0026 |
| Lb | Eigen | 0.43 | 0.0164 | 0.11 | −0.0024 | 0.0040 |
| Wd | trimmed | 0.81 | 0.0303 | 0.76 | 0.0179 | 0.0265 |
| Wd | Eigen | 1.31 | 0.0472 | 1.26 | 0.0295 | 0.0437 |
| Wb | trimmed | 0.82 | 0.0303 | 0.80 | −0.0180 | 0.0279 |
| Wb | Eigen | 1.37 | 0.0486 | 1.32 | −0.0305 | 0.0460 |
| F | trimmed | 0.95 | 0.2591 | 0.99 | 0.2423 | 0.2602 |
| F | Eigen | 0.46 | 0.2534 | 0.50 | 0.2450 | 0.2551 |

* **Sampling-induced drift** (C0, no defect) is 0.01–0.02 mm maximum displacement at 20000 points; the
  localized defects (Lp, Lb) move the result by less than this drift (trimmed 0.002–0.003 mm; Eigen
  0.004–0.013 mm), the distributed defects (Wd, Wb) by about 2.7 times the drift (0.027–0.046 mm), and
  the face-wide displacement F by about 0.26 mm, i.e. about half of its 0.5 mm amplitude, almost entirely
  as a z translation (the defect-centre dz is 0.242 / 0.245 mm). The sign of the shift follows the defect
  sign (dents +, bumps −): the registration moves the part toward the displaced surface.
* **Attenuation** (peak and mean over the eligible population E; E equals the member count within 0 to
  4 points):

| cond | ICP | `atten_peak` | `atten_mean` | `‖E‖` | |
|---|---|---|---|---|---|
| Lp | trimmed | −0.0007 [−0.005, 0.004] | 0.0005 | 115 | no attenuation beyond the sampling noise |
| Lp | Eigen | 0.015 [0.011, 0.021] | 0.017 | 115 | |
| Lb | trimmed | 0.002 [−0.003, 0.008] | 0.007 | 115 | |
| Lb | Eigen | 0.004 [−0.001, 0.008] | 0.014 | 114 | |
| Wd | trimmed | 0.036 [0.030, 0.045] | 0.132 | 1527 | |
| Wd | Eigen | 0.060 [0.056, 0.066] | 0.217 | 1528 | |
| Wb | trimmed | 0.035 [0.031, 0.041] | 0.129 | 1527 | |
| Wb | Eigen | 0.060 [0.054, 0.069] | 0.219 | 1528 | |
| F | trimmed | 0.460 [0.431, 0.484] | 0.480 | 6033 | |
| F | Eigen | 0.478 [0.466, 0.492] | 0.483 | 6033 | |

  No condition showed amplification beyond the seed range around zero (Lp trimmed and Lb minimum values
  of −0.005 and −0.003 are inside the sampling scatter of the peak). The mean statistic is more
  strongly attenuated than the peak for the distributed defects (the mean is dominated by the flank
  of the Gaussian that the shift removes, the peak by its centre). Eigen point-to-point absorbed more of the
  distributed defects than the trimmed ICP (peak 0.060 against 0.036; mean 0.217 against 0.132; the
  ranges do not overlap), a possible explanation (not tested here) is that trimming rejects part of the largest
  correspondence distances; the two variants absorbed alike in F, where the displaced population is about
  30 % of the points. No direction had been predicted for this comparison.
* **Unaffected-surface measurement error** (non-members with a determined sign, mm): C0 RMS 0.0035
  (trimmed) and 0.0048 (Eigen), maximum 0.008 and 0.012; Lp/Lb the same order; Wd/Wb RMS 0.010 / 0.017
  and maximum 0.028 / 0.045; **F RMS 0.161, maximum 0.258 (trimmed) and 0.253 (Eigen)**: the ICP shift
  of the whole top-face population moves the bottom and side faces by about 0.25 mm, which is the
  tolerance. Unaffected points classified out of tolerance after ICP: 0 in every condition except F
  (trimmed: mean 1122, range 0 to 2442 over the five seeds; Eigen: mean 462, range 0 to 1823), i.e.
  the artificial exceedance appears or not depending on the seed through the sampling-dependent shift.
  With ICP the exceedances of the defect-support population fall from 5838 to 4702 (trimmed, mean) and
  5364 (Eigen) in F, from 319 to 287 and 270 in Wd, and are unchanged (or change by one point) in Lp and Lb (115; 28 / 27).
* **Verdicts** were FAIL in every defective condition under both alignments (and PASS in the
  defect-free control): one accepted region in all conditions except F (1.6 and 1.4 regions on average,
  0.6 and 0.4 of them artificial). Absorption of this size changed no verdict because the defects remained
  beyond the 0.25 mm band by a wide margin.
* **The ICP residual is not an accuracy measure.** The final inlier RMSE was 0.229 mm for C0, Lb; 0.232
  for Lp; 0.234 for Wd, Wb and 0.299 for F, and was approximately, not exactly, equal for the trimmed and the Eigen variants (0 of 30 pairs identical; maximum
  difference 2.5e-4 mm, 0.11 %, in Wd seed 1; the four-decimal values above hide this). Both are the final inlier RMSE of the full accepted
  correspondence set within the 6 mm correspondence distance, evaluated at each variant's own final transform (the trimmed
  variant's retained-set RMSE is a diagnostic and is not used), so the definition is the same, while the correspondence sets can differ slightly
  because the transforms differ. The measured pose errors and attenuations differ between the variants (for example peak
  attenuation 0.036 against 0.060 in Wd). Its changes follow the defect, not the quality of the registration.

### 2.4 Experiment C: automatic registration and inspection

Attempted 30, accepted 22, rejected 8. Every rejection was a `GlobalRegistration` failure with component
outcome `RmseAboveBound` (the coarse inlier RMSE bound, as in the earlier robustness evidence); all
rejections left the attempt in the denominator with no pose label, downstream measurement or verdict.

| condition | attempted | accepted | rejected | pose labels of the accepted |
|---|---|---|---|---|
| L-prism, clean, defect-free | 5 | 2 | 3 | true pose 2 |
| L-prism, clean, pocket | 5 | 5 | 0 | true pose 5 |
| L-prism, noise 0.03 mm, pocket | 5 | 3 | 2 | true pose 3 |
| box, clean, defect-free | 5 | 2 | 3 | true pose 1, symmetry-equivalent 1 |
| box, clean, pocket | 5 | 5 | 0 | symmetry-equivalent 5 |
| box, noise 0.03 mm, pocket | 5 | 5 | 0 | true pose 1, symmetry-equivalent 4 |

* No accepted alignment was geometrically inaccurate (0 of 22); no incorrect acceptance occurred. The
  box's accepted alignments were symmetry-equivalent in 10 of 12 cases (180° rotations about the z, x
  and y axes of the box), with a whole-part displacement of 27–47 mm against the true pose.
* **The acceptance of an attempt depended on small input changes.** The defect-free and pocket scans
  of the same seed differ only in the displaced pocket samples, and the L-prism was accepted in 2 of 5
  defect-free scans and in 5 of 5 pocket scans; the earlier evidence also showed that tiny changes move
  cases across the coarse RMSE bound. No acceptance rate, ordering or operating envelope follows from
  30 attempts, and none is claimed.
* **Downstream, accepted true-pose alignments reproduced the reference.** For the 12 true-pose attempts (L-prism 10,
  box 2) the registration error (maximum displacement 0.006–0.018 mm) changed no tolerance
  classification of any point (in→out 0, out→in 0), no exceedance count and no verdict
  (PASS→PASS for the defect-free scans, FAIL→FAIL for the pocket scans). The region centroids shifted by at most
  0.006 mm against the reference (localization errors 0.04–0.15 mm for the pocket).
* **Accepted symmetry-equivalent box alignments** also left every per-point deviation and classification
  and the verdict unchanged (the part fits its own CAD), but the **physical localization of the defect is
  wrong in the true CAD frame**: 10.0 to 22.4 mm for the 9 pocket scans, against 0.06 to 0.19 mm when the
  applied symmetry is accounted for (the symmetry-adjusted comparison is validation only; nothing was
  corrected operationally). A downstream consumer that is not told the pose is a symmetry would
  report the defect at its image.

### 2.5 Experiment D: runtime

Existing build, **without optimization flags**, `OMP_NUM_THREADS=1`; median seconds of three measured
passes (minimum and maximum are in `results/metrology/tables.md`); one warm-up pass per cell. Component times overlap the orchestration time and are
not summed.

| component | N = 5000 | 20000 | 80000 | 320000 |
|---|---|---|---|---|
| distance index build (12 triangles) | 0.0002 | 0.0002 | 0.0002 | 0.0002 |
| unsigned deviation | 0.064 | 0.273 | 1.059 | 4.171 |
| signed deviation | 0.0034 | 0.017 | 0.063 | 0.243 |
| tolerance classification | 0.0061 | 0.026 | 0.106 | 0.416 |
| defect grouping, noise-free | 0.0001 | 0.0004 | 0.0018 | 0.0081 |
| defect grouping, noise 0.125 mm | 0.0008 | 0.0035 | 0.0177 | 0.161 |
| coverage | 0.028 | 0.073 | 0.257 | 1.078 |
| report model | 0.153 | 0.622 | 2.444 | 9.729 |
| orchestration (overlaps) | 0.034 | 0.110 | 0.361 | 1.538 |

The verdict takes a few microseconds, the population ledger 0.2–15 ms, and the report JSON and HTML serialization 0.2–3 ms. Peak
resident set size of the process (scan, records and report model; not a per-component figure): 44.8,
61.9, 137.4 and 381.3 MB for N = 5000, 20000, 80000, 320000.

* The per-point components (unsigned and signed deviation, classification) grow close to linearly with N
  (factors 3.9–4.3 per fourfold increase): about 13 µs per point for the unsigned deviation in this unoptimized
  build. The distance index is independent of N for this 12-triangle fixture.
* The coverage time grows less than linearly at small N because of its fixed 5000-sample reference
  and approaches linear growth (4.2 for the last step). The defect grouping is negligible without
  exceedances (8 ms at 320000 points) and 20 times larger at σ = 0.125 mm (0.16 s for 14 335 exceedances); its
  growth from 80000 to 320000 points was 9.1 for a four-fold increase of exceedances (3614 to 14 335), faster
  than linear in the exceedance count.
* The report model (the one-time build of the per-point export and result model) is the largest component
  here, 2.3 to 2.4 times the unsigned deviation at every size. This is an observation in an unoptimized build; no production
  code was changed in response.
* The verdict at N = 5000 is INSUFFICIENT COVERAGE (estimated coverage 0.866 and 0.861, below 0.95), as in
  the scan-quality density study; the other cells give PASS (noise-free N ≥ 20000), INCONCLUSIVE
  (noise 0.125, N = 20000: 944 exceedances without an accepted region) and FAIL (N = 80000 and 320000 with
  noise: 40 and 1 spurious accepted regions).
* Registration runtime was not re-measured; the existing evidence is a median 0.39 s at 1500 points
  and 10.1 s at 24000 points for the automatic pipeline (`docs/registration_evaluation.md` §6.4). In this
  study the automatic attempts at 24000 points took 11.4 s median when accepted (0.33 s when rejected in the
  coarse registration), and the ICP refinements at 20000 points took 4.2 s (trimmed, median) and 3.2 s (Eigen).

### 2.6 Expectations against observations

Matched: the PASS/FAIL partition of D0 for all twelve perturbations, the exceedance sets (2 or 4 regions),
the maximum normal displacements (0.22, 0.35, 0.70 mm), the D1 attenuation at ±0.15 and ±0.30 mm
(0.30, 0.60, −0.30, −0.60), the D2 masking at −0.15 mm (PASS, attenuation 0.43), the D2 amplification at
+0.15 mm (−0.43), the ordering of the absorption (localized, distributed, face-wide F), the sign of the
absorbed shift, the exceedance of the tolerance by the F shift on the unaffected faces, the symmetric
image localization on the box, the linear growth of the per-point components and the independence of
the index build from N. Not matched or not predicted: the peak attenuation of P08 and P10 on the pocket
(0.263 and −0.437 against about ±0.35 for the centre; the mean statistic matched); the sampling-only ICP
drift (0.010 and 0.016 mm maximum displacement, below the 0.05–0.1 mm quoted from the 6000-point
evidence, the density being higher); the Eigen variant absorbing more of the distributed defects than the
trimmed variant (no direction had been predicted); the dominance of the report model in the runtime and
the faster-than-linear growth of the defect grouping with the number of exceedances.

### 2.7 Conclusions supported by these runs

1. For this box, a rigid alignment error changes the measured distance by the normal component of its
   displacement, not by its magnitude, to round-off on face interiors; for rotations the lever arm of the
   rotation centre sets the displacement (P10 against P08).
2. An alignment error below the tolerance left the verdict of the defect-free part unchanged; above it
   produced accepted artificial regions and FAIL on a compliant part in every seed. The same errors
   attenuated a genuine defect at one place and amplified it at another, and one of them (D2 P04: −0.15 mm
   in z) turned a non-compliant part into PASS in all five seeds.
3. Rigid ICP absorbed about 6 % or less of the peak amplitude (seed values up to 7 %) for localized and
   distributed Gaussian defects, within the sampling-induced drift for the localized ones, and about half of the
   amplitude of a face-wide displacement (F), which shifted the unaffected faces by the tolerance.
   Reduced ICP residual did not indicate smaller measurement error.
4. Accepted true-pose alignments (12 of the 22 accepted: ten L-prism cases and two box cases) did not
   change the downstream results; accepted symmetry-equivalent alignments on the box (10 of the 12
   accepted box alignments) gave the same deviations and verdicts with the defect reported at its
   symmetric image. 8 of 30 attempts were rejected in the coarse registration under the original
   policy, and no operating envelope is claimed.
5. The runtime of the per-point components is close to linear in the number of scan points; in this
   unoptimized single-thread build 320000 points took 4.2 s for the unsigned deviation and 9.7 s for
   the report model, in a 381 MB process.

### 2.8 Limitations

As §1.9, and: the box analytic reference does not exist for the L-prism (underlying-exceedance columns are `NA`
there); the five seeds of A are deterministic in the displacement (the same alignment error and a different sampling),
so the ranges describe sampling only; one amplitude per defect in B; F is an idealized displacement of
the top-face sample population; the single face of the L-prism defect; the box's 36 % sign-ambiguous
reference points (round-off distance) are excluded from signed statistics; timings come from one machine,
an unoptimized build and three measured passes; the figures were generated by a standard-library script
and validated as XML and for canvas bounds, but have not been rendered and visually inspected.

### 2.9 Figures

Generated by `python3 -I scripts/analyze_registration_metrology_results.py results/metrology docs/figures`
(standard library only).

* `docs/figures/registration_metrology_alignment.svg`: actual signed-distance change against normal and rigid
  displacement for D0 with the verdict, and the attenuation of the defect peaks of D1 and D2.
* `docs/figures/registration_metrology_absorption.svg`: defect-induced pose change against the defect-free
  control, attenuation of the defect peak, and maximum unaffected-surface deviation, by condition and ICP variant.
* `docs/figures/registration_metrology_automatic.svg`: attempts, acceptances and pose labels per condition, and
  the localization error in the true CAD frame against the symmetry-adjusted validation comparison.
* `docs/figures/registration_metrology_runtime.svg`: median component runtime against the number of scan points.
