# Package registration acceptance policy: validation-only evaluation

Compact record of the diagnostic evaluation that led to the candidate acceptance policy of
`docs/package_inspection_demo.md` (section 9). It is a synthetic, small-sample diagnostic, not a
statistically qualified operating envelope and not a statement about physical scanners. Everything
here was executed with the existing FPFH, RANSAC and trimmed ICP implementations, unchanged.

Evidence kept in the repository: the frozen plan (`package_policy_evaluation/candidate_policy_plan.md`,
written before the independent runs), the raw outputs of the four recorded executions
(`out_coarse_diagnostic.txt`, `out_stress.txt`, `out_package.txt`, `out_fixtures.txt`), the source of the
coarse and wrong-pose diagnostics (`sources/*.cpp.txt`, compiled manually against the project
libraries; see the archival note below) and the source of the evaluation (`apps/package_policy_evaluation.cpp`, modes `stress`,
`package`, `fixtures` as executed, plus the later `verify` mode). Reproduce from the repository root:
`build/package_policy_evaluation stress|package|fixtures|verify` (about 22, 16, 3 and 4 minutes,
unoptimized, `OMP_NUM_THREADS=1`).

## 1. Candidate criterion (frozen before the independent runs)

Coarse RMSE bound = coarse evaluation distance (non-blocking, recorded); final bound
`icp.max_inlier_rmse_mm` = B, B² = 1/(π ρ_c) + σ_n² + t², ρ_c = N_c / A_cad (package: N_c = 36 000,
A_cad = 806.627 mm², σ_n = 0.012, t = 0.10 → B = 0.131439 mm; L-prism 0.314-0.316 and box
0.326-0.327 mm). Assumptions: independent surface samples, a locally planar surface, the nearest
sample inside the correspondence distance, noise added in quadrature, one tolerance of genuine
shape residual. Agreement with observation: the final RMSE of the 33 accepted correct-pose runs
(package 0.0850, L-prism 0.189-0.192, box 0.208-0.211 mm) equals the floor of the formula
without t (0.0853, 0.190, 0.209 mm). The author knew the earlier diagnostic values (0.085, 0.118,
0.33 mm) before fixing the formula; the independent runs use new seeds and poses.

Pose classes (ground truth, scoring only; maximum displacement over the nominal part): ACCURATE
≤ 0.05 mm (0.5 t, the predeclared budget), DEGRADED ≤ 0.10, TOLERANCE_EXCEEDING ≤ 0.50, GROSS above
0.50 mm or the bevel on a wrong corner. **GROSS is a diagnostic class. Any pose above one tolerance
(0.10 mm) is metrology-unsuitable whether or not it is GROSS.**

## 2. Coarse diagnostic (A, D, G rejected; B, C accepted controls)

Reproduced the original global-stage values exactly (coarse RMSE A 0.618962, D 0.643348, G
0.637114, B 0.556221, C 0.510026 mm; 842/835 downsampled scan points, 556 CAD, 101-107 mutual
matches; all transformations finite and rigid). These are the backend RMSE values. The project's
geometric re-evaluation of the same transforms, which is the value compared with the coarse bound,
is slightly lower for A (0.617932) and G (0.635941) because it drops one point beyond the 1.2 mm
evaluation distance (`out_coarse_diagnostic.txt`); see `docs/package_inspection_demo.md` §7. Coarse pose error against the truth, and the
existing trimmed ICP started from the same backend transformation:

| Case | Coarse rotation (deg) | Coarse max displacement (mm) | Bevel corner | ICP final RMSE (mm) | ICP final max displacement (mm) |
|---|---|---|---|---|---|
| A (rejected) | 6.69 | 1.370 | correct | 0.0850 | 0.0040 |
| D (rejected) | 2.39 | 1.017 | correct | 0.0855 | 0.0041 |
| G (rejected) | 3.58 | 1.174 | correct | 0.1178 | 0.1039 |
| B (accepted) | 2.63 | 0.898 | correct | 0.0850 | 0.0048 |
| C (accepted) | 2.21 | 0.736 | correct | 0.0855 | 0.0049 |

The coarse metric at the true pose is 0.480-0.490 mm. The wrong-corner poses of the true pose score
0.497-0.504 mm (coarse, fitness 0.96) and 0.332-0.340 mm (final, fitness 0.993) with no ICP.

## 3. Wrong-initialization stress tests (16 runs; not end-to-end validation)

Existing trimmed ICP from deliberately wrong poses, on demonstration scans A and C (identical outcomes).

| Initialization | Outcome (per scan) | Final RMSE (mm) | Existing final gates | Candidate |
|---|---|---|---|---|
| Wrong corner Rx180 / Ry180 / Rz180 | incorrect minimum (14.6-24.4 mm) | 0.332-0.340 | accept | reject |
| 90° about z | incorrect minimum | 0.607 | accept | reject |
| 30° about z | recovered (≤ 0.0044 mm) | 0.085 | accept | accept |
| 10 mm along x | recovered (≤ 0.0049 mm) | 0.085 | accept | accept |
| 180° about (1,1,0) | rejected (cumulative transform bound) | - | rejected | rejected |
| 30 mm along x | rejected (no correspondences) | - | rejected | rejected |

Totals (16): recovered 4, incorrect final minima 8 (accepted by the existing gates 8, by the
candidate 0), rejected 4.

## 4. Independent automatic runs (24 package runs, new seeds, 3 per condition)

| Condition | Original accepts | Candidate accepts | Accepted pose (max displacement) | Verdict equals reference |
|---|---|---|---|---|
| P0 defect-free | 3 | 3 | ACCURATE (≤ 0.0075 mm) | 3 of 3 |
| P1 dent -0.04 mm | 3 | 3 | ACCURATE (≤ 0.0075 mm) | 3 of 3 |
| P2 dent -0.20 mm | 3 | 3 | ACCURATE (≤ 0.0076 mm) | 3 of 3 |
| P3 bump +0.20 mm | 3 | 3 | ACCURATE (≤ 0.0082 mm) | 3 of 3 |
| P4 recess -0.20 mm | 3 | 3 | TOLERANCE_EXCEEDING (0.1006-0.1067 mm) | 3 of 3 |
| P5 recess -0.40 mm (limit probe) | 3 | 0 | original: TOLERANCE_EXCEEDING (0.28-0.37 mm) | not evaluated |
| P6 partial view | 0 | 0 | rejected (mutual correspondences) | not applicable |
| P7 outliers 2 % | 0 | 0 | see below | not applicable |

Totals (24): original accepted 18, candidate accepted 15; GROSS accepted: 0 and 0; metrology-unsuitable
(above 0.10 mm) accepted: 6 (P4 3, P5 3) and 3 (P4); verdict equal in 15 of 15 candidate-accepted runs.
P7 run 1: the original policy rejected it at the coarse bound (0.650 mm); with only the coarse bound
relaxed the pipeline would have accepted a GROSS wrong-corner pose (final RMSE 0.369 mm), the final
criterion rejects it. P7 run 2: accurate pose (0.007 mm), rejected by the final criterion (RMSE 0.1496
mm), i.e. a rejected but recoverable initialization. P7 run 3: rejected (coarse fitness). The
original coarse bound rejected none of the 18 nominal and deformation runs, so these seeds show
no improvement in package acceptance (coarse RMSE 0.48-0.59 mm, some close to 0.6).

## 5. Fixture regression (12 runs)

| Fixture | Original accepts | Candidate accepts | Labels (candidate) | Max displacement (mm) |
|---|---|---|---|---|
| L-prism (asymmetric) | 4 of 6 | 6 of 6 | 6 true pose | 0.012 |
| box (symmetric) | 5 of 6 | 6 of 6 | 1 true pose, 5 symmetry-equivalent | 0.0077 (true pose); 0.008-0.018 after the symmetry (raw 27-47 mm) |

No inaccurate pose was accepted by either policy.

## 6. Production-path verification (5 runs, frozen configurations k = 1)

`run_auto_registration` configured with `make_candidate_registration_parameters` reproduced the
emulated decisions and the final RMSE of the recorded run (6 digits):

| Run | Production path | Recorded emulation |
|---|---|---|
| P0, k=1 | accepted, final RMSE 0.0850352, 0.0029 mm, ACCURATE | accepted, same |
| P2, k=1 | accepted, 0.0855389, 0.0035 mm, ACCURATE | accepted, same |
| P4, k=1 | accepted, 0.11792, 0.1027 mm, TOLERANCE_EXCEEDING | accepted, same |
| P5, k=1 | rejected, `LocalRefinementFailed` (ICP quality) | rejected (final RMSE 0.193 > B) |
| P7, k=1 (wrong corner) | rejected, `LocalRefinementFailed` (ICP quality) | rejected (final RMSE 0.369 > B) |

Semantics of `icp.max_inlier_rmse_mm` (read in the code and tested): it is compared only when the ICP
stopping rule is met (`QualityFailed`) and in the final assessment; it does not alter the iterations
or the transform. The only difference to the emulation is the reported outcome of a rejection
(`LocalRefinementFailed` instead of a post-hoc rejection).

## 7. Count verification

Aggregates were recomputed from the raw output files by script: 52 experiments (16 stress, 24 package,
12 fixture), 24 distinct package (condition, k) rows (each condition once, 3 runs each); original accepts 18,
candidate 15; candidate-accepted labels ACCURATE 12 and TOLERANCE_EXCEEDING 3; accepted GROSS 0; verdicts
equal 15 of 15; L-prism 4 → 6, box 5 → 6; stress classes INCORRECT_MINIMUM 8, RECOVERED 4,
REJECTED 4 (existing gates accept 8 incorrect, candidate 0). No duplicated P0 row exists in the raw
output or in this table; the interim report listed P0 once.

## 8. Limits

Small counts (3 seeds per condition, 2 fixtures); one noise level, one pose range; isotropic noise and
uniform outliers only; stress tests are initialization experiments, not end-to-end validation; the
criterion cannot separate genuine shape residual from misregistration (P4 accepted with an absorbed
pose, P5 rejected); symmetry ambiguity of the box is not resolved. No datum-based alignment, new
registration algorithm or metrology module was introduced.

## 9. Archival status of the retained sources

`package_policy_evaluation/sources/registration_diag.cpp.txt` and `wrong_pose_check.cpp.txt` are frozen
historical copies of the diagnostic programs that produced `out_coarse_diagnostic.txt` and the
wrong-pose values of section 2. They carry a `.txt` suffix on purpose: they are not part of the CMake
build, were compiled manually against the project libraries of that time, and have not been rebuilt
against the current headers (their compile status is unverified). They are kept as the record of how the
recorded values were obtained, not as maintained tools. Their correspondence-evaluation helper is
repeated in `apps/package_policy_evaluation.cpp` (`eval_full`, `scale_of`, `final_bound`), which is the
maintained, built source of the `stress`, `package`, `fixtures` and `verify` modes. The raw outputs
(`out_*.txt`) and `candidate_policy_plan.md` are not regenerated by any script and are the evidence of
the recorded executions.
