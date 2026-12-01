# Scan-quality validation experiments

Exploratory synthetic characterization of measurement error, defect detection, tolerance
classification and coverage of the inspection pipeline under controlled variations of scan quality
(SPEC §16.1, §16.3). It is not an industrial qualification, not a physical accuracy statement and
not registration validation: the known true alignment is supplied to the measurement, so registration
error is zero by construction. No empirical threshold is enforced (SPEC §16.3, §22.13). The inspection
parameters are fixed experiment parameters, not production defaults or manufacturing specifications
(SPEC §12, §24 D7). Nothing in this document was tuned to observed results.

Section 1 was recorded before the first execution of the pilot and of the full matrix. Later sections
report what was observed.

## 1. Design and expectations (recorded before execution)

### 1.1 Fixed configuration

| Item | Value |
|---|---|
| CAD fixture | `data/fixtures/package_box_40x25x10.stl` (convex box, area 3300 mm², top face 1000 mm², `SIGNED` mode) |
| Alignment | supplied true transform: identity, except group A (the demo transform of `scripts/run_simulate_demo.sh`) |
| Tolerance | symmetric 0.25 mm, inclusive |
| Defect grouping | cluster radius 1.0 mm, minimum region support 25 points |
| Coverage | 5000 reference samples, seed 7, support radius 1.0 mm, minimum support 3 points, minimum fraction 0.95 |
| ROI | none |
| Defect centre | face 3, barycentric (0.25, 0.25, 0.5), which is **(10, 12.5, 10) mm** on the top face (verified from the mesh; the support disc for every radius used lies inside the top face) |
| Gaussian bump | shifted, renormalized Gaussian truncated at R, σ = R / 2.5 |
| Flat pocket | constant displacement for every top-face sample with r ≤ R |
| Default sampling | N = 20000 area-weighted samples, i.e. 6.06 points/mm² on the top face |
| Noise | per-axis Gaussian in the scan frame, σ_n; outliers uniform in the tight bounding box of the noisy inliers |
| Visibility | disabled, except group C2 |

The tolerance, clustering, coverage, registration (not used) and numerical bounds are separate and
share no constants (SPEC §12). The numerical consistency bound is `B = 100 ε s` with `s` the largest
coordinate magnitude of mesh, scan and aligned points, and guard `g = 2B` (SPEC §15.1). It is a
convention of these fixtures; it is not a proven nearest-surface accuracy bound for the Float32
candidate selection (SPEC §6.10).

Within every comparison all parameters other than the stated varied factors are identical.

### 1.2 Seeds

Five independent seeds per cell, k = 1..5: sampling seed 1000 + k, noise seed 2000 + k, outlier seed
3000 + k; the coverage seed is the fixed value 7 (its sampling variance is not studied). Cells with the
same k and the same N share sample identities. Pairing is verified empirically in
`tests/validation/test_scan_quality_experiments.cpp` and by fingerprint columns of `runs.csv`: equal
seeds give equal sample identities and positions across amplitude cells; noise at different σ_n has
identical standardized draws (the realized noise scales with σ_n); outlier fractions give identical
inliers and a shared outlier prefix **only for equal inlier clouds** (a defect changes the inlier
bounding box, so outliers of a bumped and an undisturbed scan differ). Because the sampler consumes
three draws per sample, a smaller N is a prefix of a larger N; density cells are therefore related,
but no analysis relies on that.

### 1.3 Experiment groups (66 cells, 330 runs)

| Group | Varied factors | Fixed | Cells × seeds |
|---|---|---|---|
| E | Gaussian A ∈ {0.225, 0.275, 0.35, 0.50} mm (0.9, 1.1, 1.4, 2.0 × tolerance); R ∈ {2, 3.5, 5} mm | N = 20000, no noise | 12 × 5 = 60 |
| P | flat pocket −0.5 mm, R ∈ {1, 1.5, 2.5} mm; N ∈ {5000, 10000, 20000, 40000} | no noise | 12 × 5 = 60 |
| N | flat pocket R = 2.5 mm, A ∈ {−0.125, −0.225, −0.275, −0.50} mm; σ_n ∈ {0, 0.05, 0.10} mm | N = 20000 | 12 × 5 = 60 |
| Z | no defect; σ_n ∈ {0.05, 0.075, 0.10, 0.125} mm; N ∈ {20000, 80000} | | 8 × 5 = 40 |
| O | outlier fraction ∈ {0, 0.001, 0.01, 0.05}; no defect or bump 0.5 mm / R 5 mm | N = 20000, no noise | 8 × 5 = 40 |
| A | bump +0.5 mm and pocket −0.5 mm (R 5 mm); σ_n ∈ {0.02, 0.05, 0.10} mm; one bump cell with σ_n 0.05 and 1 % outliers | N = 20000, demo transform | 7 × 5 = 35 |
| C1 | N ∈ {1000, 2500, 5000, 10000}, full visibility | no defect, no noise | 4 × 5 = 20 |
| C2 | view direction (0,0,−1), (0,−0.3,−1), (−0.3,−0.3,−1) (normalized by the simulator), grazing 0.1 | bump 0.5 mm / R 5 mm, N = 20000 | 3 × 5 = 15 |

No noise-free accuracy cell is repeated: the noise-free numerical baseline is
`docs/deviation_validation.md` (maximum residual 1.4e-14 mm; sign agreement 473 / 473 in each of the
four defect cases, i.e. 1892 / 1892 over the five cases, and 0 / 0 in the ideal case). The six verdict
fixtures of `docs/inspection_validation.md` are likewise cited, not repeated. No registration
experiment is repeated, and no automatic-registration operating envelope has been qualified.

### 1.4 Definitions

For scan point *i* of the inlier set: `q_i` is the noiseless defected CAD point, `q̃_i = T_true · p_scan,i`
the noisy observed point in the CAD frame, `sd(·)` the independent analytic box signed distance (positive
outside), `δ_i` the injected displacement, `d̂_i` the estimated signed deviation (determined sign) and
`a_i` the estimated unsigned deviation (valid measurement).

- Injected displacement `δ_i`; underlying noiseless surface distance `d_def,i = sd(q_i)`; actual noisy
  observed point-to-surface distance `d_obs,i = sd(q̃_i)`; estimated `d̂_i`, `a_i`. These are not interchangeable.
- Reference labels (positive = out of tolerance; a ±g boundary class is kept and reported separately):
  geometric defect membership **L_geo** (a defect identifier is present; includes Gaussian tail samples that are
  within tolerance); underlying exceedance **L_def** (from `d_def`); observed exceedance **L_obs** (from `d_obs`).
  Synthetic outliers have no originating surface point, so L_def is undefined for them; they enter only the
  observed-reference table and are accounted separately in every table.
- **Numerical algorithm error** `d̂ − d_obs` (signed) and `a − |d_obs|` (magnitude). **Noise-induced error**
  `d_obs − d_def` and `|d_obs| − |d_def|` (analytic). **Total estimation error** `d̂ − d_def` and `a − |d_def|`.
  On one population, total = algorithm + noise exactly. Error relative to the injected defect, `d̂ − δ`, is reported
  only on samples where `| |d_def| − |δ| | ≤ B` with equal sign (geometrically justified).
- Signed populations are the points with a determined sign (including exact zero); magnitude populations are all
  valid measurements; sign-ambiguous points are in the magnitude population and in the counts, never in signed
  statistics. Each run reports the seven sign classes (query failed, non-finite, not attempted, ambiguous, determined
  zero, determined non-zero, unexpected), which sum to the population size.
- **Peak quantities** over one population, the geometric-defect inliers with a valid measurement: continuum amplitude
  versus noiseless sampled peak `max |d_def|` (sampling effect); noisy observed peak `max |d_obs|` versus the noiseless
  sampled peak (measurement-noise effect); estimated peak `max a` versus the observed peak (numerical estimation effect).
  The accepted-region peak is reported separately, with its numerical effect over the members of the same regions.
- **Point classification.** M1: pipeline versus L_obs (inliers and outliers separately), a correctness check of
  the classifier. M2: pipeline versus L_def (inliers), the effect of noise. Every population has the accounting
  `n = Σ over reference class (positive, negative, boundary) × outcome (out, in, unresolved)` and the unresolved
  count equals indeterminate + query-failed + non-finite. Resolved-only precision `TP/(TP+FP)`, recall `TP/(TP+FN)` and
  FPR `FP/(FP+TN)` are **conditional on a resolved classification** and exclude boundary points; conservative recall
  `TP/(TP+FN+U₊)` counts unresolved positives as missed; unresolved rates are reported alongside. Undefined ratios are NA.
- **Regions.** A region is *localizing* if at least 50 % of its members are L_geo (a descriptive association rule;
  geometric overlap is not detection of a violation). A localizing region is *violation-detecting* if at least 50 % of
  its members are L_def positive, otherwise *noise-induced* (geometrically defective but compliant surface); a region
  below 50 % L_geo is *spurious*. The centroid error to the injected centre is a descriptive localization metric.
- **Part level.** S_sample: at least one inlier with L_def positive. S_surface: continuum peak amplitude above the
  tolerance. Verdicts are cross-tabulated against each separately; they are never combined. Against a reference:
  FAIL on a compliant reference is a false alarm; PASS on a non-compliant reference is a missed detection;
  INCONCLUSIVE and INSUFFICIENT COVERAGE are separate outcomes and are not successes. The reference describes the
  component; the verdict is the output of the configured inspection policy.
- **Coverage.** Nominal facing-area fraction (simulator), estimated correspondence-support coverage (inspection) and
  physical scanner visibility are different quantities. For the convex box with an ideal directional view the facing
  fraction equals the geometrically visible fraction; this is a property of this simulator and fixture only.

### 1.5 Expectations (predictions, not guarantees)

Poisson and connectivity calculations are approximate predictions. `λ` is the expected number of noiseless samples
exceeding the band (top-face density × exceedance area).

- **E.** A = 0.225 has no exceedance by analysis: PASS in every run. For the other cells λ is approximately
  A = 0.275: 2.2 / 6.8 / 13.8; A = 0.35: 7.8 / 23.8 / 48.6; A = 0.50: 15.8 / 48.5 / 99.0 for R = 2 / 3.5 / 5. Region detection
  should rise with λ and cross over near λ ≈ 25; exceedance without an accepted region gives INCONCLUSIVE; a sampled scan
  that misses the exceedance area gives PASS (probability about e^−λ), so a PASS does not imply that no defect exists.
- **P.** λ = ρ π R²: 4.8 / 10.7 / 29.7 (N = 5000), 9.5 / 21.4 / 59.5 (10000), 19.0 / 42.8 / 119 (20000), 38.1 / 85.7 / 238
  (40000) for R = 1 / 1.5 / 2.5. Detection should follow λ against the minimum support. At N = 5000 the support disc
  holds about 4.8 points on average (P(≥3) about 0.85), so the estimated coverage should fall below 0.95 and the verdict
  should be INSUFFICIENT COVERAGE while a defect region can still be accepted. The mean neighbour count within the
  cluster radius is about 4.8 at N = 5000, near the two-dimensional percolation value of about 4.5, so fragmentation of
  small regions is possible.
- **N.** At σ_n = 0: A = −0.125 and −0.225 give PASS; −0.275 and −0.50 give FAIL. Noise blurs the limit: at σ_n = 0.05 and
  A = −0.225 about 31 % of the roughly 119 defect samples exceed, so FAIL is likely on an underlying surface that is within
  tolerance (a noise-induced exceedance, the L_def versus L_obs distinction). At σ_n = 0.10 background exceedances
  (about 250 expected over the part) make PASS unlikely.
- **Z.** Expected background exceedances over the part for σ_n = 0.05 / 0.075 / 0.10 / 0.125: 0.01 / 17 / 248 / 910 (N = 20000)
  and 0.05 / 69 / 994 / 3640 (N = 80000). PASS at σ_n = 0.05; INCONCLUSIVE from 0.075 upwards; accepted false regions are
  possible only near N = 80000 and σ_n = 0.125 (mean neighbour count about 3.5). At fixed noise, radius and minimum support,
  higher sampling density should raise the false-region risk.
- **O.** Any outlier fraction of 0.001 or more should remove PASS (about 92 % of in-volume outliers lie more than 0.25 mm
  from the surface). At 0.05 false regions become possible. With the real defect FAIL should persist. Inlier M1 and M2
  counts and inlier errors should equal the paired outlier-free run, because classification and measurement are per point
  (enforced only after the paired inliers are verified identical).
- **A.** The numerical algorithm error should remain at round-off. The signed total error relative to the underlying
  surface should have bias near zero and RMSE near σ_n on face interiors. Unsigned magnitude should be positively biased
  where `|d_def|` is small compared with σ_n (about 0.8 σ_n for `d_def` = 0). The observed peak should exceed the noiseless
  sampled peak under noise (maximum of noisy values).
- **C1.** Predicted coverage 0.07, 0.43, 0.85, 0.996 for N = 1000, 2500, 5000, 10000 (Poisson P(≥3), support mean
  N π / 3300), although the surface is fully visible in all four.
- **C2.** Estimated coverage should exceed the nominal facing fraction (0.303, 0.424, 0.50) by an edge-strip effect of the
  order of the support radius times the exposed perimeter (about 0.03 was observed in the existing partial-observation case);
  all three should give INSUFFICIENT COVERAGE.

### 1.6 Findings versus acceptance checks

*Acceptance checks* (go / no-go for the harness and the implementation): per-population accounting identities; M1
agreement with the analytic classification outside the guard; algorithm error within the numerical consistency bound B
(exceedances in noisy runs are recorded with indices and geometry in `discrepancies.csv` and investigated, not discarded
and not used to relax B: the Float32 candidate caveat of SPEC §6.10 may apply near edges); group E with A = 0.225 gives
PASS; no NaN or Inf; repeatability; ground-truth separation. *Findings* (no pass or fail): detection and false-alarm rates,
noise-induced misclassification, coverage behaviour, verdict distributions. An unexpected verdict is first attributed to
policy behaviour, sampling, coverage or a genuine implementation error, in that investigation order. Poor detection is a
valid result. No parameter or algorithm is changed in response.

### 1.7 Reproduction

```
cmake --build build -j4 --target scan_quality_experiments
scripts/run_scan_quality_experiments.sh build/scan_quality_experiments results/scan_quality
```

Outputs (git-ignored under `results/`): `experiment_config.json`, `runs.csv` (one row per run; one column set per
population), `discrepancies.csv`, `timing.csv` (not deterministic), and the aggregates and figures of the analysis script.

## 2. Results

Full matrix executed once after a ten-run pilot. All numbers are produced by `scripts/analyze_scan_quality_results.py`
from `runs.csv`; the complete set of tables (all cells, sign-state accounting of every cell) is
`results/scan_quality/tables.md` (git-ignored). With five seeds per cell the results are exploratory; every
proportion is an exact 95 % interval over at most five runs, and no result is a qualification or a universal
statement about other geometry, noise or parameters.

### 2.1 Execution

| Item | Value |
|---|---|
| Runs / cells | 330 / 66 (E 60, P 60, N 60, Z 40, O 40, A 35, C1 20, C2 15), all completed |
| Scanned points | 7 253 499 (7 239 739 inliers, 13 760 outliers) |
| Accounting | per-run identities held in 330 of 330 runs: sign states, M1/M2/geometric-membership confusion totals, unresolved split, tolerance ledger, region plus unsupported points equal out-of-tolerance points |
| Pilot | ten runs (one per major path), CPU 6.1 s, executed twice; `runs.csv`, `discrepancies.csv` and the configuration byte-identical; the ten rows are identical to the same runs of the full matrix |
| Full matrix | 279.8 s user CPU (4 min 40 s wall), single thread (`OMP_NUM_THREADS=1`), peak 90 MB; `runs.csv` 0.65 MB |
| Sign states of all inliers | determined zero 3 545 806, determined non-zero 3 534 940, ambiguous 158 993 (2.2 %), not attempted / query failed / non-finite / unexpected 0 |
| Boundary and unresolved points | no inlier had a reference value within the guard of the limit; no classification was indeterminate, query-failed or non-finite |

### 2.2 Measurement error (groups A and Z; supplied true alignment)

Populations and decomposition are those of section 1.4. Signed statistics use determined signs; sign-ambiguous
points (about 0.1 % of inliers under noise) are in the magnitude population only. Pooled over five seeds.

| cell | σ (mm) | signed n | signed bias (mm) | signed RMSE (mm) | magnitude n | magnitude bias (mm) | magnitude bias / σ | max algorithm error (mm) |
|---|---|---|---|---|---|---|---|---|
| Z_s0.05_N20000 | 0.05 | 99894 | 8.98e-05 | 0.0500 | 100000 | 0.0399 | 0.798 | 1.78e-15 |
| Z_s0.075_N20000 | 0.075 | 99937 | 3.11e-04 | 0.0749 | 100000 | 0.0598 | 0.797 | 1.79e-15 |
| Z_s0.1_N20000 | 0.1 | 99950 | 6.60e-04 | 0.0998 | 100000 | 0.0796 | 0.796 | 1.78e-15 |
| Z_s0.125_N20000 | 0.125 | 99965 | 1.12e-03 | 0.1246 | 100000 | 0.0994 | 0.796 | 1.79e-15 |
| A_bump_s0.02 | 0.02 | 99689 | -1.34e-05 | 0.0200 | 100000 | 0.0156 | 0.781 | 1.78e-15 |
| A_bump_s0.05 | 0.05 | 99872 | 9.13e-05 | 0.0500 | 100000 | 0.0391 | 0.782 | 1.79e-15 |
| A_bump_s0.1 | 0.1 | 99933 | 6.39e-04 | 0.0998 | 100000 | 0.0783 | 0.783 | 1.79e-15 |
| A_pocket_s0.02 | 0.02 | 99691 | -1.36e-05 | 0.0200 | 100000 | 0.0156 | 0.779 | 1.78e-15 |
| A_pocket_s0.05 | 0.05 | 99872 | 9.13e-05 | 0.0500 | 100000 | 0.0389 | 0.779 | 1.79e-15 |
| A_pocket_s0.1 | 0.1 | 99934 | 6.39e-04 | 0.0998 | 100000 | 0.0777 | 0.777 | 1.79e-15 |
| A_bump_s0.05_f0.01 | 0.05 | 99872 | 9.13e-05 | 0.0500 | 100000 | 0.0391 | 0.782 | 1.79e-15 |

- **Numerical algorithm error** (`d̂ − d_obs`, `a − |d_obs|`) is at round-off: RMSE 3.4e-16 to 3.7e-16 mm in the cells above and a
  maximum of 1.8e-15 mm in every run except the three near-tie points of section 2.8.
- **Total estimation error** relative to the underlying surface equals the noise-induced component in these runs.
  The signed RMSE equals σ (0.0200 / 0.0500 / 0.0998 mm for σ 0.02 / 0.05 / 0.10 mm) and the signed bias is within
  1.1e-3 mm (below 1 % of σ).
- **Unsigned magnitude is biased upward** by 0.78 σ to 0.80 σ over all inliers (the folded-normal value is 0.798 σ), because
  the sign of the noise is not available in magnitude. On the flat-pocket defect support the signed and unsigned
  error relative to the injected displacement have the same RMSE (0.0502 mm at σ 0.05) and a magnitude bias of at most
  2.1e-3 mm; on the Gaussian bump support (where the displacement varies) the magnitude bias is larger (9.2e-3 mm at σ 0.05).
  All 59 317 injected samples were geometrically justified.
- **Peak quantities** (over the geometric-defect inliers with a valid measurement, mean [range] over seeds):

| cell | sampling effect (mm) | measurement-noise effect (mm) | numerical effect (mm) | region numerical effect (mm) |
|---|---|---|---|---|
| A_bump_s0.02 | 0.0032 [0.0011, 0.0065] | 0.025 [0.0001, 0.051] | 0 | 0 |
| A_bump_s0.05 | 0.0032 [0.0011, 0.0065] | 0.089 [0.047, 0.146] | 0 | 0 |
| A_bump_s0.1 | 0.0032 [0.0011, 0.0065] | 0.205 [0.157, 0.304] | 0 | 0 |
| A_pocket_s0.02 | 0 | 0.073 [0.059, 0.086] | 0 | 0 |
| A_pocket_s0.05 | 0 | 0.182 [0.148, 0.214] | 0 | 0 |
| A_pocket_s0.1 | 0 | 0.364 [0.297, 0.429] | 0 | 0 |

  The sampling effect (continuum amplitude minus noiseless sampled peak) is a property of the sampling, the noise
  effect (observed minus noiseless sampled peak) is the extreme-value bias of a maximum over about 470 noisy points
  (larger for the flat pocket, whose 473 samples all share the same underlying value), and the numerical effect
  (estimated minus observed peak) is zero to the printed precision. The accepted-region peak equals the observed peak over the
  region's members.

### 2.3 Defect detection (groups E, P, N)

### T2. Defect detection (groups E, P, N)

`λ` is the predicted number of noiseless samples exceeding the band. Counts are runs out of 5 (restricted to runs whose noiseless sampled part exceeds the tolerance, S_sample, for the rates); intervals are exact 95 %. Violation-detecting: an accepted region with at least 50 % noiseless exceedance members; localizing: at least 50 % geometric membership. Mean centroid error is a descriptive localization metric.

| cell | λ | S_sample runs | localizing runs | violation region (S_sample runs) | verdict FAIL (S_sample runs) | PASS | INCONCLUSIVE | INSUFF. COV. | mean exceedance pts | centroid err (mm) | coverage |
|---|---|---|---|---|---|---|---|---|---|---|---|
| E_A0.225_R2 | 0.0 | 0/5 | 0/5 | NA | NA | 5 | 0 | 0 | 0.0 | NA | 1.000 |
| E_A0.225_R3.5 | 0.0 | 0/5 | 0/5 | NA | NA | 5 | 0 | 0 | 0.0 | NA | 1.000 |
| E_A0.225_R5 | 0.0 | 0/5 | 0/5 | NA | NA | 5 | 0 | 0 | 0.0 | NA | 1.000 |
| E_A0.275_R2 | 2.2 | 5/5 | 0/5 | 0/5 [0.00, 0.52] | 0/5 [0.00, 0.52] | 0 | 5 | 0 | 2.6 | NA | 1.000 |
| E_A0.275_R3.5 | 6.8 | 5/5 | 0/5 | 0/5 [0.00, 0.52] | 0/5 [0.00, 0.52] | 0 | 5 | 0 | 7.8 | NA | 1.000 |
| E_A0.275_R5 | 13.8 | 5/5 | 0/5 | 0/5 [0.00, 0.52] | 0/5 [0.00, 0.52] | 0 | 5 | 0 | 14.6 | NA | 1.000 |
| E_A0.35_R2 | 7.8 | 5/5 | 0/5 | 0/5 [0.00, 0.52] | 0/5 [0.00, 0.52] | 0 | 5 | 0 | 8.2 | NA | 1.000 |
| E_A0.35_R3.5 | 23.8 | 5/5 | 5/5 | 5/5 [0.48, 1.00] | 5/5 [0.48, 1.00] | 0 | 0 | 0 | 26.6 | 0.12 | 1.000 |
| E_A0.35_R5 | 48.6 | 5/5 | 5/5 | 5/5 [0.48, 1.00] | 5/5 [0.48, 1.00] | 0 | 0 | 0 | 50.2 | 0.12 | 1.000 |
| E_A0.5_R2 | 15.8 | 5/5 | 0/5 | 0/5 [0.00, 0.52] | 0/5 [0.00, 0.52] | 0 | 5 | 0 | 17.8 | NA | 1.000 |
| E_A0.5_R3.5 | 48.5 | 5/5 | 5/5 | 5/5 [0.48, 1.00] | 5/5 [0.48, 1.00] | 0 | 0 | 0 | 50.2 | 0.12 | 1.000 |
| E_A0.5_R5 | 99.0 | 5/5 | 5/5 | 5/5 [0.48, 1.00] | 5/5 [0.48, 1.00] | 0 | 0 | 0 | 97.8 | 0.12 | 1.000 |
| P_R1_N5000 | 4.8 | 5/5 | 0/5 | 0/5 [0.00, 0.52] | 0/5 [0.00, 0.52] | 0 | 0 | 5 | 5.8 | NA | 0.862 |
| P_R1_N10000 | 9.5 | 5/5 | 0/5 | 0/5 [0.00, 0.52] | 0/5 [0.00, 0.52] | 0 | 5 | 0 | 12.0 | NA | 0.997 |
| P_R1_N20000 | 19.0 | 5/5 | 0/5 | 0/5 [0.00, 0.52] | 0/5 [0.00, 0.52] | 0 | 5 | 0 | 20.4 | NA | 1.000 |
| P_R1_N40000 | 38.1 | 5/5 | 5/5 | 5/5 [0.48, 1.00] | 5/5 [0.48, 1.00] | 0 | 0 | 0 | 39.0 | 0.08 | 1.000 |
| P_R1.5_N5000 | 10.7 | 5/5 | 0/5 | 0/5 [0.00, 0.52] | 0/5 [0.00, 0.52] | 0 | 0 | 5 | 13.8 | NA | 0.862 |
| P_R1.5_N10000 | 21.4 | 5/5 | 2/5 | 2/5 [0.05, 0.85] | 2/5 [0.05, 0.85] | 0 | 3 | 0 | 24.8 | 0.13 | 0.997 |
| P_R1.5_N20000 | 42.8 | 5/5 | 5/5 | 5/5 [0.48, 1.00] | 5/5 [0.48, 1.00] | 0 | 0 | 0 | 45.0 | 0.10 | 1.000 |
| P_R1.5_N40000 | 85.7 | 5/5 | 5/5 | 5/5 [0.48, 1.00] | 5/5 [0.48, 1.00] | 0 | 0 | 0 | 90.0 | 0.08 | 1.000 |
| P_R2.5_N5000 | 29.7 | 5/5 | 2/5 | 2/5 [0.05, 0.85] | 0/5 [0.00, 0.52] | 0 | 0 | 5 | 31.0 | 0.41 | 0.862 |
| P_R2.5_N10000 | 59.5 | 5/5 | 5/5 | 5/5 [0.48, 1.00] | 5/5 [0.48, 1.00] | 0 | 0 | 0 | 62.0 | 0.18 | 0.997 |
| P_R2.5_N20000 | 119.0 | 5/5 | 5/5 | 5/5 [0.48, 1.00] | 5/5 [0.48, 1.00] | 0 | 0 | 0 | 115.0 | 0.10 | 1.000 |
| P_R2.5_N40000 | 238.0 | 5/5 | 5/5 | 5/5 [0.48, 1.00] | 5/5 [0.48, 1.00] | 0 | 0 | 0 | 241.4 | 0.09 | 1.000 |
| N_A-0.125_s0 | 0.0 | 0/5 | 0/5 | NA | NA | 5 | 0 | 0 | 0.0 | NA | 1.000 |
| N_A-0.125_s0.05 | 0.0 | 0/5 | 0/5 | NA | NA | 4 | 1 | 0 | 0.0 | NA | 1.000 |
| N_A-0.125_s0.1 | 0.0 | 0/5 | 0/5 | NA | NA | 0 | 5 | 0 | 0.0 | NA | 1.000 |
| N_A-0.225_s0 | 0.0 | 0/5 | 0/5 | NA | NA | 5 | 0 | 0 | 0.0 | NA | 1.000 |
| N_A-0.225_s0.05 | 0.0 | 0/5 | 4/5 | NA | NA | 0 | 1 | 0 | 0.0 | 0.30 | 1.000 |
| N_A-0.225_s0.1 | 0.0 | 0/5 | 4/5 | NA | NA | 0 | 1 | 0 | 0.0 | 0.20 | 1.000 |
| N_A-0.275_s0 | 119.0 | 5/5 | 5/5 | 5/5 [0.48, 1.00] | 5/5 [0.48, 1.00] | 0 | 0 | 0 | 115.0 | 0.10 | 1.000 |
| N_A-0.275_s0.05 | 119.0 | 5/5 | 5/5 | 5/5 [0.48, 1.00] | 5/5 [0.48, 1.00] | 0 | 0 | 0 | 115.0 | 0.16 | 1.000 |
| N_A-0.275_s0.1 | 119.0 | 5/5 | 5/5 | 5/5 [0.48, 1.00] | 5/5 [0.48, 1.00] | 0 | 0 | 0 | 115.0 | 0.13 | 1.000 |
| N_A-0.5_s0 | 119.0 | 5/5 | 5/5 | 5/5 [0.48, 1.00] | 5/5 [0.48, 1.00] | 0 | 0 | 0 | 115.0 | 0.10 | 1.000 |
| N_A-0.5_s0.05 | 119.0 | 5/5 | 5/5 | 5/5 [0.48, 1.00] | 5/5 [0.48, 1.00] | 0 | 0 | 0 | 115.0 | 0.10 | 1.000 |
| N_A-0.5_s0.1 | 119.0 | 5/5 | 5/5 | 5/5 [0.48, 1.00] | 5/5 [0.48, 1.00] | 0 | 0 | 0 | 115.0 | 0.10 | 1.000 |

Region classes summed over the five seeds of each cell (all accepted regions):

| cell | accepted regions | localizing | violation-detecting | noise-induced | spurious |
|---|---|---|---|---|---|
| E_A0.35_R3.5 | 5 | 5 | 5 | 0 | 0 |
| E_A0.35_R5 | 5 | 5 | 5 | 0 | 0 |
| E_A0.5_R3.5 | 5 | 5 | 5 | 0 | 0 |
| E_A0.5_R5 | 5 | 5 | 5 | 0 | 0 |
| P_R1_N40000 | 5 | 5 | 5 | 0 | 0 |
| P_R1.5_N10000 | 2 | 2 | 2 | 0 | 0 |
| P_R1.5_N20000 | 5 | 5 | 5 | 0 | 0 |
| P_R1.5_N40000 | 5 | 5 | 5 | 0 | 0 |
| P_R2.5_N5000 | 2 | 2 | 2 | 0 | 0 |
| P_R2.5_N10000 | 5 | 5 | 5 | 0 | 0 |
| P_R2.5_N20000 | 5 | 5 | 5 | 0 | 0 |
| P_R2.5_N40000 | 5 | 5 | 5 | 0 | 0 |
| N_A-0.225_s0.05 | 4 | 4 | 0 | 4 | 0 |
| N_A-0.225_s0.1 | 4 | 4 | 0 | 4 | 0 |
| N_A-0.275_s0 | 5 | 5 | 5 | 0 | 0 |
| N_A-0.275_s0.05 | 5 | 5 | 5 | 0 | 0 |
| N_A-0.275_s0.1 | 5 | 5 | 5 | 0 | 0 |
| N_A-0.5_s0 | 5 | 5 | 5 | 0 | 0 |
| N_A-0.5_s0.05 | 5 | 5 | 5 | 0 | 0 |
| N_A-0.5_s0.1 | 5 | 5 | 5 | 0 | 0 |
| Z_s0.125_N80000 | 170 | 0 | 0 | 0 | 170 |
| O_bump_f0 | 5 | 5 | 5 | 0 | 0 |
| O_bump_f0.001 | 5 | 5 | 5 | 0 | 0 |
| O_bump_f0.01 | 5 | 5 | 5 | 0 | 0 |
| O_bump_f0.05 | 5 | 5 | 5 | 0 | 0 |
| A_bump_s0.02 | 5 | 5 | 5 | 0 | 0 |
| A_bump_s0.05 | 5 | 5 | 5 | 0 | 0 |
| A_bump_s0.1 | 5 | 5 | 5 | 0 | 0 |
| A_pocket_s0.02 | 5 | 5 | 5 | 0 | 0 |
| A_pocket_s0.05 | 5 | 5 | 5 | 0 | 0 |
| A_pocket_s0.1 | 5 | 5 | 5 | 0 | 0 |
| A_bump_s0.05_f0.01 | 5 | 5 | 5 | 0 | 0 |
| C2_V1 | 5 | 5 | 5 | 0 | 0 |
| C2_V2 | 5 | 5 | 5 | 0 | 0 |
| C2_V3 | 5 | 5 | 5 | 0 | 0 |

- **Region acceptance is decided per run by the configured minimum support of 25 actual connected exceedance points** (single-linkage
  components within the 1.0 mm cluster radius, SPEC §9.3). The mean realized exceedance counts quoted below are averages over the five
  seeds of a cell, used only to describe where acceptance occurred; they are not an alternative minimum-support threshold, and a run whose
  realized exceedances do not form a connected component of at least 25 points gives no accepted region whatever the cell mean. Every cell
  with a mean realized exceedance of at most 20.4 points gave no accepted region in any run (for example E_A0.5_R2, 17.8, and
  P_R1_N20000, 20.4: 0 of 5); the cell with 24.8 (P_R1.5_N10000) gave 2 of 5; cells with at least 26.6 gave a region in every run,
  except P_R2.5_N5000 (31.0 points, 2 of 5, where the clusters fragment at the lowest density). The transition between cell means of
  roughly 20 and 27 points is consistent with the configured 25-point minimum; it is a property of these fixed parameters, not a
  universal minimum detectable size.
- **The interaction of extent, density, clustering radius and minimum support is visible:** the same pocket (R = 1 mm) is not
  accepted at N = 10000 or 20000 (12.0 and 20.4 exceedance points) but accepted at N = 40000 (39.0); a larger pocket at the
  lowest density (P_R2.5_N5000, about 31 exceedance points) was accepted in only 2 of 5 runs with the largest centroid error
  (0.41 mm), where the mean neighbour count within the clustering radius (about 4.8) is near the percolation value and the
  region fragments.
- **Exceedance without an accepted region is INCONCLUSIVE** (never PASS): 38 non-compliant runs. **Sampling miss**
  (a compliant-looking scan of a non-compliant surface) was not observed: the cell with the lowest expected exceedance
  (E_A0.275_R2, 2.2) still had at least one exceedance point in all five runs.
- **Insufficient coverage masks detection:** all 15 runs at N = 5000 (estimated coverage 0.862, below 0.95) gave INSUFFICIENT
  COVERAGE, including 2 runs in which a violation-detecting region was accepted (the reason is retained, the verdict is not FAIL).

### 2.4 Tolerance classification under noise (M1 and M2)

### T3. Point-level classification (inliers; M1 reference = noisy observation, M2 reference = underlying surface)
Pooled counts over five seeds. Resolved-only precision, recall and FPR are conditional on a resolved classification and exclude boundary points; conservative recall counts unresolved positives as missed; unresolved = indeterminate + query-failed + non-finite. NA: undefined (zero denominator).
| cell | ref | n | TP | FP | TN | FN | unresolved | boundary | precision | recall (resolved) | recall (cons.) | FPR | identity |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| N_A-0.125_s0 | M2 | 100000 | 0 | 0 | 100000 | 0 | 0 | 0 | NA | NA | NA | 0.00000 | ok |
| N_A-0.125_s0.05 | M2 | 100000 | 0 | 1 | 99999 | 0 | 0 | 0 | 0.000 | NA | NA | 0.00001 | ok |
| N_A-0.125_s0.1 | M2 | 100000 | 0 | 1290 | 98710 | 0 | 0 | 0 | 0.000 | NA | NA | 0.01290 | ok |
| N_A-0.225_s0 | M2 | 100000 | 0 | 0 | 100000 | 0 | 0 | 0 | NA | NA | NA | 0.00000 | ok |
| N_A-0.225_s0.05 | M2 | 100000 | 0 | 189 | 99811 | 0 | 0 | 0 | 0.000 | NA | NA | 0.00189 | ok |
| N_A-0.225_s0.1 | M2 | 100000 | 0 | 1474 | 98526 | 0 | 0 | 0 | 0.000 | NA | NA | 0.01474 | ok |
| N_A-0.275_s0 | M2 | 100000 | 575 | 0 | 99425 | 0 | 0 | 0 | 1.000 | 1.000 | 1.000 | 0.00000 | ok |
| N_A-0.275_s0.05 | M2 | 100000 | 405 | 0 | 99425 | 170 | 0 | 0 | 1.000 | 0.704 | 0.704 | 0.00000 | ok |
| N_A-0.275_s0.1 | M2 | 100000 | 360 | 1232 | 98193 | 215 | 0 | 0 | 0.226 | 0.626 | 0.626 | 0.01239 | ok |
| N_A-0.5_s0 | M2 | 100000 | 575 | 0 | 99425 | 0 | 0 | 0 | 1.000 | 1.000 | 1.000 | 0.00000 | ok |
| N_A-0.5_s0.05 | M2 | 100000 | 575 | 0 | 99425 | 0 | 0 | 0 | 1.000 | 1.000 | 1.000 | 0.00000 | ok |
| N_A-0.5_s0.1 | M2 | 100000 | 571 | 1232 | 98193 | 4 | 0 | 0 | 0.317 | 0.993 | 0.993 | 0.01239 | ok |
| A_bump_s0.02 | M2 | 100000 | 459 | 19 | 99492 | 30 | 0 | 0 | 0.960 | 0.939 | 0.939 | 0.00019 | ok |
| A_bump_s0.05 | M2 | 100000 | 431 | 55 | 99456 | 58 | 0 | 0 | 0.887 | 0.881 | 0.881 | 0.00055 | ok |
| A_bump_s0.1 | M2 | 100000 | 398 | 1336 | 98175 | 91 | 0 | 0 | 0.230 | 0.814 | 0.814 | 0.01343 | ok |
| A_pocket_s0.02 | M2 | 100000 | 2374 | 0 | 97626 | 0 | 0 | 0 | 1.000 | 1.000 | 1.000 | 0.00000 | ok |
| A_pocket_s0.05 | M2 | 100000 | 2374 | 0 | 97626 | 0 | 0 | 0 | 1.000 | 1.000 | 1.000 | 0.00000 | ok |
| A_pocket_s0.1 | M2 | 100000 | 2360 | 1188 | 96438 | 14 | 0 | 0 | 0.665 | 0.994 | 0.994 | 0.01217 | ok |
| A_bump_s0.05_f0.01 | M2 | 100000 | 431 | 55 | 99456 | 58 | 0 | 0 | 0.887 | 0.881 | 0.881 | 0.00055 | ok |

- **M1 (classifier against the analytic noisy observation): no misclassified, unresolved or boundary point in any run**
  (inliers and outliers); the classifier agrees with the analytic classification of what it was given.
- **M2 (classifier against the underlying noiseless surface)** degrades with noise, as expected, and it must be read with its
  denominators: resolved-only precision, recall and FPR are conditional on a resolved classification (here there were no unresolved
  points, so unresolved rates are zero and the conservative recall equals the resolved recall). In group N at σ = 0.10 mm
  the false-positive rate on compliant points is 1.2 to 1.5 % (1232 to 1474 of about 98 000 compliant points over five runs),
  which dominates the number of flagged points (precision 0.23 to 0.32, with 360 to 571 true positives). With the defect near the
  limit (A = −0.275 mm), noise pushes real exceedances back inside the limit: recall 0.70 at σ 0.05 and 0.63 at σ 0.10. The
  noiseless cells have perfect agreement (precision and recall 1.0). NA entries are undefined ratios (no positive in the reference).
- **Geometric membership is not out-of-tolerance status:** for the bump, 2374 inliers per five runs are geometric members, of which
  about 20 % exceed the limit noiselessly (about 100 per run of about 475).

### 2.5 Part-level verdicts against the two reference definitions

### T4. Part-level verdicts against the two reference definitions

**S_sample** (noiseless sampled part exceeds the tolerance). Columns: PASS / FAIL / INCONCLUSIVE / INSUFFICIENT COVERAGE.

| reference | runs | PASS | FAIL | INCONCLUSIVE | INSUFF. COV. |
|---|---|---|---|---|---|
| reference non-compliant | 205 | 0 | 137 | 38 | 30 |
| reference compliant | 125 | 49 | 13 | 48 | 15 |

Missed detections (PASS, non-compliant): 0/205 [0.00, 0.02]. False alarms (FAIL, compliant): 13/125 [0.06, 0.17]. INCONCLUSIVE and INSUFFICIENT COVERAGE are not counted as either.

**S_surface** (continuum peak amplitude exceeds the tolerance). Columns: PASS / FAIL / INCONCLUSIVE / INSUFFICIENT COVERAGE.

| reference | runs | PASS | FAIL | INCONCLUSIVE | INSUFF. COV. |
|---|---|---|---|---|---|
| reference non-compliant | 205 | 0 | 137 | 38 | 30 |
| reference compliant | 125 | 49 | 13 | 48 | 15 |

Missed detections (PASS, non-compliant): 0/205 [0.00, 0.02]. False alarms (FAIL, compliant): 13/125 [0.06, 0.17]. INCONCLUSIVE and INSUFFICIENT COVERAGE are not counted as either.

S_sample and S_surface coincide in every run of this matrix (no run had a continuum violation without an exceedance sample),
so the two cross-tabulations are numerically identical; they are nevertheless separate definitions and are not combined.
The reference describes the component; the verdict is the output of the configured policy. The policy never produced PASS for a
non-compliant reference (0 of 205; the policy treats any out-of-tolerance point as blocking PASS), and returned FAIL on a
compliant reference in 13 of 125 runs: 8 in cells whose underlying surface is within tolerance but whose noisy observation
exceeded it (N_A−0.225 at σ 0.05 and 0.10, 4 of 5 each; noise-induced regions on a geometrically defective but compliant
surface) and 5 on the defect-free part at σ = 0.125 mm with N = 80000 (spurious regions). A further 48 compliant runs were
INCONCLUSIVE and 15 INSUFFICIENT COVERAGE; these are unresolved outcomes, not successful inspections.

### 2.6 Defect-free noise null (group Z) and outliers (group O)

### T5. Defect-free noise null (group Z) and outlier sensitivity (group O)

| cell | mean observed exceedances / run | isolated pts | undersupported pts | accepted regions (5 runs) | PASS / FAIL / INCONCL. / INSUFF. | coverage |
|---|---|---|---|---|---|---|
| Z_s0.05_N20000 | 0.0 | 0.0 | 0.0 | 0 | 5 / 0 / 0 / 0 | 1.000 |
| Z_s0.05_N80000 | 0.0 | 0.0 | 0.0 | 0 | 5 / 0 / 0 / 0 | 1.000 |
| Z_s0.075_N20000 | 18.2 | 18.2 | 0.0 | 0 | 0 / 0 / 5 / 0 | 1.000 |
| Z_s0.075_N80000 | 68.0 | 62.2 | 5.8 | 0 | 0 / 0 / 5 / 0 | 1.000 |
| Z_s0.1_N20000 | 247.4 | 193.4 | 54.0 | 0 | 0 / 0 / 5 / 0 | 1.000 |
| Z_s0.1_N80000 | 962.6 | 378.6 | 584.0 | 0 | 0 / 0 / 5 / 0 | 1.000 |
| Z_s0.125_N20000 | 895.6 | 369.4 | 526.2 | 0 | 0 / 0 / 5 / 0 | 1.000 |
| Z_s0.125_N80000 | 3530.2 | 126.4 | 1387.2 | 170 | 0 / 5 / 0 / 0 | 1.000 |

Outliers (group O; outlier accounting pooled over five seeds):

| cell | outliers | flagged out of tolerance | isolated | undersupported | in regions | accepted regions | spurious regions | PASS / FAIL / INCONCL. / INSUFF. | coverage |
|---|---|---|---|---|---|---|---|---|---|
| O_none_f0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 5 / 0 / 0 / 0 | 0.9999 |
| O_none_f0.001 | 100 | 93 | 93 | 0 | 0 | 0 | 0 | 0 / 0 / 5 / 0 | 0.9999 |
| O_none_f0.01 | 1010 | 928 | 713 | 215 | 0 | 0 | 0 | 0 / 0 / 5 / 0 | 1.0000 |
| O_none_f0.05 | 5265 | 4842 | 1491 | 3351 | 0 | 0 | 0 | 0 / 0 / 5 / 0 | 1.0000 |
| O_bump_f0 | 0 | 0 | 0 | 0 | 0 | 5 | 0 | 0 / 5 / 0 / 0 | 0.9999 |
| O_bump_f0.001 | 100 | 94 | 92 | 0 | 2 | 5 | 0 | 0 / 5 / 0 / 0 | 0.9999 |
| O_bump_f0.01 | 1010 | 902 | 692 | 196 | 14 | 5 | 0 | 0 / 5 / 0 / 0 | 1.0000 |
| O_bump_f0.05 | 5265 | 4751 | 1524 | 3114 | 113 | 5 | 0 | 0 / 5 / 0 / 0 | 1.0000 |
| A_bump_s0.05_f0.01 | 1010 | 977 | 698 | 270 | 9 | 5 | 0 | 0 / 5 / 0 / 0 | 0.9999 |

- Predicted false exceedances per run (n P(|noise| > 0.25 mm)) were 17.2 / 68.7 (σ 0.075), 248 / 994 (σ 0.10) and 910 / 3640 (σ 0.125)
  for N = 20000 / 80000; observed 18.2 / 68.0, 247.4 / 962.6 and 895.6 / 3530.2. PASS occurred only at σ = 0.05 mm (10 of 10).
- **Density raises false-region risk at fixed noise, radius and support:** at σ = 0.125 mm and N = 20000 the 896 exceedances
  per run formed no accepted region (verdict INCONCLUSIVE), whereas at N = 80000 the 3530 exceedances per run formed 34
  spurious regions per run (FAIL in 5 of 5). The prediction of "possible" false regions was therefore an under-statement at
  this corner.
- **Outliers:** about 92 % to 93 % of in-volume outliers exceeded the limit (93 of 100, 928 of 1010, 4842 of 5265). Any fraction
  of 0.001 or more removed PASS (INCONCLUSIVE in 15 of 15 defect-free runs); no accepted false region appeared at fractions up to 0.05
  (3351 undersupported outlier-driven points in five runs). With the bump present the verdict stayed FAIL, and outlier points joined the
  real region (2, 14 and 113 outlier points over five runs at 0.001, 0.01 and 0.05), a documented limitation of projected outliers
  (SPEC §9.3), not removed by label (SPEC §11.1). Paired inlier measurements, errors, sign states and confusions were identical to the
  outlier-free runs in all 5940 compared columns, after the paired inliers had been verified identical by fingerprint.

### 2.7 Coverage versus density and partial observation (groups C1, C2)

### T6. Coverage versus sampling density and partial observation (groups C1, C2; P at N = 5000 for reference)

| cell | mean support points | Poisson P(≥3) (prediction) | estimated coverage mean [range] | PASS / FAIL / INCONCL. / INSUFF. |
|---|---|---|---|---|
| C1_N1000 | 0.95 | 0.072 | 0.0765 [0.0688, 0.0870] | 0 / 0 / 0 / 5 |
| C1_N2500 | 2.38 | 0.425 | 0.4419 [0.4336, 0.4522] | 0 / 0 / 0 / 5 |
| C1_N5000 | 4.76 | 0.854 | 0.8622 [0.8534, 0.8672] | 0 / 0 / 0 / 5 |
| C1_N10000 | 9.52 | 0.996 | 0.9968 [0.9958, 0.9978] | 5 / 0 / 0 / 0 |

| cell | nominal facing-area fraction | estimated coverage mean [range] | estimated − nominal | PASS / FAIL / INCONCL. / INSUFF. | localizing region runs |
|---|---|---|---|---|---|
| C2_V1 | 0.3030 | 0.3338 [0.3322, 0.3348] | 0.0308 | 0 / 0 / 0 / 5 | 5/5 |
| C2_V2 | 0.4242 | 0.4538 [0.4528, 0.4546] | 0.0296 | 0 / 0 / 0 / 5 | 5/5 |
| C2_V3 | 0.5000 | 0.5294 [0.5286, 0.5304] | 0.0294 | 0 / 0 / 0 / 5 | 5/5 |

Estimated correspondence-support coverage tracks the Poisson prediction of the support count (0.077 / 0.442 / 0.862 / 0.997
observed against 0.072 / 0.425 / 0.854 / 0.996 predicted) although the surface was entirely facing and unoccluded in all four
cells: it is a property of sampling density, support radius and minimum support, not of physical visibility. In the partial views
the estimate exceeds the nominal facing-area fraction by about 0.030 (the edge strip within the support radius of observed
points); all three views gave INSUFFICIENT COVERAGE with the localizing defect region retained (5 of 5). The equality of
facing and visible fractions holds only for this convex box and ideal directional view.

### 2.8 Numerical discrepancies and their explanation

Three of 7 253 499 evaluated points (all in group Z at N = 80000: `Z_s0.075_N80000:4`, `Z_s0.075_N80000:5`,
`Z_s0.125_N80000:1`; scan indices 72164, 68055, 30772; `discrepancies.csv`) had an unsigned and signed estimate that differs
from the analytic reference by more than the consistency bound B (8.9e-13 mm): 2.7e-11, 4.6e-9 and 5.5e-9 mm. Independent
double-precision brute-force minimum distance over all twelve triangles reproduces the analytic value to 4e-16 mm, so the harness
reference is correct. In every case the pipeline selected the coplanar neighbour of the truly nearest triangle (face 10 instead of 11,
2 instead of 3, 4 instead of 5), and the point lies 1.8e-6, 2.6e-5 and 2.6e-5 mm from the diagonal shared by the two coplanar
triangles (a distance of the order of the Float32 spacing at 40 mm, 3.8e-6 mm). The estimate is then the distance to the neighbour
triangle, larger by roughly (lateral distance)² / (2 d). This is the documented Float32 candidate-selection limitation of SPEC §6.10;
it is neither a harness error nor, on this evidence, a new implementation defect, and it confirms that B is a consistency convention, not
a proven nearest-surface bound. The three points were classified correctly (no M1 discrepancy), and the effect (below 1e-8 mm) is far
below any manufacturing tolerance, but it shows that exceeding B near shared edges is possible. No bound was relaxed and no
production code was changed.

### 2.9 Conclusions supported by these runs

1. On this box, with the supplied alignment, the measurement chain reproduces the analytic distance of the observed point to round-off
   (algorithm error about 1e-15 mm, three near-tie points up to 5.5e-9 mm); all remaining error is the injected noise: signed RMSE
   equals σ with negligible bias, and unsigned magnitude is biased by about +0.8 σ where the surface deviation is small.
2. A defect region is accepted only when a connected component of at least 25 exceedance points (1 mm cluster radius, configured
   minimum support of 25 points) exists in the run. Cells whose seed-mean exceedance count was at most 20.4 gave no accepted region and
   cells with at least 26.6 did (one exception, P_R2.5_N5000); the cell means describe where this occurred and are not a second
   threshold. Exceedance without an accepted region was reported as INCONCLUSIVE and never as PASS. Density, extent and amplitude
   trade off through the exceedance count; no minimum detectable defect size is claimed.
3. Noise at or above about a third of the tolerance converts a compliant part into INCONCLUSIVE (any out-of-tolerance point blocks PASS),
   and noise of half the tolerance with high sampling density produced spurious accepted regions (FAIL on a compliant part).
   The classifier itself was exact with respect to the noisy observation; the errors against the underlying surface are the noise.
4. A single outlier-driven exceedance removes PASS; outliers did not create accepted regions in these runs but contaminated real ones.
5. Estimated coverage depends on density and the support parameters; at the fixed minimum fraction it overrode detection at
   N = 5000 (INSUFFICIENT COVERAGE with accepted regions), and exceeded the nominal facing fraction by about 0.03 under partial views.

### 2.10 Limitations

- Five independent seeds per cell: intervals are wide (for example 5 of 5 has an exact 95 % lower bound of 0.48), cell-to-cell
  differences of one or two runs are not reliable, and the seed-to-seed dispersion of the continuous metrics is described by the
  seed range only.
- One convex box fixture with planar-face defects, one inspection configuration (tolerance 0.25 mm, radius 1.0 mm, support 25 points,
  coverage parameters fixed, coverage seed fixed at 7); no claim extends to other geometry, other parameters or real scanners.
- Isotropic Gaussian noise and uniformly distributed in-volume outliers only; random area-weighted sampling; supplied true alignment
  (registration error and defect absorption by ICP are outside this study, and no registration operating envelope is qualified).
- Exceedance and Poisson figures in section 1.5 are predictions; their agreement here (within a few percent for the noise null and
  coverage; larger deviations at the percolation corner) does not make them guarantees.
- `docs/inspection_validation.md` previously stated the defect centre as (10, 18.75, 10) mm and a support disc at y 13.75 to 23.75 mm;
  the mesh gives (10, 12.5, 10) mm (support disc at y 7.5 to 17.5 mm for R = 5 mm). That document has been corrected. The correction
  concerns the stated coordinates and edge margin only; its numerical results are unchanged because the validation uses the analytic
  distance of each point, not the centre.

### 2.11 Figures

Generated by `python3 -I scripts/analyze_scan_quality_results.py results/scan_quality docs/figures` (standard library only).

- `docs/figures/scan_quality_measurement_error.svg`: signed RMSE and bias against σ, unsigned magnitude bias in the defect-free null, algorithm error against B.
- `docs/figures/scan_quality_detection.svg`: region detection and FAIL rate against the expected exceedance count λ, with the configured minimum support marked.
- `docs/figures/scan_quality_verdicts.svg`: verdict composition of groups N and O with the two reference definitions.
- `docs/figures/scan_quality_classification.svg`: false exceedances in the defect-free null against σ and N, and M2 false positives and false negatives of group N.
- `docs/figures/scan_quality_coverage.svg`: estimated coverage against density with the Poisson prediction, and nominal facing fraction against estimated coverage.
