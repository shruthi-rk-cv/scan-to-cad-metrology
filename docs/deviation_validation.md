# Deviation measurement validation

Internal engineering validation of the deviation measurement (SPEC §9.1), the descriptive statistics
(SPEC §2) and the per-point CSV and colored PLY exports (SPEC §11.3, §18.2, §18.3) on a synthetic
fixture with known geometry. It is not a certification, it does not establish a global accuracy
of the Float32 candidate selection (SPEC §6.10), and it contains no registration, tolerance,
coverage or verdict result.

## 1. Method

- **Fixture.** `data/fixtures/package_box_40x25x10.stl`, an axis-aligned 40 × 25 × 10 mm box.
  20 000 surface samples, sampling seed 20240601.
- **Measurement.** The known true scan-to-CAD transformation is supplied directly to the
  production measurement chain (unsigned deviation, mode selection, signed and normal-projected
  deviation), which isolates measurement accuracy from registration error. The production
  deviation and report code receives only the scan, the transform and the CAD mesh; the harness
  joins the simulator ground truth to the results by scan index afterwards (SPEC §10.4).
- **Independent reference.** The analytic signed distance to the box, `q = |p − c| − h`,
  `sd = ‖max(q, 0)‖ + min(max(q_x, q_y, q_z), 0)`, evaluated at the true CAD-frame point of every
  inlier. It is used only in the harness.
- **Expected classes**, fixed from `|sd|` alone and independently of the measured value. With the
  SPEC §6.10 Float32 allowance `band`, the SPEC §15.1 bound `B = 100 ε s` (`s` the largest
  coordinate magnitude of mesh, scan and aligned points) and the derived guard `g = 2B`:
  `ZERO` (`|sd| ≤ g`: OnSurface or ambiguous within the band), `AMBIGUOUS` (`g < |sd| < band − g`),
  `BOUNDARY` (`|sd|` within `g` of the band: any state accepted), `DETERMINED` (`|sd| > band + g`:
  determined, sign of `sd`). Every point, including outliers, is expected to have a valid
  measurement.
- **Failures** (unexpected query failure, unexpected state, wrong sign, magnitude or signed error
  above `B`, accounting violation) are counted and fail the case. Nothing is removed from the
  comparison. The sign-agreement denominator is every inlier expected `DETERMINED`.
- **Injected displacement** (along the original CAD normal) is compared separately and only on
  geometrically justified samples (`| |sd| − |δ| | ≤ B` and the same sign). It is not used as a global
  signed-distance oracle. Outliers receive no injected displacement and no class expectation.

| Case | Setup |
|---|---|
| ideal | identity transform, no defect |
| outward | identity, Gaussian bump +0.5 mm (face 3, barycentric 0.25/0.25/0.5, support radius 5 mm, σ 2 mm) |
| inward | identity, flat pocket −0.5 mm (same centre and radius) |
| transformed | the bump with the rigid transform of `scripts/run_simulate_demo.sh` (30° about z, 10° about x, t = (12.5, −7.25, 30) mm) |
| accounting | transformed bump, view direction (0, 0, −1) with grazing tolerance 0.1, 2 % outliers (seed 99), noise σ 0 |

## 2. Results (single-thread run, Open3D 0.19.0)

All five cases pass with zero failures. `B` is 8.88e-13 mm (accounting: 1.10e-12 mm).

| Case | Scan points | Determined / ambiguous (observed) | Sign agreement | Max \|measured − analytic\| (unsigned magnitude, mm) | Max \|signed − analytic\| (mm) |
|---|---|---|---|---|---|
| ideal | 20 000 | 19 184 on surface (exactly 0) / 816 ambiguous | 0 / 0 | 0 | 0 |
| outward | 20 000 | 19 225 / 775 | 473 / 473 | 0 | 0 |
| inward | 20 000 | 19 225 / 775 | 473 / 473 | 0 | 0 |
| transformed | 20 000 | 12 782 / 7 218 | 473 / 473 | 1.42e-14 | 7.1e-15 |
| accounting | 8 655 (8 482 inliers + 173 outliers) | 5 596 / 3 059 | 473 / 473 | 7.1e-15 | 5.3e-15 |

- The largest residual (1.42e-14 mm, transformed case) is 62 times smaller than `B`; the
  accounting case residual (7.1e-15 mm) is 155 times smaller than its `B`.
- In every case all inliers expected `ZERO` were observed as exact zero (OnSurface) or ambiguous
  within the band; none was a nonzero determined sign. All inliers expected `DETERMINED` (473 in
  each defect case) were determined with the correct sign.
- Injected-displacement comparison: 473 displaced samples, all justified; maximum magnitude error
  2.6e-15 mm (outward), 1.8e-15 mm (inward), 7.4e-15 mm (transformed).
- Accounting case: 11 518 samples removed by visibility (simulator-nominal facing-area fraction
  0.424, which is not CAD surface coverage), 173 outliers retained, measured and exported;
  ledger 8 655 = 0 non-finite + 0 query failed + 8 655 measured; CSV rows 8 655; heatmap
  vertices 8 655.
- Inward case heatmap range accounting (range 0.5 mm): 432 values exactly at −R and 23 values
  beyond it by at most 1.8e-15 mm (round-off of the −0.5 mm pocket), reported as clipped.
- Normal-projected statistics equal the signed statistics where the closest point is in a
  triangle interior; `DETERMINED` is a conservative eligibility criterion for them, not a proof of
  the accuracy of the normal projection.

## 3. Reproduction

```
cmake --build build -j4 --target deviation_validation
scripts/run_deviation_validation.sh build/deviation_validation results/deviation_validation
```

The script runs the driver with `OMP_NUM_THREADS=1`, repeats it into `results/deviation_validation_repeat`
and compares all artifacts byte for byte. Generated files (git-ignored under `results/`):
`deviations.csv` and `heatmap.ply` (representative case `transformed`, visualization range 0.5 mm),
`per_case.csv` and `summary.txt` (configuration, seeds, mode, statistics, accounting, limitations).
The driver refuses an existing output directory.

## 4. Limitations

- Controlled, noise-free fixtures on a convex axis-aligned box. The bound `B` is a numerical
  consistency bound of these fixtures (SPEC §15.1), not a global accuracy guarantee: the Float32
  candidate selection may select a different triangle near ties (SPEC §6.10).
- The expected classes `AMBIGUOUS` and `BOUNDARY` (nonzero displacement within the Float32 band)
  contain no sample in any of the five cases (Gaussian tail samples did not fall into the band
  window), so the nonzero-within-band path is exercised only through the `ZERO` class.
- Noise, registration error, partial coverage estimation, manufacturing tolerance, defect
  clustering and verdicts are not part of this validation. Nominal CAD surface coverage is not
  estimated.
- The CSV export checks the supplied scan and transform against the stored aligned points
  bitwise. This is a consistency check of the supplied inputs, not proof of the provenance of
  the scan from which the records were computed.
- The visualization range (0.5 mm) belongs to the representative artifact only; it is not a
  manufacturing tolerance and not a production default.
