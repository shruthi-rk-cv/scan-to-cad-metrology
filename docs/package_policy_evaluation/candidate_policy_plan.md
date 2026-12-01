# Candidate acceptance policy: frozen before the independent validation (validation-only)

## Candidate policy (emulated with existing APIs; no production change)
Existing FPFH, RANSAC and trimmed ICP are unchanged. Preserved: finite+rigid transform, minimum mutual
correspondences, matched-subset degeneracy, coarse fitness floor and minimum geometric correspondences,
ICP outcome and the existing final gates (fitness >= 0.5, final inlier RMSE <= icp bound).
Changed (emulated by configuration of the existing run_auto_registration, not by editing it):
the coarse RMSE bound is set to the coarse evaluation distance (non-restrictive by construction, the
coarse RMSE is still recorded). Added: one final criterion on the final inlier RMSE at the ICP
correspondence distance (the existing independent final assessment value):

  RMSE_final <= B,  B^2 = 1/(pi rho_c) + sigma_n^2 + t^2,   rho_c = N_c / A_cad

 * 1/(pi rho_c): expected squared distance from a scan point lying on the surface to the nearest of an
   independent area-weighted CAD reference sample of density rho_c (2-D Poisson nearest-neighbour
   E[r^2] = 1/(pi rho)). Assumes independent samples, locally planar surface, nearest sample inside
   the correspondence distance (true here: floor << 2.4 mm), same noise-free surface. N_c = number of
   CAD reference samples, A_cad = total CAD surface area (operational quantities).
 * sigma_n^2: configured scanner noise (per-axis sigma, an operational configuration value) added in
   quadrature (normal component).
 * t^2: allowance for part-shape (defect-induced) residual: the RMS residual attributable to genuine
   shape deviation is allowed up to one inspection tolerance t. No other free parameter. This is a
   stated principle, not tuned; it is knowingly a trade-off (see limitation: defect-induced residual
   and misregistration residual are not separable by RMSE).
 * Truncation of the correspondence population at the correspondence distance (2.4 mm) limits the
   contribution of far outliers; the plain (untrimmed) RMSE over accepted correspondences is used,
   as in the existing final metric. Ground truth never enters the decision.
 Package: N_c=36000, A=806.627417, sigma_n=0.012, t=0.10 -> B = 0.13145 mm.
 Box fixture: N_c=24000, A=3300, sigma_n in {0,0.03}, t=0.25 -> B (sigma 0)=0.3281, (0.03)=0.3283 mm.
 L-prism fixture: N_c=24000, A=2728, t=0.25 -> computed in code with the same formula.
(The author knew, from the earlier diagnostic, final RMSE 0.085 (true pose), 0.118 (G, with ICP
absorption) and 0.33 (wrong corners at the true pose, no ICP) before fixing the formula; the formula
and the allowance t were fixed from the stated principle, not from searching values. The independent
runs below use new seeds and poses.)

## Pose-error labels (ground truth, scoring only; part displacement max over nominal CAD samples)
 ACCURATE <= 0.05 mm (= 0.5 t, the predeclared pose-error budget); DEGRADED (0.05, 0.10];
 TOLERANCE_EXCEEDING (0.10, 0.50]; GROSS > 0.50 mm OR wrong bevel corner.
 "Materially incorrect" = GROSS. "Metrology-unsuitable" = displacement > t (reported separately).
 Fixtures box/L-prism: existing benchmark labels (true pose / symmetry-equivalent / inaccurate).

## Independent validation set
 Package: seeds base 93000 + 1000k + stream, k = 1,2,3 (sampling +1, CAD ref +2, noise +3, outlier +4,
 pose +5, RANSAC +7); pose = sample_rigid_transform(theta<=90 deg, |t|<=10 mm per axis);
 sigma 0.012; N 36000; conditions: P0 defect-free; P1 Gaussian dent -0.04 R2 at (6,6,4); P2 -0.20;
 P3 +0.20; P4 flat recess -0.20 R13 at (10,7,4); P5 flat recess -0.40 R13 (limitation probe);
 P6 partial view (-1,-1,-2)/sqrt6 in the CAD frame grazing 0.1; P7 2 percent outliers. 24 runs.
 Fixtures (regression): L-prism and box, defect-free, sigma in {0, 0.03}, k=1..3, N=24000,
 intended pose range (90 deg, 25 mm), frozen box configuration unchanged. 12 runs.
 Original policy outcome = coarse RMSE <= original bound AND the same pipeline success (RANSAC is
 deterministic for equal inputs, so one run yields both outcomes).
 Inspection check (accepted candidate runs, package): verdict with the estimated alignment vs verdict
 with the true alignment (same configuration as the demonstration).
## Initialization stress tests (not end-to-end validation)
 Existing trimmed ICP (frozen package parameters) from: the three symmetry-image poses of the true
 pose; 30 deg and 90 deg about z through the body centre; 180 deg about (1,1,0)/sqrt2; translations
 10 mm and 30 mm along x; on the demonstration scans A (defect-free) and C (deep dent).
