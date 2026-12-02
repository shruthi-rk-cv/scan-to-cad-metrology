# Controlled inspection validation

Internal engineering validation of the inspection report chain (tolerance classification, defect
regions, coverage, verdict, CSV, PLY heatmap, JSON and HTML reports; SPEC §9, §11, §18) on a
synthetic fixture with known geometry. It is **controlled inspection validation with a supplied
alignment**: the known identity alignment is passed directly to the measurement, which isolates
inspection behaviour from registration error. It is not automatic-registration validation, not a
physical accuracy qualification, and the parameters are fixture parameters, not production defaults
or semiconductor manufacturing specifications (SPEC §12, §24 D7).

## 1. Fixture definitions and expectations (recorded before the first execution)

### 1.1 Common configuration

| Item | Value |
|---|---|
| CAD fixture | `data/fixtures/package_box_40x25x10.stl` (axis-aligned box 40 × 25 × 10 mm, area 3300 mm², 12 triangles) |
| Scan | 20 000 area-weighted surface samples, sampling seed 20240601 (about 6.06 points/mm², mean spacing about 0.41 mm), noise 0 |
| Alignment | supplied identity (`SUPPLIED_ALIGNMENT`) |
| Tolerance | symmetric 0.25 mm (`t_minus = t_plus`), inclusive |
| Defect grouping | cluster radius 1.0 mm, minimum region support 25 points |
| Coverage | 5000 reference samples, seed 7, support radius 1.0 mm, minimum support 3 points, minimum coverage fraction 0.95 |
| Heatmap range | 0.5 mm (visualization only) |
| ROI | none (the whole CAD surface is required) |

These values were fixed from the geometry and the sampling density before any case was run and are
not tuned to the observed verdicts. The density and Poisson figures below are approximate design
justification, not guaranteed outcomes.

### 1.2 Verified simulator behaviour

- **Defect geometry.** Face 3 is the second top triangle (z = 10). The centre barycentric
  coordinates (0.25, 0.25, 0.5) give the centre point (10, 12.5, 10). The patch (triangles reachable
  over shared edges through coplanar triangles) is the top face; the support disc of radius 5 mm
  (x 5..15, y 7.5..17.5) lies inside the top face (x 0..40, y 0..25) with a margin of at least 5 mm to every edge.
  The harness uses the analytic distance of each displaced point, not the centre, for its comparisons.
  The displaced sample is `p + delta · n`, `n = (0, 0, 1)`.
- **Gaussian profile (src/sim/defect_injection.cpp).** `phi(r) = (exp(-a) - exp(-b)) / (1 - exp(-b))`
  with `a = r² / (2 σ²)`, `b = R² / (2 σ²)`; `phi(0) = 1`, `phi(R) = 0` (shifted and renormalised
  Gaussian, truncated at R). With σ = 2 mm and R = 5 mm, `b = 3.125`. `delta = amplitude · phi`.
- **Flat pocket.** `delta = -0.5` mm for every sample of the patch with `r <= 5` mm.
- **Visibility (src/sim/scan_simulator.cpp).** A sample is retained iff
  `dot(n_scan, d_hat) < -grazing_tolerance` (strict), `d_hat` the unit direction from the scanner to
  the sample. With `view_direction_scan = (0, 0, -1)` and grazing tolerance 0.1, only the top face
  (normal (0, 0, 1), dot = -1) is retained: the side faces (dot = 0) and the bottom face (dot = +1)
  are removed. The face carrying the defect (face 3, top) is therefore observed. The nominal-facing
  area fraction is 1000 / 3300 = 0.30303.
- **Analytic deviation of a displaced sample.** A point above the top face interior at height
  `delta` (|delta| <= 0.5 mm, at least 5 mm from every edge) has its closest surface point
  directly below it, so `|d| = |delta|` and the sign is the sign of `delta`. The harness does not rely
  on this: it evaluates the independent analytic box signed distance of the defected point
  (`sd`, positive outside) and uses that, with the existing documented numerical bound
  `B = 100 eps s` and guard `g = 2B` (SPEC §15.1) as the only boundary treatment.

### 1.3 Analytic expectations

- **Outward defect.** Samples with `0.5 · phi(r) > 0.25` exceed the band: `exp(-a) > 0.5 (1 +
  exp(-b))`, `r² < 8 · (-ln(0.52197)) = 5.2013`, `r < 2.2807 mm`. Expected number of exceeding
  samples `pi · 5.2013 · 6.06 = 99` (Poisson standard deviation about 10), far above the minimum
  region support of 25. Expected: one accepted region, direction `POSITIVE`, no negative member.
- **Inward defect.** All samples of the patch with `r <= 5` have `delta = -0.5` and exceed the band
  (the existing deviation validation records 473 displaced samples). Expected: one accepted region
  with exactly the analytically expected members, direction `NEGATIVE`, no positive member, peak
  0.5 mm within `B`.
- **Region membership.** Every sample with analytic `|sd| > t + g` must be a member of an accepted
  region; no member may have analytic `|sd| < t - g`; samples within `g` of the limit may be on
  either side.
- **Partial observation.** The expected estimated coverage is the observed top face plus a thin
  strip of the side faces within the support radius of top-face support points: about
  `(1000 + 108) / 3300 = 0.34`. The harness checks `coverage < 0.95` and, as a sanity bound fixed
  now, `0.9 · 0.30303 <= coverage <= 0.30303 + 0.10`. The bump lies in the observed face: the
  region is accepted and its reason is retained while the verdict is `INSUFFICIENT COVERAGE`
  (SPEC §9.5 precedence).
- **Full observation.** Expected support per interior reference sample about 19 points
  (`6.06 · pi · 1²`); `P(fewer than 3)` is about 1e-6 per sample, so about 0.005 unobserved samples
  are expected among 5000 (not asserted; the assertions are `status = SUFFICIENT` and
  `coverage >= 0.95`).
- **Unsupported exceedances.** Added scan points (CAD frame, identity alignment), all exceeding
  0.25 mm:
  - isolated point I: (30, 6, 10.6) above the top face, `d = +0.6` mm, closest point (30, 6, 10);
  - group G of three points inside the box above the bottom face: (8, 10, 0.6), (8.6, 10, 0.6),
    (8, 10.6, 0.6), `d = -0.6` mm, closest points (8, 10, 0), (8.6, 10, 0), (8, 10.6, 0); pairwise
    spacing 0.6, 0.6 and 0.85 mm (all below 1.0 mm), so they are mutually connected;
  - I is at least 20 mm from G, so I is its own component.
  Neither component reaches 25 points. Expected: isolated 1 (index of I), undersupported 3 (the
  indices of G), zero regions, `INCONCLUSIVE`, coverage sufficient (the scan is otherwise complete).
- **Registration failure.** A harness-supplied failed gate (no registration algorithm is executed,
  and it is not an experimentally demonstrated automatic-registration failure): no verdict, no
  transform, no measurement, and only `report.html` and `result.json` are published, with the
  configured tolerance and parameters retained. This is the publication of the validation harness,
  which has no file-backed inputs and therefore writes no `manifest.json`. The production
  `inspect` command publishes `report.html`, `manifest.json` and `result.json` after a registration
  failure (`docs/inspection_command.md`, exit code 5); case E of
  `docs/final_system_verification.md` §6 is the command-level instance.

| Case | Setup | Expected |
|---|---|---|
| `pass` | no defect | PASS; 0 out of tolerance, indeterminate and query-failed points; coverage sufficient; 0 regions |
| `fail_outward` | Gaussian bump +0.5 mm (σ 2, R 5) | FAIL; 1 region, `POSITIVE`; about 99 members |
| `fail_inward` | flat pocket -0.5 mm (R 5) | FAIL; 1 region, `NEGATIVE`; members exactly the analytic set |
| `insufficient_coverage` | bump, view direction (0, 0, -1), grazing 0.1, no outliers | INSUFFICIENT COVERAGE; coverage below 0.95; reasons include `COVERAGE_BELOW_MINIMUM` and `CONFIRMED_DEFECT_REGION` |
| `inconclusive` | no defect, 1 isolated point and a 3-point group | INCONCLUSIVE; isolated 1, undersupported 3, 0 regions, coverage sufficient |
| `registration_failure` | failed gate | no verdict; HTML and JSON only |

## 2. Results (single-thread run, Open3D 0.19.0)

The cases were run once the section above had been recorded; no parameter was changed afterwards.
All six cases pass every check (`scripts/run_inspection_validation.sh`, repeat run byte-identical,
`build` and `build-tests` byte-identical).

| Case | Scan points | In / out / indet. / query-failed | Regions (points) | Isolated / under-supported | Peak abs. deviation (mm) | Direction | Coverage | Verdict | Reasons |
|---|---|---|---|---|---|---|---|---|---|
| pass | 20 000 | 20 000 / 0 / 0 / 0 | 0 | 0 / 0 | n/a | none | 1 (0 unobserved) | PASS | ALL_RESOLVED_IN_TOLERANCE |
| fail_outward | 20 000 | 19 906 / 94 / 0 / 0 | 1 (94) | 0 / 0 | 0.49742325 | POSITIVE | 1 | FAIL | CONFIRMED_DEFECT_REGION |
| fail_inward | 20 000 | 19 527 / 473 / 0 / 0 | 1 (473) | 0 / 0 | 0.50000000 | NEGATIVE | 1 | FAIL | CONFIRMED_DEFECT_REGION |
| insufficient_coverage | 6 018 | 5 924 / 94 / 0 / 0 | 1 (94) | 0 / 0 | 0.49742325 | POSITIVE | 0.3336 (3 332 unobserved) | INSUFFICIENT COVERAGE | COVERAGE_BELOW_MINIMUM, CONFIRMED_DEFECT_REGION |
| inconclusive | 20 004 | 20 000 / 4 / 0 / 0 | 0 | 1 / 3 | n/a | none | 1 | INCONCLUSIVE | UNSUPPORTED_EXCEEDANCES |
| registration_failure | n/a | n/a | n/a | n/a | n/a | n/a | n/a | no verdict | REGISTRATION_FAILED |

Expected versus observed:

- The outward exceedance count was 94 against the expected 99 ± 10 (Poisson, section 1.3). The
  analytic exceedance set from the independent box reference had exactly the same 94 members, none
  within the numerical guard of the limit, and the region peak equals the analytic peak
  (0.4974232508873655 mm) to within `B = 8.9e-13 mm`.
- The inward region has 473 members, the number of displaced samples recorded by the deviation
  validation, equal to the analytic exceedance set; the peak is 0.5 mm within `B`.
- The partial observation retained 6 018 scan points (nominal-facing area fraction 1000 / 3300);
  the estimated coverage 0.3336 lies inside the analytic range fixed beforehand (0.2727 to 0.4030)
  and close to the strip estimate of 0.34.
- The inconclusive case has exactly the added indices: isolated 20 000, undersupported 20 001 to
  20 003, two candidate components, no accepted region.
- For every case with a measurement the CSV `true`/`false` counts, the `EVALUATED` rows and the
  heatmap vertex count equal the ledger, and the analytic classification of every scan point equals
  the CSV `in_tolerance` value.

Limitations. The fixture is a noise-free box with ideal sampling and a supplied alignment; it
validates the inspection and reporting chain, not registration and not physical accuracy. The
registration-failure case is a harness-supplied failed gate; no registration algorithm was run. The
parameters are fixture parameters and not manufacturing specifications.
