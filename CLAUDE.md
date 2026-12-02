# CLAUDE.md — Scan-to-CAD Metrology

Guidance for AI-assisted development in this repository.

## Purpose and authority

Scan-to-CAD Metrology performs automated 3D scan-to-CAD inspection and dimensional metrology: rigid
registration of a scan to an STL CAD reference, surface deviation computation, tolerance
evaluation, defect identification, coverage assessment and verdict reporting.

`SPEC.md` is the authoritative specification. Where this file and `SPEC.md` differ, `SPEC.md`
governs. Consult the relevant section before changing behaviour; do not restate or reinterpret it
here. Scope and exclusions are defined in SPEC §1; acceptance criteria in §22; traceability in §23;
default decisions in §24.

Do not introduce numerical thresholds, default parameter values, or accuracy, success-rate or
convergence guarantees that are not stated in `SPEC.md`. Configurable values remain configuration,
not constants in code (SPEC §8.5, §9.4).

## Environment and toolchain

- C++17, all project computations in `double` (SPEC §13).
- CMake: the existing `CMakeLists.txt` (`find_package(Open3D REQUIRED)`) is the working build and
  must be preserved (SPEC §20).
- Open3D C++ 0.19.0, prebuilt (cxx11-abi), located through `CMAKE_PREFIX_PATH`.
- Eigen3 for project-owned mathematics (system or Open3D-bundled; SPEC §24 D3).
- GoogleTest and CTest for tests, registered in `CMakeLists.txt` (GoogleTest is a build requirement).
  Adding or changing test targets is a reviewed CMake change; do not make it without explicit
  approval (SPEC §15.2, §20).
- CPU-only, WSL2 Linux. No GPU, distributed execution or GUI.
- Excluded: Docker, DVC, MLflow, Weights & Biases, S3 and similar services (SPEC §1.3).
- Optional Python 3 validation and analysis scripts (standard library only) under `scripts/`; the C++
  build never depends on them (SPEC §19).

## Coordinate and unit conventions (SPEC §2)

- Right-handed Cartesian frames; column vectors; `p' = R p + t`, `R ∈ SO(3)`, `det R = +1`.
- Homogeneous transforms `T = [R t; 0 1]` applied to `[p; 1]`.
- Millimetres in all data, configuration and outputs. Radians internally; degrees only in
  human-readable reports.
- `T_a_to_b` maps coordinates in frame `a` into frame `b`.
- `T_scan_to_cad` maps scan points into CAD coordinates: `p_cad = T_scan_to_cad · p_scan`.
  In registration the scan is the source and the CAD reference is the target.
- State units in identifiers and output field names where ambiguity is possible.

## Scientific correctness rules

- **Ground-truth separation (SPEC §10.4).** The inspection path (`registration`, `deviation`,
  `inspection`, `report`, `inspect`) must never include `sim` headers or read `simulation/` files,
  `T_scan_to_cad_true` or `T_cad_to_scan_true`. Ground truth is used only by validation code.
- **Point accounting (SPEC §11).** Every input point receives exactly one disposition. Preserve
  `input_points = excluded_non_finite + excluded_outside_roi + evaluated`. No deviation-based
  exclusion in the inspection path. Outlier diagnostics are non-authoritative.
- **Explicit registration failures (SPEC §8.5).** Any status other than `SUCCESS` is a failure,
  yields `verdict: null`, and is never reported as PASS or FAIL. Degeneracies are reported, not
  silently absorbed (SPEC §8.3, §13).
- **Signed-distance validity (SPEC §7).** `SIGNED` mode only when every eligibility check and the
  numerical sign verification pass. If validity cannot be established, use the explicitly labelled
  `UNSIGNED_FALLBACK` mode, never `SIGNED`.
- **Conservative tolerance decisions (SPEC §9, §12).** Every evaluated point is subject to
  tolerance evaluation. Follow the verdict precedence of SPEC §9.5. When in doubt, do not produce
  a PASS. Numerical test tolerances and manufacturing tolerances are separate domains with no
  shared constants.
- No NaN or Inf in any result file (SPEC §17).

## Architecture (SPEC §3, §6, §21)

- Modules: `core`, `io`, `cad`, `sim`, `registration`, `deviation`, `inspection`, `report`, `cli`,
  `adapters`, and `validation` (validation harnesses and executables; may use `sim` and ground
  truth, never linked by the inspection path). Respect the dependency rules in SPEC §3.2.
- `core` depends on no other module and performs no file I/O.
- **Thin Open3D adapter boundary:** only `adapters/` includes Open3D headers. It exposes a small set
  of functions, not a general abstraction layer. Eigen types and plain arrays cross the boundary.
- Errors use a lightweight `Status` or optional-style return (SPEC §6.1).
- Follow the repository layout in SPEC §21. Generated outputs remain git-ignored.

## Testing and numerical verification (SPEC §14, §15)

- Tests are deterministic: fixed seeds, recorded RNG engine, no `std::random_device` for reported
  results, no dependence on unordered-container iteration order.
- Use the bounds of SPEC §15.1. Fixture-specific tolerances must document the fixture, the observed
  residual and the safety factor in the test source.
- Verify invariants numerically (orthonormality, `det R = +1`, `T · T⁻¹ ≈ I`, ledger equality,
  output count consistency) rather than by inspection.
- Label tests `unit`, `integration`, `regression` or `validation` (labels in use: `unit`,
  `integration`, `validation`).

## Working rules

- Inspect the relevant code and SPEC sections before editing.
- Make minimal, focused changes that address the stated task only.
- Do not add dependencies without explicit approval (SPEC §24 D1, D8).
- Preserve the existing working build; do not modify `CMakeLists.txt` unless the change is
  explicitly requested and reviewed.
- Run the checks relevant to the change (build, affected tests) when permitted, and report results
  accurately, including failures.
- State unresolved limitations, assumptions and deviations from the specification explicitly.

## Safety

- No destructive commands, package installs, network operations, Git commits, pushes or
  configuration changes without explicit approval.
- Never stage unrelated files. Stage only files changed for the approved task.
- Keep manual approval enabled; do not modify permission settings, hooks or agent definitions
  unless explicitly asked.
- Do not expose personal credentials, tokens or identifying details in code, logs, outputs or
  commit metadata.

## AI collaboration

- A coordinating session may delegate narrowly scoped tasks to specialist agents when available.
- No automatic multi-agent fan-out; delegate only when the task warrants it.
- Review and test delegated changes before integration. The coordinator remains responsible for
  correctness and specification conformance.

## Documentation

- Professional engineering language only.
- Do not include phase numbers, weeks, milestones, stages, tutorial instructions or internal
  planning terminology in documentation, comments or commit messages.
- Reference SPEC sections rather than duplicating specification text.

## Git

- Commits are human-controlled; create them only on explicit request.
- Concise, descriptive commit messages in the imperative mood.
- No automatic co-author or attribution trailers.
- Never commit credentials, local settings or generated outputs.
