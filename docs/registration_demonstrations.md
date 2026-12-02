# Registration demonstration and automatic-registration validation executables

Two earlier validation executables are retained. They predate the registration benchmark
(`docs/registration_evaluation.md`), are not part of the inspection path and make no operating-envelope
claim. Both are validation code: they may use `sim` and ground truth (SPEC §10.4); the registration
components they call receive only the two clouds, an initial transform where applicable and the explicit
configuration.

## `registration_demo`

Controlled local-registration demonstration of the custom Eigen point-to-point ICP on the asymmetric
L-prism fixture (`data/fixtures/`). The initial pose is constructed from the recorded true transform and a
declared perturbation, so the experiments are not blind-initialization tests. Cases cover exact point
pairing, exact pairing with several perturbations and an independent target sample. Per case it writes the
CAD and scan clouds as PLY, `convergence.csv` and `registration_summary.json` (the completion marker).
The frame, scale and output-safety conventions are documented in `include/validation/registration_demo.hpp`.

```
scripts/run_registration_demo.sh [build/registration_demo] [results/registration_demo]
```

The script runs the demonstration twice (second run into `<root>_repeat`) and compares every artifact
byte for byte. The output root must not exist. Unit coverage: `tests/validation/test_registration_demo.cpp`
(target `validation_tests`).

## `auto_registration_validation`

Integrated global-to-local registration (FPFH, RANSAC, then Eigen, Open3D point-to-point or Open3D
point-to-plane ICP) on one L-prism sample pair, RANSAC seeds 101 to 110, two coarse-RMSE configurations.
The declared configuration and the acceptance criteria are written at the head of
`src/validation/auto_registration_validation.cpp` and are not adjusted after observation. The result is a
set of observations on one fixture, not a robustness benchmark and not a success-rate claim (SPEC §8.6,
§16.1, §22.13). It writes `summary.txt`, `per_run.csv` and PLY clouds per seed, configuration and method.

```
scripts/run_auto_registration_validation.sh [build/auto_registration_validation] [results/auto_registration]
```

The output root must not exist and `OMP_NUM_THREADS=1` is set for the run only. This executable has no
dedicated test target; its shared configuration helpers (`validation_helpers`) are exercised by the
registration benchmark and package tests.

Both executables are superseded for evaluation purposes by `registration_benchmark`; they are kept as
reproducible records of the earlier observations.
