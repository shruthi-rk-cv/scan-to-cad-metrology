# Architecture

This document describes the implemented architecture of Scan-to-CAD Metrology and the execution
order of the operational `inspect` command. `SPEC.md` is authoritative (module rules §3.2,
ground-truth separation §10.4, registration §8, deviation §7 and §9, inspection §9.5, §11 and §12,
artifacts §18); this document describes the repository as built and does not restate the
specification. Link dependencies are taken from `CMakeLists.txt`; the execution order is taken from
`src/cli/inspect_command.cpp`, `src/cli/inspection_workflow.cpp` and the components they call.

The two Mermaid diagrams below were checked against `CMakeLists.txt` and the sources by text
comparison (link edges and call order). They have not been rendered and visually inspected in the
repository tooling, and a renderer may lay them out differently from the intended reading.

## 1. System architecture

Two relationship types are drawn and must not be confused:

- **Solid arrow (`A --> B`)**: `A` links against `B` (`target_link_libraries` in `CMakeLists.txt`).
  Only direct links are drawn. Every module links `core`, and `inspection` and `report` reach the
  adapters transitively; those edges are omitted.
- **Dashed arrow (`A -.-> B`)**: runtime data passed from `A` to `B`, labelled with the data.

```mermaid
flowchart LR
  subgraph EXT["External files"]
    CADF["CAD reference<br/>STL"]
    SCANF["Scan point cloud<br/>PLY or PCD"]
    CFGF["Inspection configuration<br/>JSON"]
    ART[("Inspection artifacts<br/>result.json, deviations.csv, heatmap.ply,<br/>report.html, manifest.json")]
  end

  MAIN["scan-to-cad-metrology<br/>src/main.cpp command dispatch"]
  REFX["Reference-surface export<br/>legacy form without subcommand"]

  subgraph OP["Operational inspection path: no sim, validation or ground-truth dependency"]
    INSPECT["inspect command<br/>arguments, configuration loader,<br/>provenance, manifest input"]
    WF["Inspection workflow<br/>cli/inspection_workflow"]
    REG["registration<br/>preprocessing, FPFH, RANSAC, ICP refinement,<br/>final assessment, Kabsch/SVD"]
    DEV["deviation<br/>unsigned and signed distance, statistics"]
    INS["inspection<br/>ROI, tolerance, defects, coverage, verdict"]
    REP["report<br/>JSON, CSV, PLY heatmap, HTML,<br/>manifest, artifact publication"]
    IO["io<br/>STL loader, scan reader, file hashing, atomic writes"]
    CADM["cad<br/>mesh validation, surface sampling, pseudonormals"]
    AD["adapters<br/>the only code that includes Open3D headers"]
    CORE["core<br/>Status, PointCloud, RigidTransform, units"]
  end

  O3D[("Open3D 0.19.0")]
  EIG[("Eigen<br/>Open3D-bundled headers")]

  subgraph SYN["Synthetic data and scientific validation: may use ground truth"]
    SIMCLI["simulate command"]
    SIM["sim<br/>scan simulator, defect injection"]
    GT[("simulation/<br/>ground_truth.csv<br/>simulation_manifest.json")]
    VAL["validation harnesses and executables<br/>demonstration, benchmark and validation drivers"]
  end

  MAIN --> INSPECT
  MAIN --> SIMCLI
  MAIN --> REFX
  INSPECT --> WF
  INSPECT --> REP
  INSPECT --> IO
  WF --> REG
  WF --> DEV
  WF --> INS
  WF --> REP
  WF --> IO
  WF --> CADM
  REP --> INS
  REP --> DEV
  REP --> IO
  INS --> DEV
  INS --> CADM
  DEV --> CADM
  DEV --> AD
  IO --> CADM
  IO --> AD
  CADM --> AD
  REG --> AD
  REFX --> IO
  REFX --> CADM
  AD --> O3D
  CORE --> EIG

  SIMCLI --> SIM
  SIMCLI --> IO
  SIM --> CADM
  VAL --> SIM
  VAL --> WF
  VAL --> REG
  VAL --> DEV
  VAL --> REP

  CADF -.->|"STL bytes"| IO
  SCANF -.->|"point cloud file"| IO
  CFGF -.->|"parameters"| INSPECT
  IO -.->|"CAD mesh, scan cloud in mm"| WF
  INSPECT -.->|"settings, registration parameters"| WF
  WF -.->|"scan cloud and sampled CAD cloud"| REG
  REG -.->|"T_scan_to_cad, registration status"| WF
  WF -.->|"scan, T_scan_to_cad, CAD mesh"| DEV
  DEV -.->|"per-point deviation records"| INS
  INS -.->|"ledger, defects, coverage, verdict"| REP
  REP -.->|"serialized artifacts"| ART

  SIMCLI -.->|"synthetic scan file"| SCANF
  SIMCLI -.->|"ground-truth records"| GT
  GT -.->|"read for evaluation only"| VAL
  VAL -.->|"scan, CAD and configuration only"| WF
```

### Architectural decisions

- **Layering.** `core` has no project dependency and performs no file I/O. `cad`, `io`, `deviation`,
  `registration`, `inspection` and `report` build on it. `inspection` and `report` link the
  adapters only transitively (through `deviation`, `cad` and `io`); `inspection` uses the
  nearest-neighbour adapter for defect grouping and coverage. The `inspection_workflow` library composes
  registration, deviation, inspection and report without containing an algorithm of its own, and is
  independent of argument parsing. `inspect_command` supplies parsing, configuration, provenance and
  the manifest on top of it (SPEC §3.1, §6.9).
- **Open3D boundary.** Every Open3D include is inside `adapters/` (file readers, mesh topology and
  distance query, nearest-neighbour index, FPFH features, RANSAC, Open3D ICP). The adapter library
  links Open3D privately, so Open3D include paths do not propagate to consumers; Eigen types and
  standard containers cross the boundary (SPEC §3.2, §6.10).
- **Eigen.** Project-owned mathematics (rigid transforms, Kabsch/SVD, the Eigen ICP variants,
  deviation and tolerance arithmetic) uses Eigen, taken from the Open3D installation so that one
  header tree is used (SPEC §24 D3). The `core` target links it.
- **Ground-truth isolation.** No library of the operational path links `sim`, a validation target or
  any ground-truth reader. Only the validation harnesses link `sim`, own the simulator and read
  `ground_truth.csv` and `simulation_manifest.json`; they call the operational workflow with the
  scan, CAD reference and configuration only. `structure_tests`
  (`tests/structure/test_module_separation.cpp`) checks the include rules over the production
  sources and the link sets of `scan_to_cad_inspection_workflow` and `scan_to_cad_inspect_cli`
  (SPEC §10.4).
- **Scope of the isolation.** The separation is at library and source level. The single executable
  `scan-to-cad-metrology` links the `inspect` and `simulate` command libraries together. The
  `inspect` code path itself never reads `simulation/` files; a synthetic scan reaches it only as an
  ordinary scan file whose origin is declared by `scan_source` in the configuration (SPEC §4.3).
- **Operational versus validation.** The operational application is the `inspect` command and the
  libraries it links. Synthetic generation (`simulate`, `sim`) and the evaluation executables
  (`registration_demo`, `registration_benchmark`, `deviation_validation`, `inspection_validation`,
  `scan_quality_experiments`, `registration_metrology_experiments`, `package_demo`,
  `package_policy_evaluation`, and the earlier `auto_registration_validation`, a superseded demonstration described in
  `docs/registration_evaluation.md` section 11) are separate targets. The package demonstration additionally keeps its operational step
  (`package_demo_inspection.cpp`, no simulator header) apart from its scenario harness
  (`package_demo_scenarios.cpp`, which owns the simulator and the truth).

## 2. End-to-end `inspect` workflow

The order below is the execution order of `run_inspect_command` and `run_inspection_workflow`.
Configuration, CAD and scan loading, the unit check and CAD sampling run in the command, before the
workflow call; the registration and measurement chain runs in the workflow.

```mermaid
flowchart TD
  A["Inputs<br/>--cad STL, --scan PLY or PCD,<br/>--config JSON, --out-dir"] --> B["Parse arguments<br/>output directory exists, no artifact name exists"]

  subgraph PREP["Input validation and unit normalization"]
    direction TB
    C["Hash and load configuration<br/>strict schema and range validation"] --> D["Hash and load CAD STL<br/>declared unit converted to mm"]
    D --> E["CAD mesh validation, distance index, pseudonormals<br/>select SIGNED or UNSIGNED_FALLBACK<br/>reject asymmetric band in fallback mode"]
    E --> F["Hash and load scan<br/>structural pre-check, declared unit converted to mm"]
    F --> G["Unit plausibility check<br/>warning, or abort when configured"]
    G --> H["Sample CAD surface<br/>configured count and seed"]
  end

  B --> C
  B -->|"invalid arguments or output target"| X2["Exit 2<br/>input or configuration error, nothing published"]
  PREP -->|"any load, validation or configuration error"| X2

  subgraph REGS["Automatic registration"]
    direction TB
    I["Registration copy of the scan<br/>finite points only, derive coordinate scale"] --> J["Preprocess scan and CAD cloud<br/>voxel downsample, normals, FPFH"]
    J --> K["RANSAC global registration<br/>from FPFH correspondences"]
    K --> L["ICP refinement<br/>configured method"]
    L --> M["Final assessment<br/>fitness floor, RMSE bound,<br/>agreement with the ICP evaluation"]
  end

  H --> I
  REGS --> N{"Registration outcome<br/>and SPEC 8.5 classification"}
  N -->|"configuration error"| X2
  N -->|"internal error"| X6["Exit 6<br/>internal error, nothing published"]
  N -->|"SUCCESS: T_scan_to_cad accepted"| O
  N -->|"any other status or unmapped failure"| FM["Failure model<br/>verdict null, no deviation,<br/>no CSV, no heatmap"]

  subgraph MEAS["Measurement and inspection"]
    direction TB
    O["Apply T_scan_to_cad to every input scan point"] --> P["Unsigned point-to-mesh deviation"]
    P --> Q["Signed deviation in SIGNED mode<br/>otherwise unsigned values labelled UNSIGNED_FALLBACK"]
    Q --> R["Per-point tolerance classification"]
    R --> S["ROI filtering and point ledger<br/>non-finite and outside-ROI dispositions"]
    S --> T["Defect region grouping"]
    T --> U["Coverage assessment"]
    U --> V["Verdict by precedence<br/>INSUFFICIENT COVERAGE, FAIL, INCONCLUSIVE, PASS"]
  end

  V --> W["Assemble report model<br/>optional non-authoritative outlier diagnostics"]
  W --> Y
  FM --> Y

  subgraph PUB["Report and manifest publication"]
    direction TB
    Y["Re-hash CAD, scan and configuration<br/>reject if any changed"] --> Z["Serialize manifest<br/>hashes, seeds, versions, command line"]
    Z --> PA{"Measurement results available?"}
    PA -->|"yes"| ARTF["Publish deviations.csv, heatmap.ply,<br/>report.html, manifest.json, result.json"]
    PA -->|"no, registration failure"| ARTR["Publish report.html, manifest.json, result.json"]
  end

  Y -->|"input changed"| X2
  PUB -->|"write failure"| X6
  ARTF --> EX["Exit 0 PASS, 3 FAIL,<br/>4 INSUFFICIENT COVERAGE, 7 INCONCLUSIVE"]
  ARTR --> X5["Exit 5<br/>registration failure, no verdict"]
```

### Architectural decisions

- **Validation precedes computation.** The command rejects an unusable output target, an invalid
  configuration, an ineligible CAD reference or scan, and (when configured) a suspected unit
  mismatch before any registration runs. Inputs are hashed when loaded and again before publication;
  a change in between is an input error and nothing is published. Units are converted to millimetres
  at load time (SPEC §2, §4).
- **Deviation mode is decided from the CAD reference alone.** Topology checks and the numerical sign
  verification run when the CAD is loaded (SPEC §7). Registration and the scan do not influence the
  mode; if `SIGNED` cannot be established the run continues in the explicitly labelled
  `UNSIGNED_FALLBACK` mode, and an asymmetric tolerance band is then rejected as a configuration
  error (SPEC §9.2).
- **Registration is one composed chain with an explicit acceptance gate.** Preprocessing (voxel
  downsampling, normals, FPFH) of both clouds, RANSAC, the configured ICP method and a final
  assessment run in this order. Non-finite scan points are removed from the registration copy only;
  the original scan is the input of every later step, so the point ledger accounts for every input
  point (SPEC §11). Registration parameters are explicit input; the workflow holds no default
  (SPEC §8.5).
- **Failure is explicit and never a verdict.** A registration status other than `SUCCESS`, or an
  unmapped registration failure, produces the failure model: `verdict` is `null`, no deviation is
  computed, and `deviations.csv` and `heatmap.ply` are not produced. The reduced artifact set
  (`report.html`, `manifest.json`, `result.json`) is still published. A rejected registration
  parameter or an internal error is not a registration failure: no failure report is published and
  the exit code is 2 or 6 (SPEC §8.5, §17).
- **Inspection is conservative and ordered.** Classification covers every measured point; defects,
  coverage and the verdict follow in that order, with the precedence of SPEC §9.5. The heatmap is
  omitted when it would contain no vertex; the CSV is still written.
- **Publication is atomic and never overwrites.** Content is serialized and validated before the
  first write; existing targets are refused; a failed write removes the files this run already wrote
  and exits with code 6, which is not a verdict.
- **Ground truth is absent from this workflow.** No step reads `simulation/` files,
  `T_scan_to_cad_true` or `T_cad_to_scan_true`. A synthetic scan is processed exactly like a real
  one (SPEC §10.4).

## 3. Sources of this description

`CMakeLists.txt` (link relationships), `src/main.cpp`, `src/cli/inspect_command.cpp`,
`src/cli/inspection_workflow.cpp`, `include/cli/inspection_workflow.hpp`,
`include/cli/simulate_command.hpp`, `src/registration/auto_registration.cpp`,
`src/registration/preprocessing.cpp`, `src/registration/ransac_global.cpp`,
`include/adapters/point_cloud_features.hpp`, `include/deviation/signed_deviation.hpp`,
`src/inspection/inspection_verdict.cpp`, `src/report/inspection_report.cpp`,
`src/report/inspection_publish.cpp`, `src/validation/package_demo_inspection.cpp`,
`src/validation/package_demo_scenarios.cpp`, `tests/structure/test_module_separation.cpp` and
`docs/inspection_command.md`. Specification sections are cited inline and are authoritative.
