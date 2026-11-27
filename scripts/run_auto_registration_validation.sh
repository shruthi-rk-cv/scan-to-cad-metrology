#!/usr/bin/env bash
# Reproduces the integrated global-to-local registration validation on the
# asymmetric L-prism fixture. Run from the repository root after building:
#   scripts/run_auto_registration_validation.sh [path/to/auto_registration_validation] [output root]
# The output root (default results/auto_registration, git-ignored) must not
# exist. OMP_NUM_THREADS=1 is set for this run only (single-thread Open3D,
# SPEC §14, §24 D10); production thread settings are not changed.
# Outputs: summary.txt, per_run.csv, cad_reference.ply, scan_original.ply and
# seed_<n>/config_<A|B>/<method>/{scan_coarse_aligned,scan_final_aligned}.ply
# (CAD frame, except scan_original.ply which is in the scan frame).
set -euo pipefail

BIN="${1:-build/auto_registration_validation}"
ROOT="${2:-results/auto_registration}"
CAD=data/fixtures/l_prism_40x25x10.stl

OMP_NUM_THREADS=1 "$BIN" --cad "$CAD" --out-root "$ROOT"
