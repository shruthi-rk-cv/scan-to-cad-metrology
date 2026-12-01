#!/usr/bin/env bash
# Scan-quality experiments (docs/scan_quality_validation.md). Run from the repository root
# after building:
#   scripts/run_scan_quality_experiments.sh [binary] [output root] [pilot|full]
# pilot: the ten representative runs, executed twice (<root>_pilot and <root>_pilot_repeat); the
#        deterministic outputs are compared byte for byte. timing.csv is not compared.
# full:  the complete matrix (66 cells x 5 seeds = 330 runs) into <root>, then the analysis.
# The driver never replaces an existing directory (default root results/scan_quality, git-ignored).
set -euo pipefail

BIN="${1:-build/scan_quality_experiments}"
ROOT="${2:-results/scan_quality}"
MODE="${3:-full}"

export OMP_NUM_THREADS=1
if [ "$MODE" = "pilot" ]; then
    "$BIN" "${ROOT}_pilot" --pilot
    "$BIN" "${ROOT}_pilot_repeat" --pilot
    for f in runs.csv discrepancies.csv experiment_config.json; do
        cmp "${ROOT}_pilot/$f" "${ROOT}_pilot_repeat/$f"
    done
    echo "pilot repeat: runs.csv, discrepancies.csv and experiment_config.json are byte-identical"
else
    "$BIN" "$ROOT"
    python3 -I scripts/analyze_scan_quality_results.py "$ROOT"
fi
