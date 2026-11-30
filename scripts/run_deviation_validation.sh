#!/usr/bin/env bash
# Reproduces the deviation measurement validation on the package box fixture.
# Run from the repository root after building:
#   scripts/run_deviation_validation.sh [path/to/deviation_validation] [output root]
# The driver never replaces an existing directory: delete the output root
# (default results/deviation_validation, git-ignored) before running again.
# The run is repeated into <root>_repeat and every artifact is compared
# byte for byte (the artifacts contain no timestamps or paths).
set -euo pipefail

BIN="${1:-build/deviation_validation}"
ROOT="${2:-results/deviation_validation}"

export OMP_NUM_THREADS=1
"$BIN" "$ROOT"
"$BIN" "${ROOT}_repeat"
for f in deviations.csv heatmap.ply per_case.csv summary.txt; do
    cmp "$ROOT/$f" "${ROOT}_repeat/$f"
done
echo "repeat: all four artifacts are byte-identical"
