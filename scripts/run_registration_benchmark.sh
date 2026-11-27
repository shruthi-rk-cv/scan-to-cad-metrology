#!/usr/bin/env bash
# Runs the registration benchmark (validation tool). Run from the repository
# root after building:
#   scripts/run_registration_benchmark.sh <smoke|nominal|comparative|boundary> [output root] [path/to/registration_benchmark] [extra arguments]
# The output root (default results/benchmark/<set>, git-ignored) must not
# exist. OMP_NUM_THREADS=1 is set for this run only (single-thread Open3D,
# SPEC §14, §24 D10); production thread settings are not changed. The code
# revision recorded in the manifest and in every row is taken from git.
# Outputs: manifest.json, runs.csv, summary.csv, COMPLETE.
set -euo pipefail

SET="${1:?usage: run_registration_benchmark.sh <smoke|nominal|comparative|boundary> [output root] [binary] [extra arguments]}"
ROOT="${2:-results/benchmark/${SET}}"
BIN="${3:-build/registration_benchmark}"
shift $(( $# > 3 ? 3 : $# ))

REV="$(git rev-parse --short=12 HEAD 2>/dev/null || echo unknown)"
if [ -n "$(git status --porcelain --untracked-files=no 2>/dev/null)" ]; then REV="${REV}-dirty"; fi

OMP_NUM_THREADS=1 "$BIN" --set "$SET" --cad-dir data/fixtures --out-root "$ROOT" \
    --code-revision "$REV" --progress "$@"
