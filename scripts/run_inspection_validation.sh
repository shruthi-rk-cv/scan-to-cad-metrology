#!/usr/bin/env bash
# Reproduces the controlled inspection validation (supplied identity alignment)
# on the package box fixture. Run from the repository root after building:
#   scripts/run_inspection_validation.sh [path/to/inspection_validation] [output root]
# The driver never replaces an existing directory: delete the output root
# (default results/inspection_validation, git-ignored) before running again.
# The run is repeated into <root>_repeat; every artifact is compared byte for
# byte (the artifacts contain no timestamps or paths) and every published set is
# checked with the stdlib cross-artifact checker.
set -euo pipefail

BIN="${1:-build/inspection_validation}"
ROOT="${2:-results/inspection_validation}"

export OMP_NUM_THREADS=1
"$BIN" "$ROOT"
"$BIN" "${ROOT}_repeat"
diff -r "$ROOT" "${ROOT}_repeat"
echo "repeat: all artifacts are byte-identical"
for d in "$ROOT"/*/; do
    python3 -I scripts/check_inspection_artifacts.py "$d"
done
