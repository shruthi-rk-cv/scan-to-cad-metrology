#!/usr/bin/env bash
# Registration-induced metrology experiments (docs/registration_metrology_validation.md). Run from the
# repository root after building:
#   scripts/run_registration_metrology_experiments.sh [binary] [output root] [pilot|full]
# pilot: seed 1 of every path, executed twice (<root>_pilot and <root>_pilot_repeat); the deterministic
#        outputs are compared byte for byte. Timing files are not compared.
# full:  experiments A, B, C and D (one process per size) into <root>/{alignment,absorption,auto,
#        runtime_N<size>}, each under /usr/bin/time -v (peak resident set size), then the analysis.
# The driver never replaces an existing directory (default root results/metrology, git-ignored).
set -euo pipefail

BIN="${1:-build/registration_metrology_experiments}"
ROOT="${2:-results/metrology}"
MODE="${3:-full}"

export OMP_NUM_THREADS=1
if [ "$MODE" = "pilot" ]; then
    /usr/bin/time -v -o "${ROOT}_pilot.time" "$BIN" pilot "${ROOT}_pilot"
    /usr/bin/time -v -o "${ROOT}_pilot_repeat.time" "$BIN" pilot "${ROOT}_pilot_repeat"
    for f in alignment_runs.csv absorption_runs.csv auto_runs.csv runtime_results.csv experiment_config.json; do
        cmp "${ROOT}_pilot/$f" "${ROOT}_pilot_repeat/$f"
    done
    echo "pilot repeat: deterministic outputs are byte-identical"
else
    mkdir -p "$ROOT"
    for e in alignment absorption auto; do
        /usr/bin/time -v -o "$ROOT/$e.time" "$BIN" "$e" "$ROOT/$e"
    done
    for n in 5000 20000 80000 320000; do
        /usr/bin/time -v -o "$ROOT/runtime_N$n.time" "$BIN" runtime "$ROOT/runtime_N$n" --size "$n"
    done
    python3 -I scripts/analyze_registration_metrology_results.py "$ROOT"
fi
