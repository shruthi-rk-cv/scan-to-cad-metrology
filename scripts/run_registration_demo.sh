#!/usr/bin/env bash
# Reproduces the registration demonstration on the asymmetric L-prism fixture.
# Run from the repository root after building:
#   scripts/run_registration_demo.sh [path/to/registration_demo] [output root]
# Output root (default results/registration_demo, git-ignored) must not exist;
# the executable never replaces existing outputs. The script runs the
# demonstration twice (second run into <root>_repeat) and checks that every
# artifact is byte-identical (same build, SPEC §14). No plotting is done here.
# Per case: cad_reference.ply, scan_initial_in_cad.ply and (on success)
# scan_final_in_cad.ply are in the CAD frame; scan_original.ply is in the scan
# frame; convergence.csv; registration_summary.json (written last).
set -euo pipefail

BIN="${1:-build/registration_demo}"
ROOT="${2:-results/registration_demo}"
CAD=data/fixtures/l_prism_40x25x10.stl

status=0
"$BIN" --cad "$CAD" --out-root "$ROOT" || status=$?
"$BIN" --cad "$CAD" --out-root "${ROOT}_repeat" >/dev/null || true
diff -r "$ROOT" "${ROOT}_repeat"
echo "reproducibility: both runs produced byte-identical artifacts"
rm -rf "${ROOT}_repeat"
exit "$status"
