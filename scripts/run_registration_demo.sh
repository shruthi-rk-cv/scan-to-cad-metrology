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
#
# Exit status of registration_demo: 0 every case met its declared criteria;
# 3 at least one case failed registration or its criteria (an expected,
# recorded outcome; artifacts are still written and compared); 1 harness
# failure and 2 usage error are unexpected here. Any other status (for example
# 126, 127 or a signal) means the executable did not run to completion. The
# script exits with 0 or 3 as reported by the first run and with 1 for any
# unexpected status or if the repeat run's status differs from the first run.
# External prerequisites: bash, diff and rm (POSIX); no other tools.
set -euo pipefail

BIN="${1:-build/registration_demo}"
ROOT="${2:-results/registration_demo}"
CAD=data/fixtures/l_prism_40x25x10.stl

status=0
"$BIN" --cad "$CAD" --out-root "$ROOT" || status=$?
case "$status" in
    0|3) ;;
    *) echo "unexpected registration_demo exit status $status (expected 0 or 3)" >&2; exit 1 ;;
esac
repeat_status=0
"$BIN" --cad "$CAD" --out-root "${ROOT}_repeat" >/dev/null || repeat_status=$?
if [ "$repeat_status" -ne "$status" ]; then
    echo "repeat run exit status $repeat_status differs from the first run ($status)" >&2
    exit 1
fi
diff -r "$ROOT" "${ROOT}_repeat"
echo "reproducibility: both runs produced byte-identical artifacts"
rm -rf "${ROOT}_repeat"
exit "$status"
