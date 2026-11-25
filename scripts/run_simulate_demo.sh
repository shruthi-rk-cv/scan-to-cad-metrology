#!/usr/bin/env bash
# Reproduces the synthetic scan demonstration on the package box fixture.
# Run from the repository root after building:
#   scripts/run_simulate_demo.sh [path/to/scan-to-cad-metrology] [output root]
# The simulate command never replaces existing outputs: delete the output
# root (default results/simulate_demo, git-ignored) before running again.
# Scenarios: ideal (known explicit transform, no imperfections), defect
# (physical defect only), imperfect (defect, partial visibility, Gaussian
# noise, uniform outliers) and imperfect_repeat (same inputs, fresh directory;
# its three artifacts must be byte-identical to imperfect).
set -euo pipefail

BIN="${1:-build/scan-to-cad-metrology}"
ROOT="${2:-results/simulate_demo}"
CAD=data/fixtures/package_box_40x25x10.stl

# T_scan_to_cad: rotation of 30 deg about z composed with 10 deg about x,
# translation (12.5, -7.25, 30) mm; row-major 4x4.
T="0.8660254037844387,-0.49240387650610395,0.08682408883346515,12.5,0.49999999999999994,0.8528685319524433,-0.1503837331804353,-7.25,0.0,0.17364817766693033,0.984807753012208,30.0,0.0,0.0,0.0,1.0"

COMMON="--cad $CAD --unit mm --samples 20000 --seed 20240601 --rotation-tolerance 2.2e-14 --transform-mode explicit --transform $T"
DEFECT="--defect bump1,3,0.25,0.25,0.5,gaussian,0.5,5,1e-6,1e-9,2"
IMPERFECT="--visibility view --view-direction 0,0,-1 --grazing-tolerance 0.1 --noise-sigma-mm 0.05 --noise-seed 77 --outlier-fraction 0.02 --outlier-seed 99"
NEUTRAL="--visibility off --noise-sigma-mm 0 --outlier-fraction 0"

"$BIN" simulate $COMMON $NEUTRAL --out-dir "$ROOT/ideal"
"$BIN" simulate $COMMON $DEFECT $NEUTRAL --out-dir "$ROOT/defect"
"$BIN" simulate $COMMON $DEFECT $IMPERFECT --out-dir "$ROOT/imperfect"
"$BIN" simulate $COMMON $DEFECT $IMPERFECT --out-dir "$ROOT/imperfect_repeat"

for d in ideal defect imperfect; do
    python3 -I scripts/validate_simulation_outputs.py --out-dir "$ROOT/$d" --cad "$CAD" --cad-unit mm
done
for f in scan.ply simulation/ground_truth.csv simulation/simulation_manifest.json; do
    cmp "$ROOT/imperfect/$f" "$ROOT/imperfect_repeat/$f"
done
echo "reproducibility: imperfect and imperfect_repeat artifacts are byte-identical"
