#!/usr/bin/env bash
# End-to-end check of the production `inspect` command on the existing
# semiconductor demonstration inputs (cases A, C, E). Run from the repository root:
#   scripts/run_inspect_reproducibility.sh [binary] [work dir]
# Each case is run twice into separate output directories (same base names)
# with OMP_NUM_THREADS=1. Expected: A exit 0, C exit 3, E exit 5. Verifies the
# artifact checker, input hashes (sha256sum vs manifest.json and result.json),
# the ledger identity, the failure-case artifact set, and that every artifact of
# the two runs is byte-identical. The work directory (default under $TMPDIR) must
# not exist. Ground truth is never read.
#
# External prerequisites (beyond the built binary and the demonstration inputs):
#   bash 4 or later (associative arrays, process substitution), GNU coreutils
#   (sha256sum, and GNU date for the fractional-second format %N), bc, cmp, sed,
#   and python3 (standard library only). Non-GNU date (for example BSD or
#   BusyBox) does not support %N and is not supported by this script.
set -euo pipefail

BIN="${1:-build/scan-to-cad-metrology}"
WORK="${2:-${TMPDIR:-/tmp}/inspect_repro}"
IN=results/package_demo_candidate
CFG=data/configs/package_demo_candidate.json
export OMP_NUM_THREADS=1
[ -e "$WORK" ] && { echo "work directory exists: $WORK" >&2; exit 2; }
mkdir -p "$WORK"

declare -A CASES=( [A_defect_free]=0 [C_deep_dent]=3 [E_partial_coverage]=5 )
status=0
for c in A_defect_free C_deep_dent E_partial_coverage; do
    want=${CASES[$c]}
    for rep in rep1 rep2; do
        out="$WORK/$rep/$c/out"
        mkdir -p "$out"
        start=$(date +%s.%N)
        set +e
        "$BIN" inspect --cad "$IN/$c/input/package_plcc_like_20x14x4.stl" \
            --scan "$IN/$c/input/scan_original.ply" --config "$CFG" --out-dir "$out" \
            > "$WORK/$rep/$c/stdout.txt" 2> "$WORK/$rep/$c/stderr.txt"
        code=$?
        set -e
        end=$(date +%s.%N)
        printf '%s %s exit=%s expected=%s seconds=%.2f\n' "$c" "$rep" "$code" "$want" "$(echo "$end - $start" | bc)"
        [ "$code" -eq "$want" ] || { echo "FAIL: unexpected exit code" >&2; status=1; }
        python3 -I scripts/check_inspection_artifacts.py "$out" || status=1
        python3 -I - "$out" "$IN/$c/input" <<'PY' || status=1
import hashlib, json, os, sys
out, inp = sys.argv[1], sys.argv[2]
man = json.load(open(os.path.join(out, "manifest.json")))
res = json.load(open(os.path.join(out, "result.json")))
files = {"cad": "package_plcc_like_20x14x4.stl", "scan": "scan_original.ply"}
bad = 0
for k, name in files.items():
    data = open(os.path.join(inp, name), "rb").read()
    h = hashlib.sha256(data).hexdigest()
    for src, rec in (("manifest", man["inputs"][k]), ("result", res["input"][k])):
        if rec["sha256"] != h or rec["size_bytes"] != len(data) or rec["file_name"] != name:
            print("hash mismatch", k, src); bad = 1
if res["input"]["config"]["sha256"] != man["inputs"]["config"]["sha256"]:
    print("config hash mismatch"); bad = 1
names = sorted(os.listdir(out))
if res["registration"]["succeeded"]:
    pa = res["point_accounting"]["input_population"]
    ledger = pa["excluded_non_finite"] + pa["excluded_outside_roi"] + pa["evaluated"]
    if ledger != pa["input_points"]: print("ledger identity"); bad = 1
else:
    if names != ["manifest.json", "report.html", "result.json"] and \
       sorted(n for n in names if not n.endswith(".html")) != ["manifest.json", "result.json"]:
        print("unexpected failure artifact set", names); bad = 1
sys.exit(bad)
PY
    done
    # repeatability: identical, non-empty file set and bytes
    for rep in rep1 rep2; do
        [ -n "$(ls -A "$WORK/$rep/$c/out")" ] || { echo "FAIL: $c $rep produced no artifacts" >&2; status=1; }
        (cd "$WORK/$rep/$c/out" && sha256sum -- *) > "$WORK/$rep/$c/sha256.txt" 2>/dev/null || true
    done
    if [ -s "$WORK/rep1/$c/sha256.txt" ] && cmp -s "$WORK/rep1/$c/sha256.txt" "$WORK/rep2/$c/sha256.txt"; then
        echo "$c: $(wc -l < "$WORK/rep1/$c/sha256.txt") artifacts byte-identical across repeats"
    else
        echo "FAIL: $c artifacts differ between repeats" >&2; status=1
    fi
    # stdout echoes the output directory, the only intended difference between repeats
    cmp -s <(sed "s#$WORK/rep1/#R/#g" "$WORK/rep1/$c/stdout.txt") <(sed "s#$WORK/rep2/#R/#g" "$WORK/rep2/$c/stdout.txt") \
        || { echo "FAIL: $c stdout differs beyond the output path" >&2; status=1; }
done
exit $status
