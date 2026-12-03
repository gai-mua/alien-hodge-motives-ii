#!/usr/bin/env bash
# Build the formal companion, print the axioms of every theorem, and replay the environment in the kernel.
# Usage: bash run_verify.sh   (from this directory); logs in ../out/verify/.
set -u
cd "$(dirname "$0")"
LAKE="$HOME/.elan/bin/lake.exe"
OUT=../out/verify
mkdir -p "$OUT"
export LEAN_NUM_THREADS=5
echo "start $(date -Iseconds)" > "$OUT/status.log"
nice -n 15 "$LAKE" build AlienHodgeMotivesII > "$OUT/build.log" 2>&1
echo "build exit $? $(date -Iseconds)" >> "$OUT/status.log"
nice -n 15 "$LAKE" env lean PrintAxioms.lean > "$OUT/axioms.log" 2>&1
echo "axioms exit $? $(date -Iseconds)" >> "$OUT/status.log"
nice -n 15 "$LAKE" env leanchecker --fresh AlienHodgeMotivesII > "$OUT/replay.log" 2>&1
echo "replay exit $? $(date -Iseconds)" >> "$OUT/status.log"
