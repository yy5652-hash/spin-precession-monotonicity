#!/bin/bash
# Regenerate and replay the exact finite-prefix certificate (half-integer branch, 0 <= n <= 10000).
# Shards run sequentially (one process). Outputs go to outputs/prefix/.
set -euo pipefail
cd "$(dirname "$0")"
PYTHON="${PYTHON:-python3}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export SPIN_PREFIX_DIR="$PWD/outputs/prefix"
mkdir -p "$SPIN_PREFIX_DIR"
for shard in "0 3333" "3334 6666" "6667 10000"; do
  "$PYTHON" -B -u scripts/codex_spin_prefix_certificate.py --run $shard | tail -n 3
done
"$PYTHON" -B -u scripts/codex_spin_prefix_certificate.py --replay
"$PYTHON" -B -u scripts/codex_spin_prefix_certificate.py --summarize --write-result
