#!/bin/bash
# Reproduce every computational check of PAPER_spin.tex.
#   ./run_all.sh          reuse an existing finite-prefix certificate in outputs/prefix (replay only)
#   ./run_all.sh --fresh  regenerate the finite-prefix certificate from scratch first
# Single process at a time, single-threaded numerics. Total about 8 minutes with --fresh on one core.
set -euo pipefail
cd "$(dirname "$0")"
PYTHON="${PYTHON:-python3}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p outputs/prefix
if [ "${1:-}" = "--fresh" ]; then
  rm -f outputs/prefix/prefix_*.json outputs/prefix/prefix_*.u64le.gz outputs/prefix/prefix_*.tmp
fi
echo "== versions"; "$PYTHON" -c "import sys,flint,numpy,scipy,mpmath,sympy;print(sys.version.split()[0],'python-flint',flint.__version__,'numpy',numpy.__version__,'scipy',scipy.__version__,'mpmath',mpmath.__version__,'sympy',sympy.__version__)" | tee outputs/versions.txt

echo "== 1. finite-prefix certificate: generate (if needed) and exact integer replay"
{ time PYTHON="$PYTHON" ./run_prefix.sh ; } > outputs/prefix_run.log 2>&1
grep -v "certified through" outputs/prefix_run.log | tail -n 12
"$PYTHON" - <<'PY'
import json
a = json.load(open("outputs/prefix/prefix_result.json"))
b = json.load(open("outputs/prefix_result_archived_2026-11-27.json"))
structural = (
    "first_index", "last_index", "bracket_count",
    "pair_count", "score_denominator",
)
assert all(a[k] == b[k] for k in structural), (a, b)
assert (
    a["minimum_score_gap_numerator"]
    >= b["minimum_score_gap_numerator"]
), (a, b)
print("Regenerated prefix verifies the published range and gap bound.")
PY

echo "== 2. independent Arb ball-arithmetic replay of the prefix"
{ time "$PYTHON" -B -u scripts/check_prefix_arb.py ; } > outputs/check_prefix_arb.log 2>&1
tail -n 6 outputs/check_prefix_arb.log

echo "== 3. independent algebraic/analytic checks"
{ time "$PYTHON" -B -u scripts/check_analytic.py ; } > outputs/check_analytic.log 2>&1
grep -E "ALL|FAIL|Error" outputs/check_analytic.log || true

echo "== 4. inherited exact checkers (integer folded Gram; tail constants)"
( cd scripts && { time "$PYTHON" -B codex_spin_round3.py ; } ) > outputs/codex_spin_round3.log 2>&1
( cd scripts && { time "$PYTHON" -B codex_spin_round8.py ; } ) > outputs/codex_spin_round8.log 2>&1
tail -n 6 outputs/codex_spin_round3.log; tail -n 7 outputs/codex_spin_round8.log

echo "== 5. Lean"
if [ -x ../../.lake/bin/lake ] || [ -f ../../lakefile.lean ] || [ -f ../../lean-toolchain ]; then
  echo "A Lean project exists in the folder; run 'lake env lean lean/codex_spin_round9.lean' there." | tee outputs/lean.log
else
  echo "No Lean toolchain in the project folder; lean/codex_spin_round9.lean was not checked in this run." | tee outputs/lean.log
fi

echo "== 6. checksums"
find . -type f ! -name SHA256SUMS ! -name '.DS_Store' | LC_ALL=C sort | xargs shasum -a 256 > SHA256SUMS
echo "ALL STEPS COMPLETED"
