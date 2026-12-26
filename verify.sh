#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TMPDIR_WORK="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_WORK"' EXIT

MODE="verify"
if [[ "${1:-}" == "--tamper" ]]; then
  MODE="tamper"
elif [[ $# -gt 0 ]]; then
  echo "Usage: bash verify.sh [--tamper]" >&2
  exit 2
fi

CXX="${CXX:-g++}"
"$CXX" -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror "$ROOT/solve_fixed.cpp" -o "$TMPDIR_WORK/solve_fixed" -lm

# Confirm archive/solve.cpp fails strict -Werror (documenting audit defect cleanly).
if "$CXX" -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror -fsyntax-only "$ROOT/archive/solve.cpp" >/dev/null 2>&1; then
  ARCH_WERROR="pass"
else
  ARCH_WERROR="fail"
fi

# Confirm guarded CLI parsing rejects invalid flags and missing values.
if "$TMPDIR_WORK/solve_fixed" --unknown-flag >/dev/null 2>&1; then
  echo "ERROR: solve_fixed accepted unknown flag" >&2
  exit 1
fi
if "$TMPDIR_WORK/solve_fixed" --out >/dev/null 2>&1; then
  echo "ERROR: solve_fixed accepted missing --out value" >&2
  exit 1
fi

"$TMPDIR_WORK/solve_fixed" --smoke --out "$TMPDIR_WORK/smoke_fixed.json" >/dev/null
"$TMPDIR_WORK/solve_fixed" --out "$TMPDIR_WORK/prod_fixed.json" >/dev/null

if [[ "$MODE" == "tamper" ]]; then
  python3 -B "$ROOT/scripts/verify_all.py" \
    --prod-fixed "$TMPDIR_WORK/prod_fixed.json" \
    --smoke-fixed "$TMPDIR_WORK/smoke_fixed.json" \
    --tamper
  exit 0
fi

echo "PC9746_BUILD_FIXED=ok"
echo "PC9746_ARCHIVE_SOLVE_WERROR=$ARCH_WERROR"
echo "PC9746_CLI_GUARDS=ok"
python3 -B "$ROOT/scripts/verify_all.py" \
  --prod-fixed "$TMPDIR_WORK/prod_fixed.json" \
  --smoke-fixed "$TMPDIR_WORK/smoke_fixed.json"
