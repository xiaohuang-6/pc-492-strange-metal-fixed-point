#!/usr/bin/env bash
set -euo pipefail

# Refuse optimized Python environment unconditionally
if [[ -n "${PYTHONOPTIMIZE:-}" && "${PYTHONOPTIMIZE}" != "0" ]]; then
  echo "ERROR: PYTHONOPTIMIZE=${PYTHONOPTIMIZE} is refused." >&2
  exit 2
fi
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

echo "=== [1/5] Running Theorems 1-5 (SymPy + 80-dps Arb/mpmath) ==="
for i in 1 2 3 4 5; do
  python3 "scripts/prove_theorem_${i}.py"
done

echo "=== [2/5] Running dynamic primary-source audit ==="
python3 "scripts/audit_literature.py"

echo "=== [3/5] Compiling and running zero-dependency ISO C++17 cross-check ==="
TMPBIN="$(mktemp /tmp/pc492_crosscheck.XXXXXX)"
trap 'rm -f "$TMPBIN"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra -Werror -o "$TMPBIN" cpp/crosscheck.cpp -lm
"$TMPBIN"

echo "=== [4/5] Running adversarial tamper suite (36 checks) ==="
python3 "scripts/check_all.py"

echo "=== [5/5] Verifying SHA-256 manifest ==="
python3 "scripts/build_manifest.py" verify

echo "VERIFY_SH_PASS"
