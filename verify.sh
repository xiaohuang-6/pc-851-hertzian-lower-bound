#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

# 1. Verify literal exit 2 refusal of -O and PYTHONOPTIMIZE=1
set +e
python3 -O scripts/certificate.py --quiet >/dev/null 2>&1
RC_O=$?
PYTHONOPTIMIZE=1 python3 scripts/certificate.py --quiet >/dev/null 2>&1
RC_ENV=$?
set -e
if [ "$RC_O" -ne 2 ] || [ "$RC_ENV" -ne 2 ]; then
  echo "FAIL: expected literal exit 2 for -O ($RC_O) and PYTHONOPTIMIZE=1 ($RC_ENV)" >&2
  exit 1
fi
echo "OPT_REFUSAL OK: -O rc=$RC_O, PYTHONOPTIMIZE=1 rc=$RC_ENV"

# 2. Run pure-stdlib exact rational certificate, certified analysis, and dynamic audit
python3 -IB scripts/certificate.py
python3 -IB scripts/analyze_physics.py
python3 -IB scripts/audit_literature.py

# 3. Compile and run independent zero-warning ISO C++17 cross-check
CPP_BIN="$(mktemp /tmp/pc851_verify_cpp.XXXXXX)"
trap 'rm -f "$CPP_BIN"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra -Werror scripts/verify_cpp.cpp -o "$CPP_BIN" -lm
"$CPP_BIN"

# 4. Run 40-test adversarial tamper suite
python3 -IB scripts/tamper_tests.py

# 5. Verify manifest.json SHA-256 + PYC_COUNT=0 + LEAK_HITS=0 + Markdown math balance
python3 -IB scripts/check_manifest.py --verify

# 6. Manifest tamper self-check (copy to temp dir, flip 1 byte, assert rejection)
TMPD="$(mktemp -d /tmp/pc851_mtamp.XXXXXX)"
cp -r "$ROOT/." "$TMPD/"
printf "x" >> "$TMPD/proof.md"
set +e
python3 -IB "$TMPD/scripts/check_manifest.py" --verify >/dev/null 2>&1
RC_MT=$?
set -e
rm -rf "$TMPD"
if [ "$RC_MT" -eq 0 ]; then
  echo "FAIL: manifest tamper was NOT rejected!" >&2
  exit 1
fi
echo "MANIFEST_TAMPER OK: flipped proof.md rejected (rc=$RC_MT)"
echo "VERIFY_SH PASS"
