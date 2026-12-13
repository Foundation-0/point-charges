#!/usr/bin/env bash
set -euo pipefail

STUDY_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$STUDY_DIR"

export CUDA_VISIBLE_DEVICES=""
export LEAN_NUM_THREADS=1

echo "[1/4] Building Pure-Init Lean 4.36.0 package (warningAsError = true)..."
if command -v flock >/dev/null 2>&1; then
  flock -w 900 /tmp/astra_lean_pool.lock env LEAN_NUM_THREADS=1 lake build
else
  lake build
fi

echo "[2/4] Auditing #print axioms manifest against axioms_manifest.txt..."
TMP_AXIOMS="$(mktemp)"
trap 'rm -f "$TMP_AXIOMS"' EXIT
if command -v flock >/dev/null 2>&1; then
  flock -w 900 /tmp/astra_lean_pool.lock env LEAN_NUM_THREADS=1 lake env lean VerifyAxioms.lean \
    | sed 's/^info: [^:]*:[0-9]*:[0-9]*: //' > "$TMP_AXIOMS"
else
  lake env lean VerifyAxioms.lean | sed 's/^info: [^:]*:[0-9]*:[0-9]*: //' > "$TMP_AXIOMS"
fi
diff -u axioms_manifest.txt "$TMP_AXIOMS"

if [ -x "${HOME}/.local/bin/leanchecker" ]; then
  echo "[3/4] Running independent kernel replay (leanchecker --fresh)..."
  if command -v flock >/dev/null 2>&1; then
    flock -w 900 /tmp/astra_lean_pool.lock env LEAN_NUM_THREADS=1 \
      lake env "${HOME}/.local/bin/leanchecker" --fresh ChargeInsertionThomsonStability
  else
    lake env "${HOME}/.local/bin/leanchecker" --fresh ChargeInsertionThomsonStability
  fi
elif command -v leanchecker >/dev/null 2>&1; then
  echo "[3/4] Running independent kernel replay (leanchecker --fresh)..."
  lake env leanchecker --fresh ChargeInsertionThomsonStability
else
  echo "[3/4] leanchecker binary not found in PATH; skipping optional external replay."
fi

echo "[4/4] Running zero-float primary & independent 22-mutant Python verifiers across 3 modes..."
for FLAGS in "-I -B" "-I -O -B" "-I -B -W error"; do
  # shellcheck disable=SC2086
  python3 $FLAGS verify_charge_insertion_thomson.py >/dev/null
  # shellcheck disable=SC2086
  python3 $FLAGS test_charge_insertion_thomson_independent.py
done

echo "ALL CHECKS PASSED."
