#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT

python3 -I -B cover.py --tree > "$tmp/tree"
cmp eleven.oct "$tmp/tree"
python3 -I -B checks.py > "$tmp/probe-oracle"
python3 -I -B checks.py --tree < eleven.oct > "$tmp/oracle"
for mode in normal optimised warnings; do
    case "$mode" in
        normal) flags=(-I -B) ;;
        optimised) flags=(-I -O -B) ;;
        warnings) flags=(-I -B -W error) ;;
    esac
    python3 "${flags[@]}" cover.py > "$tmp/certificate"
    cmp certificate.json "$tmp/certificate"
    python3 "${flags[@]}" checks.py > "$tmp/checks"
    cmp "$tmp/probe-oracle" "$tmp/checks"
    python3 "${flags[@]}" checks.py --tree < eleven.oct > "$tmp/replay"
    cmp "$tmp/oracle" "$tmp/replay"
    printf '%s passed\n' "$mode"
done
sha256sum certificate.json eleven.oct "$tmp/oracle"

build=(-std=c11 -Wall -Wextra -Werror src/maxwell_n4_exclusion_cert.c)
"${CC:-cc}" "${build[@]}" -O3 -o "$tmp/fast"
"${CC:-cc}" "${build[@]}" -O1 -fsanitize=address,undefined -fno-omit-frame-pointer \
    -fno-sanitize-recover=all -o "$tmp/sanitised"
export ASAN_OPTIONS=halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1
for binary in "$tmp/fast" "$tmp/sanitised"; do
    "$binary" > "$tmp/probes"
    cmp "$tmp/probe-oracle" "$tmp/probes"
    "$binary" --tree < eleven.oct > "$tmp/replay"
    cmp "$tmp/oracle" "$tmp/replay"
    python3 -I -B -W error negative.py "$binary"
done
"$tmp/fast" --benchmark

cd lean
module=MaxwellN4GlobalExclusion
lean -o "$tmp/$module.olean" "$module.lean" > "$tmp/axioms"
cat "$tmp/axioms"
test "$(grep -c 'does not depend on any axioms' "$tmp/axioms")" -eq "$(grep -c '^theorem ' "$module.lean")"
LEAN_PATH="$tmp" leanchecker --fresh "$module"
