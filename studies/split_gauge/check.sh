#!/usr/bin/env bash
# Run from any directory. No network or third-party Python modules required.
set -euo pipefail
cd "$(dirname "$0")"
export WEIGHTS=0 CUDA_VISIBLE_DEVICES=""
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
flags=(-std=c11 -Wall -Wextra -Werror)
cc "${flags[@]}" -O3 search.c -lgmp -o "$work/search"
"$work/search" > "$work/fast.txt"
cmp search.txt "$work/fast.txt"
cc "${flags[@]}" -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined \
   search.c -lgmp -o "$work/sanitised"
ASAN_OPTIONS=detect_leaks=1:quarantine_size_mb=16:halt_on_error=1 \
UBSAN_OPTIONS=halt_on_error=1 "$work/sanitised" > "$work/checked.txt"
cmp search.txt "$work/checked.txt"

for mode in normal optimised warnings; do
    case "$mode" in
        normal) python=(python3 -I -B) ;;
        optimised) python=(python3 -I -O -B) ;;
        warnings) python=(python3 -I -B -W error) ;;
    esac
    echo "Checking with ${python[*]}"
    "${python[@]}" energy.py > "$work/energy.tsv"
    cmp energy.tsv "$work/energy.tsv"
    for study in spectrum kernels corrected spin; do
        "${python[@]}" "$study.py" > "$work/$study.$mode"
        if [[ $mode == normal ]]; then
            cat "$work/$study.$mode"
        else
            cmp "$work/$study.normal" "$work/$study.$mode"
        fi
    done
    "${python[@]}" test_certificates.py
done
