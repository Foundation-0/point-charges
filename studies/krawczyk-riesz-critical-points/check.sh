#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

python3 -I -B test_study.py
python3 -I -O -B test_study.py
python3 -I -B -W error test_study.py

flags=(-std=c11 -Wall -Wextra -Werror)
"${CC:-cc}" "${flags[@]}" -O3 explore.c -lm -o "$work/fast"
"${CC:-cc}" "${flags[@]}" -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer \
    explore.c -lm -o "$work/sanitized"
export ASAN_OPTIONS=detect_leaks=1:halt_on_error=1
export UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1

for build in fast sanitized; do
    exe="$work/$build"
    if [[ ${1:-} == --full ]]; then
        python3 -I -B propose.py "$exe" > "$exe.boxes"
        python3 -I -B catalog.py "$exe.boxes" > "$exe.tsv"
        diff -u catalog.tsv "$exe.tsv"
    else
        # Exercise the live pipeline independently of the frozen certificates.
        for args in '3 16 1' '3 20 0' '4 12 2' '6 12 2'; do
            read -r d n s <<< "$args"
            python3 -I -B propose.py "$exe" "$d" "$n" "$s" 64 > "$exe.boxes"
            python3 -I -B catalog.py "$exe.boxes" > "$exe.tsv"
        done
    fi
    if "$exe" 3 21 1 1 2>/dev/null; then
        echo "accepted oversized input" >&2
        exit 1
    else
        [[ $? == 2 ]]
    fi
done
