#!/bin/sh
# Run from any directory. All binaries and transcripts are temporary.
set -eu
cd "$(dirname "$0")"
export CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1
export ASAN_OPTIONS=halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
trap 'exit 1' HUP INT TERM

case "${1-}" in
    '') full=no ;;
    --full) full=yes ;;
    *) echo 'usage: sh check.sh [--full]' >&2; exit 2 ;;
esac

build() {
    name=$1
    shift
    gcc -std=c11 -Wall -Wextra -Werror -pedantic -ffp-contract=off "$@" \
        "$engine.c" -lm -o "$work/$name"
}

check_engine() {
    engine=$1
    replay=$2
    small=$3
    large=$4
    build fast -O3
    build san -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all \
        -fno-omit-frame-pointer -no-pie
    "$work/fast" "$small" > "$work/$engine"
    "$work/san" "$small" > "$work/san.out"
    cmp "$work/$engine" "$work/san.out"
    "$work/fast" "$large" > "$work/$engine.large"
    if [ "$full" = yes ]; then
        "$work/san" "$large" > "$work/san.out"
        cmp "$work/$engine.large" "$work/san.out"
        python3 -I -B "$replay" "$large" > "$work/large.py.out"
        cmp "$work/$engine.large" "$work/large.py.out"
    fi
}

check_engine as_search as_replay.py 1000 500000
check_engine bmv bmv_replay.py 2400 240000

verify() {
    python3 "$@" as_replay.py 1000 > "$work/as.py.out"
    cmp "$work/as_search" "$work/as.py.out"
    python3 "$@" bmv_replay.py 2400 > "$work/bmv.py.out"
    cmp "$work/bmv" "$work/bmv.py.out"
    (cd "$work" && sha256sum as_search bmv as_search.large bmv.large)
    python3 "$@" controls.py
    python3 "$@" atiyah.py
    python3 "$@" stationary.py
    for suffix in '' .large; do
        python3 "$@" audit_search.py "$work/as_search$suffix"
        python3 "$@" bmv.py "$work/bmv$suffix"
    done
    python3 "$@" maxwell.py --fixtures
}

verify -I -B > "$work/plain"
verify -I -O -B > "$work/optimised"
verify -I -B -W error > "$work/warnings"
cmp "$work/plain" "$work/optimised"
cmp "$work/plain" "$work/warnings"
diff -u results.txt "$work/plain"
cat "$work/plain"
echo 'C11, ASan/UBSan and three isolated Python replays agree'
