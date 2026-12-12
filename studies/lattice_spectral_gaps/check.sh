#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export CUDA_VISIBLE_DEVICES='' WEIGHTS=0
temp=$(mktemp -d)
trap 'rm -rf -- "$temp"' EXIT
python=${PYTHON:-python3}
for mode in normal optimised warnings; do
    flags=(-I -B)
    case "$mode" in
        optimised) flags=(-I -O -B) ;;
        warnings) flags+=(-W error) ;;
    esac
    run_python() { "$python" "${flags[@]}" "$@"; }
    run_python plane/search.py "$temp"
    for file in profiles.json summary.txt; do
        diff -u "plane/$file" "$temp/$file"
    done
    run_python open/search.py | diff -u open/witness.json -
    run_python graphs/search.py | diff -u graphs/factors.json -
    for study in plane open graphs; do
        run_python "$study/verify.py" > "$temp/$study.$mode"
        if [[ $mode == normal ]]; then
            cat "$temp/$study.$mode"
        else
            diff -u "$temp/$study.normal" "$temp/$study.$mode"
        fi
    done
    echo "$mode passed"
done
make -s -C engine PYTHON="$python" check bench
