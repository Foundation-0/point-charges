#!/bin/sh
set -eu
export LAKE_SERIAL=1
flock /tmp/lean_build.lock lean HypAtiyahSutcliffe.lean
flock /tmp/lean_build.lock lake build
LEAN_PATH="$PWD/.lake/build/lib/lean" flock /tmp/lean_build.lock lean CheckAxioms.lean
flock /tmp/lean_build.lock lake env leanchecker --fresh HypAtiyahSutcliffe
