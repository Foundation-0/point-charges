#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS
run() {
  python3 "$@" verify_maxwell_five_charge_18.py | cmp - MAXWELL_FIVE_CHARGE_18_CERT.json
}
run -I -B
run -I -O -B
run -I -B -W error
echo 'Three isolated replays match the certificate.'
