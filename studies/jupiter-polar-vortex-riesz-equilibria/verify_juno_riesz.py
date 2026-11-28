#!/usr/bin/env python3
"""
Zone-B hardened CLI verifier for NASA Juno JIRAM PJ4 Circumpolar Vortex
Spherical Riesz/Fekete Equilibria Analysis (Foundation-0/point-charges).
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys
from typing import Sequence

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

from juno_riesz_oracle import (  # noqa: E402
    DEFAULT_FIXTURE_PATH,
    JunoRieszError,
    build_certificate,
    canonical_json_bytes,
    parse_strict_exact_json,
    require_exact_str,
    require_ok,
    require_safe_path,
    safe_read_bytes,
    safe_write_bytes,
    validate_certificate_payload,
)

DEFAULT_CERT_PATH = _HERE / "juno_polar_vortex_riesz_certificate.json"


def verify_certificate_file(
    cert_path: Path,
    *,
    full_replay: bool = True,
    fixture_path: Path = DEFAULT_FIXTURE_PATH,
) -> dict[str, object]:
    raw = safe_read_bytes(cert_path, "certificate_file")
    require_ok(b"\r" not in raw, "CR_FORBIDDEN", "CRLF/CR line endings forbidden")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise JunoRieszError("INVALID_UTF8", "certificate is not valid UTF-8") from exc
    obj = parse_strict_exact_json(text)
    expected_raw = canonical_json_bytes(obj) + b"\n"
    require_ok(raw == expected_raw, "NON_CANONICAL_CERT_BYTES", "certificate bytes must be canonical JSON + LF")
    res = validate_certificate_payload(obj, full_replay=full_replay, fixture_path=fixture_path)
    res["file_sha256"] = hashlib.sha256(raw).hexdigest()
    return res


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Juno PJ4 Polar Vortex Spherical Riesz Verifier CLI")
    mode = parser.add_mutually_exclusive_group(required=False)
    mode.add_argument("--standalone", action="store_true", help="Recompute and emit canonical certificate JSON")
    mode.add_argument("--write", nargs="?", const=str(DEFAULT_CERT_PATH), metavar="OUT_PATH", help="Write canonical certificate JSON")
    mode.add_argument("--check", metavar="CERT_PATH", help="Verify canonical certificate JSON")
    parser.add_argument("--json", action="store_true", help="Emit canonical JSON output")
    parser.add_argument("--no-replay", action="store_true", help="With --check, verify schema and digests without replay")

    try:
        if argv is not None:
            require_ok(type(argv) in (list, tuple), "INVALID_CLI_ARGS", "argv must be list or tuple")
            raw_argv: list[str] | None = [require_exact_str(x, "argv", min_len=0) for x in argv]
        else:
            raw_argv = None
        args = parser.parse_args(raw_argv)
        require_ok(
            not (args.no_replay and (args.standalone or args.write is not None)),
            "INVALID_CLI_ARGS",
            "--no-replay is valid only with --check",
        )

        if args.standalone:
            cert = build_certificate()
            sys.stdout.write(canonical_json_bytes(cert).decode("ascii") + "\n")
            return 0

        if args.write is not None:
            out_path = require_safe_path(Path(args.write), "write_path")
            cert = build_certificate()
            raw = canonical_json_bytes(cert) + b"\n"
            safe_write_bytes(out_path, raw, "write_path")
            summary = {
                "written": True,
                "file_sha256": hashlib.sha256(raw).hexdigest(),
                "payload_sha256": cert["payload_sha256"],
                "certificate_sha256": cert["certificate_sha256"],
            }
            print(json.dumps(summary, sort_keys=True, separators=(",", ":")))
            return 0

        target = args.check if args.check is not None else str(DEFAULT_CERT_PATH)
        res = verify_certificate_file(Path(target), full_replay=not args.no_replay)
        print(json.dumps(res, sort_keys=True, separators=(",", ":")))
        return 0
    except JunoRieszError as exc:
        print(json.dumps({"valid": False, "error_code": exc.code, "error": exc.message}, sort_keys=True), file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
