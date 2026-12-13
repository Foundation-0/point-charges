"""Reject malformed whole trees and moved saddle-node charts."""
from pathlib import Path
import runpy
import subprocess
import sys


def malformed(tree):
    yield tree[:-2] + b"\n"  # missing final sibling
    yield tree[:-1]
    yield tree + b"\n"
    yield b"0"*22 + b"\n"
    yield b"8\n"
    yield b"7\n"
    yield b"1\n"
    yield tree[:5] + b"\0" + tree[6:]
    for i, tag in enumerate(tree):
        if tag == ord("8"):
            for invalid in (b"7", b"1"):
                yield tree[:i] + invalid + tree[i+1:]


def main(verifier):
    here = Path(__file__).resolve().parent
    tree = (here/"eleven.oct").read_bytes()
    proofs = list(malformed(tree))
    if len(proofs) != 30 or len(set(proofs)) != len(proofs):
        raise ValueError("wrong mutant inventory")
    for bad in proofs:
        proc = subprocess.run([verifier, "--tree"], input=bad, capture_output=True, check=False)
        # A crash or a sanitiser finding is never a successful rejection.
        if proc.returncode != 1 or proc.stderr != b"certificate mismatch\n" or proc.stdout:
            raise ValueError(f"incorrect tree rejection {proc.returncode}, {proc.stderr!r}")
    folds = runpy.run_path(str(here/"folds.py"))
    rejected = 0
    for axis, seed in folds["SEEDS"]:
        for i in range(4):
            moved = list(seed)
            moved[i] += 10**10  # offset by 10^-10
            try:
                folds["certify"](axis, moved)
            except ValueError:
                rejected += 1
            else:
                raise ValueError("accepted a displaced chart")
    if rejected != 16:
        raise ValueError("wrong chart inventory")
    print(f"Rejected {len(proofs)} malformed trees and {rejected} displaced charts")


if __name__ == "__main__":
    main(sys.argv[1])
