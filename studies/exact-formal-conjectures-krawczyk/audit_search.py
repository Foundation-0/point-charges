"""Treat search proposals as untrusted data. No binary floating point."""
import sys
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from atiyah import audit, fan, require
from stationary import bracket, inequalities


def dyadic(word):
    require(len(word) == 16, "wrong binary64 word length")
    bits = int(word, 16)
    exponent = (bits >> 52) & 2047
    require(0 <= bits < 1 << 64 and exponent != 2047, "invalid coordinate")
    m = bits % 2**52 + (2**52 if exponent else 0)
    return Q(-m if bits >> 63 else m) * Q(2)**(max(1, exponent) - 1075)


def verify(path):
    header, trap, *winners = path.read_text(encoding="ascii").splitlines()
    require(header.startswith("starts=") and len(winners) == 13, "incomplete search")
    require(trap == "n=3 scaled-trap score=0x1.ffffffffffffep-1 t=158563,158564",
            "wrong cancellation example")
    cases = {(n, name) for n in (3, 4, 5) for name in ("line", "cluster", "rational")}
    cases.update([(3, "triangle"), (4, "tetrahedron"), (5, "bipyramid"), (5, "pyramid")])
    for line in winners:
        size, name, start, _, _, data = line.split()
        n = int(size.removeprefix("n="))
        cases.remove((n, name))
        kind, raw = data.split("=")
        words = raw.split(",")
        if name == "rational":
            require(kind == "t" and len(words) == n-1, "bad fan")
            params = list(map(int, words))
            require(min(params) > 0 and len(set(params)) == n-1, "invalid fan parameters")
            audit(f"{name} {start} {data}", fan(params))
        else:
            require(kind == "bits" and len(words) == 3*n, "bad proposal")
            points = [tuple(map(dyadic, words[i:i+3])) for i in range(0, 3*n, 3)]
            value = inequalities(points)
            print(f"{name} n={n} {start} |D|^2 in {bracket(value, 10**20)}")


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
