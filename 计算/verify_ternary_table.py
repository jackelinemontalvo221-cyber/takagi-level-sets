"""Check the two printed tables of the hand proof, using forward steps only.

No packages required. Each cost is exactly a+b*sqrt(2) with a,b rational.
"""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import re

if not __debug__:
    raise RuntimeError("Enable Python assertions")

document = Path(__file__).resolve().parents[1] / "三进制末态的手算证书.md"
rows = [
    [item.strip().strip("$") for item in line[1:-1].split("|")]
    for line in document.read_text(encoding="utf-8").splitlines()
    if re.match(r"^\| \$(?:\[\d\d\]|[A-M])\$", line)
]
names = [f"[{d}{h}]" for d in range(4) for h in range(d+1)]
names += list("ABCDEFGHIJKLM")
assert [row[0] for row in rows] == names
vectors, powers = {}, {}
for d in range(10):
    for h in range(d+1):
        key = f"[{d}{h}]"
        vectors[key] = Counter({(d, h): 1})
        powers[key] = 0 if d == 0 else min(1, 5-d)


def parse(expression):
    row = Counter()
    cost = [Fraction(0), Fraction(0)]
    if expression != "0":
        for token in expression.split("+"):
            f = 2 if token.startswith("2") else 1
            key = token[1:] if f == 2 else token
            row.update({state: f*w for state, w in vectors[key].items()})
            exponent = powers[key]
            cost[exponent % 2] += f*Fraction(2)**(exponent//2)
    return row, cost


for line in rows[10:]:
    key, exponent, definition = line[:3]
    vectors[key] = parse(definition)[0]
    powers[key] = int(exponent)

for line in rows:
    key = line[0]
    weights = vectors[key]
    assert weights[0, 0]**2 <= Fraction(2)**powers[key]
    # A predecessor has slope at most one above the largest target slope.
    limit = 1+max(d for d, _ in weights)
    for z, expression in enumerate(line[-3:]):
        printed, (a, b) = parse(expression)
        actual = Counter()
        for d in range(limit+1):
            for h in range(d+1):
                for bit in range(3 if d else 2):
                    e = d+1-bit
                    j = 3*h+z-d*bit-bit*(3-bit)//2
                    if weights[e, j]:
                        factor = 2 if (d, bit) == (0, 0) else 1
                        actual[d, h] += factor*weights[e, j]
        assert actual == printed, (key, z, actual, printed)
        gap = Fraction(2)**(powers[key]+1)-a*a-2*b*b
        assert gap >= 0 and gap*gap >= 8*a*a*b*b, (key, z, a, b)

print("PASS: 10 singleton and 13 auxiliary rows, 69 forward identities and bounds.")
