"""Finite checks used in Section 13. Python 3.10+, no external dependencies."""
from collections import Counter
from fractions import Fraction
from functools import cache
from math import comb
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Use a Python interpreter with assertions enabled.")


def positive_codes(n):
    """Independent enumeration of n up-steps and n down-steps."""
    from itertools import combinations
    for positions in combinations(range(2*n), n):
        up = set(positions)
        h = d = 0
        for j in range(2*n):
            b = int(j not in up)
            h = 2*h + b*(d+1)
            d += 1-2*b
            if j < 2*n-1 and d <= 0:
                break
        else:
            assert d == 0 and 0 <= h < 4**n
            yield "".join(str(h // (4**k) % 4) for k in reversed(range(n)))


V = set()
for n in range(1, 8):
    vs = list(positive_codes(n))
    assert len(vs) == len(set(vs)) == comb(2*n-2, n-1)//n
    V.update(vs)
    print(f"V{n} = {len(vs)} primitive codes")


@cache
def lists(v):
    if not v:
        return ((),)
    return tuple((v[:i],) + rest for i in range(1, min(7, len(v))+1)
                 if v[:i] in V for rest in lists(v[i:]))


assert not any(v[len(u):].strip("0") for u in V for v in V if v.startswith(u))
assert {v for v in V if len(v) <= 6 and v.startswith("120")} == {
    "120", "1200", "12000", "120000"}
assert {v for v in V if len(v) == 5 and v.startswith("0")} == {
    "02200", "03200", "03320"}
D = {v for v in V if v.startswith("0") and lists(v[1:])}
assert Counter(map(len, D)) == {5: 1, 6: 5, 7: 18}
assert {v for v in D if len(v) <= 6} == {
    "02200", "012000", "020200", "021200", "021320", "022000"}
assert {v for v in V-D if v.startswith("0") and not v.startswith("03")} == {
    "0112200", "0210200", "0232000"}
for u in ("112200", "10200", "32000"):
    assert not any(v.startswith(u) or u.startswith(v) for v in V)
pairs = [(a, b) for a in V for b in D if len(a)+len(b) <= 8]
assert all(a+"0" in V and lists(b[1:]) for a, b in pairs)
assert Counter(len(a)+len(b) for a, b in pairs) == {6: 1, 7: 6, 8: 25}
print("D sizes = 1, 5, 18. Forbidden pair counts = 1, 6, 25.")


def backwards(code):
    states = {(0, 0)}
    answer = []
    for i in range(len(code)-1, -1, -1):
        c = int(code[i])
        parity = int(code[i-1]) % 2 if i else 0
        parent = set()
        for e, h in states:
            for d, u in ((e-2, h-c), (e, h-c+e+2),
                         (e, h-c+2*e+2), (e+2, h-c+3*e+8)):
                if d >= 0 and 0 <= u <= 4*d and u % 8 == 4*parity:
                    parent.add((d, u//4))
        states = parent
        answer.append(",".join(f"{d}{k}" for d, k in sorted(states)))
    return " ".join(answer)


for v, support in (("2", "00"), ("20", "22 00"), ("120", "22 21 00"),
                   ("22200", "22 22,44 00,42 00,20 00"),
                   ("202200", "22 22,44 00,42 00,20 00,22 00")):
    assert backwards(v) == support
    print(v, support)

for v in ("202200", "2020200", "2021200", "2021320", "2022000", "2002200"):
    a, b = lists(v)
    assert a[0] != b[0]
    assert {len(a), len(b)} == {2, 3}
    assert not ({sum(map(len, a[:i])) for i in range(1, len(a))}
                & {sum(map(len, b[:i])) for i in range(1, len(b))})
    print(v, "|".join(a), "|".join(b),
          Fraction(2**len(a)+2**len(b), 2**len(v)))


def check_histogram(n, path):
    # For an ambiguous code M > 2**r_max. Test both top masses and
    # the absence of other masses above 11/128 in each stored table.
    observed = Counter()
    for line in path.read_text(encoding="utf-8").splitlines()[1:]:
        w, r, count = map(int, line.split())
        if w > 2**r and 128*w > 11*2**n:
            observed[Fraction(w, 2**n)] += count
    expected = Counter()
    if n >= 6:
        expected[Fraction(3, 16)] = n-5
    if n >= 7:
        expected[Fraction(3, 32)] = (n-6)*(n-2)
    assert observed == expected, (n, observed, expected)
    print(f"n={n:2}  3/16: {observed[Fraction(3,16)]:2}  "
          f"3/32: {observed[Fraction(3,32)]:3}")


for n in range(1, 27):
    check_histogram(n, Path(__file__).with_name("counts") / f"n{n:02d}.tsv")
print("PASS: finite lists, inverse states and 26 histogram comparisons.")
