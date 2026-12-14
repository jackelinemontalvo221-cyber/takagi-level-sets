"""Enumerate full binary words to certify all even shifts of the two-block family."""
from collections import Counter
from functools import lru_cache

DIGITS = (13307, 16187)
DENOMINATOR = 524286
LOW, HIGH = DIGITS
STATES = (
    (0, 0), (0, 1), (2, 3), (4, 3), (4, 7), (6, 7), (6, 11),
    (8, 11), (10, 3), (10, 15), (12, 11), (12, 15), (14, 7), (14, 23),
)
EXPECTED = (
    ((2, 2), (2, 2)), ((4, 4, 4, 4, 6, 6, 6, 6), (5, 5, 5, 5, 6, 6, 6, 6)),
    ((2, 6, 6), (2, 6, 6)), ((8,), (3,)), ((2,), (2,)), ((3,), (11,)),
    ((6,), (6,)), ((3,), (6,)), ((11,), (10,)), ((3,), (11,)),
    ((5,), (7,)), ((9,), (13,)), ((9,), (13,)), ((12,), (8,)),
)
PARTIAL = (
    ((4, 4), (6, 6), (2, 2, 2, 2), (2, 2), (), (), (), (2, 2)),
    ((5, 5), (6, 6), (), (), (2, 2, 2, 2), (2, 2), (), (2, 2)),
)


@lru_cache(maxsize=None)
def binary_data(length):
    """Return (A(W), excess zeros) for all words in increasing binary order."""
    data = [(0, 0)]
    for _ in range(length):
        expanded = []
        for dyadic_value, excess in data:
            expanded.append((2 * dyadic_value, excess + 1))
            expanded.append((2 * dyadic_value + excess + 1, excess - 1))
        data = expanded
    return data


def reachable(length, excess, offset):
    """The starting height is (offset/2 + w)/2**length, w in [a,b]."""
    hits = []
    for integer, (dyadic_value, difference) in enumerate(binary_data(length)):
        slope = excess + difference
        twice_height = offset - 2 * (dyadic_value + excess * integer)
        if slope < 0:
            twice_height -= 2 * slope
            slope = -slope
        # Intersect [twice_height/2+a, twice_height/2+b] with the exact
        # range [0, slope+2/(3*2**slope)] of F_slope.
        if twice_height * DENOMINATOR + 2 * HIGH < 0:
            continue
        low = (twice_height - 2 * slope) * DENOMINATOR + 2 * LOW
        if low * (3 << slope) > 4 * DENOMINATOR:
            continue
        hits.append(STATES.index((slope, twice_height)))
    return tuple(sorted(hits))


def verify():
    for i, (slope, twice_height) in enumerate(STATES):
        for letter, digit in enumerate(DIGITS):
            result = reachable(18, slope, (twice_height << 18) + digit)
            assert result == EXPECTED[i][letter], (i, letter, result)
        if slope:
            assert 0 < twice_height * DENOMINATOR + 2 * LOW
            assert twice_height * DENOMINATOR + 2 * HIGH < 2 * slope * DENOMINATOR
        else:
            assert (twice_height * DENOMINATOR + 2 * HIGH) * 3 < 4 * DENOMINATOR
        print(i, (slope, twice_height), [dict(Counter(row)) for row in EXPECTED[i]])

    for letter, digit in enumerate(DIGITS):
        for phase in range(1, 9):
            length = 18 - 2 * phase
            result = reachable(length, 0, digit % (1 << (length + 1)))
            assert result == PARTIAL[letter][phase - 1], (letter, phase, result)
    print("All 14 full-word rows and all 16 partial-word entries agree.")


if __name__ == "__main__":
    verify()
