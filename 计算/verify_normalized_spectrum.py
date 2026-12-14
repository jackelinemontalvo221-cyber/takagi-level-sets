"""An exact six-state certificate for the derived-set rank of normalized counts.

Run with Python 3. The recurrence is checked on full Counters, including all
nonnegative endpoint bins. A cut is permitted only before a known high bit.
"""
from collections import Counter

STATES = ((0, 0), (6, 2), (10, 4), (10, 6), (18, 12), (24, 16))
END = "10011001010101011110011111110111111111111111111"


def advance(weights, word):
    for bit in word:
        result = Counter()
        for (d, k), count in weights.items():
            z = 2*k + int(bit)
            if d == 0:
                if 0 <= z <= 1:
                    result[1, z] += 2*count
                continue
            if 0 <= z <= d+1:
                result[d+1, z] += count
            if 0 <= z-d-1 <= d-1:
                result[d-1, z-d-1] += count
        weights = result
    return weights


def clip(weights):
    return Counter({(d, k): c for (d, k), c in weights.items() if k < d or d == 0})


def scaled(row, n):
    return Counter({key: value*n for key, value in row.items()})


def check_relation(seq):
    # A further pair of base-4 twos is a fixed linear operator.
    assert seq[2] + scaled(seq[0], 4) == scaled(seq[1], 5)


def expected(state, n, length):
    if state == (0, 0):
        return Counter({
            (0, 0): (2**(n+1)+4)*2**length,
            (6, 2): 8*2**n,
            (10, 6): 8*2**n,
            (18, 12): 4,
            (24, 16): 4*2**n,
        })
    if state in ((6, 2), (10, 4), (10, 6)):
        return Counter({(10, 4): 1})
    return Counter({state: 1})


def verify():
    assert len(END) == 47 and END.startswith("1001")
    for state in STATES:
        start = Counter({state: 1})
        terminal = clip(advance(start, END))
        assert terminal == {(1, 0): 4 if state == (0, 0) else 1}
        before = [advance(start, "1000"+"10"*n) for n in (6, 8, 10)]
        check_relation(before)
        for n, row in zip((6, 8), before[:2]):
            after = [advance(row, "0"*10 + "10"*length) for length in (16, 18, 20)]
            check_relation(after)
            for length, full in zip((16, 18, 20), after):
                assert clip(full) == expected(state, n, length)
        print("Verified", state, "including all even n >= 6 and lengths >= 16.")


if __name__ == "__main__":
    verify()
