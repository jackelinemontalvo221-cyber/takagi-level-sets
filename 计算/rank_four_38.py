"""Four exact positive-cycle certificates linked by their unique exits.
Every cycle in this example has length 38. An independent signed graph
also checks the derivative ranks of every accessible odd-denominator phase.
"""
from collections import Counter
from fractions import Fraction

from rank_three_6325 import signed_rank


Q = 2**38 - 1
ROOT = Fraction(209850183923, 2*Q)
# Root residual numerator after the first 0, preperiod, periodic word,
# branching index (counted from the state after the first 0), next numerator.
ROWS = (
    (209850183923, "0", "10000000110010101011100010011011110111", 1, 118136118904),
    (236272237808, "010", "00110000000010000110011111101111010111", 6, 100426811104),
    (200853622208, "00110", "01100000001110100010101110110101011011", 7, 130869495256),
    (261738990512, "010100001010000001010000000000100101001001010111000101110000100000000",
     "11000010111111101111101000001000010001", None, None),
)


def verify_words():
    for v0, prefix, word, fork_index, following in ROWS:
        assert len(word) == 38 and word.count("0") == 19
        d, v = 1, v0
        loop_start = None
        forks = []
        for i, digit in enumerate(prefix + word):
            if i == len(prefix):
                loop_start = d, v
            assert 0 < v < d*Q
            e = 2*v - (d+1)*Q
            assert e != 0 and digit == ("1" if e > 0 else "0")
            if e > 0:
                if 3*e <= Q >> d:
                    p = e << (d+1)
                    assert 3*p <= 2*Q < 12*p
                    forks.append((i, p))
                d, v = d-1, e
            else:
                d, v = d+1, 2*v
        assert (d, v) == loop_start
        assert forks == ([] if following is None else [(fork_index, following)])
        print("Positive orbit:", v0, len(prefix), len(word), forks)


def main():
    verify_words()
    levels = [ROOT] + [Fraction(row[-1], Q) for row in ROWS[:-1]]
    for level, expected_states, rank in zip(levels, (484, 399, 308, 215), (4, 3, 2, 1)):
        states, signed, cycles = signed_rank(level.numerator, level.denominator)
        expected_cycles = sorted((38, int(r > 1), r) for r in range(1, rank+1) for _ in range(2))
        assert (states, signed, cycles) == (expected_states, rank, expected_cycles)
        print(f"Signed graph for {level}: {states} states, rank {rank}, cycles {cycles}")
    orbit = []
    p = ROWS[0][-1]
    while p not in orbit:
        orbit.append(p)
        p = 4*p % Q
    eligible = {p: signed_rank(p, Q)[:2] for p in orbit if 3*p <= 2*Q}
    assert len(orbit) == 19 and len(eligible) == 14
    assert Counter(r for _, r in eligible.values()) == {1: 1, 2: 5, 3: 2, 4: 6}
    divisible = {p: r for p, (_, r) in eligible.items() if p % 8 == 0}
    assert divisible == {118136118904: 3, 25106702776: 2, 100426811104: 2, 130869495256: 1}
    assert eligible[139008122395][1] == 4
    print("Orbit of length 19:", sorted((p, r) for p, (_, r) in eligible.items()))


if __name__ == "__main__":
    main()
