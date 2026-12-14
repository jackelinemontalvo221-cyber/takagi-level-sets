"""Exact arithmetic checks for same-denominator Takagi rank spectra.

Use Python with assertions. The last calculation counts only the orbits
coming from the two rank-14 blocks J and K, not all residues modulo q.
"""
from collections import Counter
from math import gcd
from synchronized_rank_high import TWELVE
from synchronized_rank_thirteen import BLOCKS, E
from synchronized_rank_fourteen import J, K
from synchronized_rank_fifteen import P, Q, R


def unit_seeds():
    for r, words, u, v in (
        (12, TWELVE, TWELVE[1], TWELVE[5]),
        (13, BLOCKS, E, BLOCKS[-1]),
        (15, (P, Q, R), Q, P),
    ):
        assert u in words and v in words
        assert gcd(*(len(w) for w in words)) == 2
        assert u+v != v+u
        n = len(u+v)
        assert gcd(int(u+v, 2), (1 << n)-1) == 1
        print(f"rank {r}, two seed words of length {n}")
    assert len(J) == len(K) and J != K
    assert gcd(int(J, 2), (1 << len(J))-1) == 1
    print(f"rank 14, two seed words of length {len(J)}")


def necklaces_17():
    m = 17
    L = len(J)
    q = (1 << (m*L))-1
    a = (int(J, 2), int(K, 2))
    mask = (1 << m)-1
    total = 0
    n_by_k = Counter()
    # The constant strings have reduced denominator dividing 2**L - 1.
    for t in range(1, mask):
        rot = t
        for _ in range(m-1):
            rot = ((rot << 1) & mask) | (rot >> (m-1))
            if rot < t:
                break
        else:
            total += 1
            value = 0
            for i in reversed(range(m)):
                value = (value << L) | a[(t >> i) & 1]
            if gcd(value, q) == 1:
                n_by_k[t.bit_count()] += 1
    assert total == ((1 << 17)-2)//17 == 7710
    assert sum(n_by_k.values()) == 5139
    print(f"rank 14, denominator 2**{m*L}-1, {total} necklaces, "
          f"{sum(n_by_k.values())} full-denominator orbits, "
          f"counts by number of K blocks {dict(sorted(n_by_k.items()))}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions to verify the certificates")
    unit_seeds()
    necklaces_17()
