"""Rank 14 on a pair of freely concatenable 2134-digit blocks.

All finite branches, all odd vertical phases and the arithmetic conditions
used in the orbit-count theorem are checked here. Use Python with assertions.
"""
from collections import Counter
from math import gcd
from synchronized_rank import check_case, full_row
from synchronized_rank_thirteen import I
from synchronized_rank_high import odd_suffixes


J = I + "0001111101110001111000111111100010101100100110010110011100111010011000111110111010111010011000101100100111001111101001111010011011001101100111101011011000110110110011011010101100111110100100000010100010001110001011111111101001101011011110010011010011110110110110111001111011011001101001101110101110010010111000001011001111101010101110011110101001100010101101001111011011011001111111111001110000100000101010111101100100111110111111100110101110101101111110010010001011111101101000101011"
K = I + "0001111101110001111000111111100010101100100110010110011100111010011000111110000011111010001111001111101000001111100000100110101111011110101010101010110101111110110011111000101110001010101110010000000000100110111110111111111010001110001111001111011011100010101100110101101010110010111000111011101011001011000000110101111110111000101011100011001111001111001010111101001010111111101011101110101001100010101010111010011110110011010100111101111010101101110111011111100010101010011011101011"
L = 2134
M0 = (1 << L) - 1
CASES = ((J, 1837, 4, 14, 61218, 1), (K, 1841, 4, 14, 60900, 1))
# Each row lists one terminal state per rank, in increasing rank order.
STATES = (
    ((55, 50), (5, 3), (15, 10), (9, 7), (3, 2), (5, 4), (19, 2),
     (21, 19), (39, 30), (27, 19), (59, 10), (63, 26), (51, 18), (45, 28)),
    ((41, 7), (5, 3), (15, 10), (9, 7), (3, 2), (5, 4), (19, 2),
     (21, 15), (39, 30), (33, 8), (45, 16), (67, 46), (49, 23), (45, 28)),
)
PHASES = (73, 15, 87, 47, 1, 21, 199, 423, 399, 835, 1061, 1055)
COUNTS = (
    (1, 75, 5, 37, 461, 30, 7, 6, 4, 2, 7, 6, 8, 6),
    (1, 85, 5, 38, 465, 30, 4, 6, 4, 2, 7, 6, 6, 3),
)


def odd_phase_counts(w, levels):
    # At bit j = 2i+1 launch from (0,0) and mark that source by 2**i.
    # Logical OR collects all starts that can reach each boundary state.
    current = {}
    for j, a in enumerate(w):
        if j % 2:
            current[0, 0] = current.get((0, 0), 0) | (1 << (j//2))
        nxt = {}
        for (d, k), mask in current.items():
            z = 2*k + int(a)
            choices = ((d+1, z), (d-1, z-d-1)) if d else ((1, z),)
            for h, u in choices:
                if 0 <= u <= h:
                    nxt[h, u] = nxt.get((h, u), 0) | mask
        current = nxt
    endpoints = [s for s in current if s[0] == 0 or s[1] < s[0]]
    totals = Counter()
    seen = 0
    for s in sorted(endpoints, key=lambda u: -levels[u]):
        # The largest rank among all viable finite prefixes prevails.
        fresh = current[s] & ~seen
        totals[levels[s]] += fresh.bit_count()
        seen |= fresh
    return tuple(totals[r] for r in range(1, 15))


def verify():
    words = (J, K)
    assert J != K and all(len(w) == L and w.startswith("100") for w in words)
    assert gcd(int(J, 2), M0) == 1 and gcd(int(K, 2), M0) == 3
    assert gcd(abs(int(J, 2)-int(K, 2)), M0) == 23
    # A copy of a full block never starts strictly inside another block.
    assert all((u+v).find(w, 1, 2*L-1) == -1
               for u in words for v in words for w in words)
    levels = {}
    for row in STATES:
        for r, s in enumerate(row, 1):
            assert levels.setdefault(s, r) == r
    for w in words:
        for s, r in levels.items():
            row = full_row(s, w)
            by_level = Counter()
            for t, n in row.items():
                by_level[levels[t]] += n
            assert max(by_level) == r and by_level[r] == 1
            assert r == 1 or by_level[r-1] >= 1
        # A finite initial prefix from (1,0) goes only to these levels.
        row = full_row((1, 0), w)
        assert max(levels[s] for s in row) == 5
    levels[1, 0] = 5
    for i, w in enumerate(words):
        ends = odd_suffixes(w)
        assert ends.keys() <= levels.keys()
        assert all(levels[s] < 14 for s, flags in ends.items() if flags & 2)
        counts = odd_phase_counts(w, levels)
        assert counts == COUNTS[i]
        markers = PHASES + ((1837, 1823) if i == 0 else (1841, 1827))
        for r, p in enumerate(markers, 1):
            row = full_row((0, 0), w[p:])
            assert max(levels[t] for t in row) == r
            if r == 1:
                assert sum(row.values()) == 2
            if r == 14:
                assert row[45, 28] == 2
                if i == 0:
                    assert len(row) == 1
        print(f"word {'JK'[i]}, odd phases by rank {counts}, total {sum(counts)}")
    print(f"rank classes {sorted(Counter(levels.values()).items())}, including transient (1,0)")
    print(f"dimension 1/{L} = {1/L:.12f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions to verify the certificates")
    for case in CASES:
        check_case(*case)
    verify()
