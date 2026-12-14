"""Rank 15, three blocks and a 6-letter construction of period 8000m.

Run with assertions. No numerical orbit truncation is used.
"""
from collections import Counter
from itertools import permutations
from math import gcd
from synchronized_rank import check_case, full_row
from synchronized_rank_high import odd_suffixes
from synchronized_rank_fourteen import J


P = J + "011101110010111001011101110010101111101000111101001100000101101100101011111000101010111110110111111000111011101011001101101111110111001101011011101010110010000011111010101011100010101100111011000000101101011110010010111110110010110011011000100111011011101010111101000001110011101000011111001111111001110101011111000011100011001010111110101100100011100001111111001000001111100010001111000011010110101110101110010011111000001111011100101010101011001100101001111110110011111010101011010011101010001110101010011011101011"
Q = J + "011101110010101011100110000011111111100010001010011111001010111101100010101101110011100101111011011110010010111110100100111011110001101010011111111110101100110100111111011001110011111010010000001010001000111000101111111110001010101100110100101011011101001111101111110011101110110110101111010010101101100111001101100010100110101110101110001111011011001011100011101110101110100111101110001011001110100110101011111100100101001111111100001101001111101010110011010110011111110011101110101101110110001100101010101010011011101011"
R = J + "01110111001011000100101100111111111001001001111111111110110011011010101011111111111010110010110011101001101010110011011101111111001010111000101011010010110011111011100110011100111110100111011010100010111000101110001010111001000000101000100011100010111111111001110111011101000011110001101110101011111100111011111110100111011000001111101010101100100010001011001000101010101101011101100001101010011010111010101101101101100111110001011010100011111110101010011110011011100011100101111010110111011100101100100001111001101011111001001101011010111110101101111111111011"
WORDS = (P, Q, R)
CASES = ((P, 2325, 2, 15, 80632, 1),
         (Q, 2321, 4, 15, 80803, 1),
         (R, 2357, 4, 15, 81943, 1))
STATES = (
    ((41, 7), (5, 3), (15, 10), (9, 7), (3, 2), (5, 4), (19, 2),
     (21, 20), (43, 15), (33, 8), (47, 10), (75, 51), (57, 32),
     (45, 28), (73, 68)),
    ((33, 28), (5, 3), (15, 10), (9, 7), (3, 2), (5, 4), (19, 2),
     (17, 11), (43, 15), (33, 8), (59, 51), (65, 12), (53, 31),
     (45, 28), (87, 2)),
    ((41, 7), (5, 3), (15, 10), (9, 7), (3, 2), (5, 4), (19, 2),
     (27, 22), (37, 19), (25, 4), (41, 20), (83, 46), (53, 11),
     (43, 31), (95, 26)),
)
COUNTS = (
    (1, 104, 6, 48, 579, 30, 7, 6, 4, 2, 7, 6, 8, 7, 5),
    (1, 91, 5, 40, 593, 30, 7, 7, 4, 2, 7, 6, 8, 14, 3),
    (1, 122, 8, 42, 568, 30, 7, 6, 4, 2, 7, 6, 8, 10, 0),
)
PHASES = (73, 15, 87, 47, 1, 21, 199, 423, 399, 835,
          1061, 1055, 1837, 1823, 2263)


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
    return tuple(totals[r] for r in range(1, 16))



def verify():
    assert tuple(map(len, WORDS)) == (2650, 2656, 2694)
    assert all(w.startswith(J) for w in WORDS)
    assert all(not u.startswith(v) for u in WORDS for v in WORDS if u != v)
    # J is a marker for elementary block boundaries, even across joins.
    assert all((u+v).find(J, 1) == len(u) for u in WORDS for v in WORDS)
    levels = {}
    for row in STATES:
        for r, s in enumerate(row, 1):
            assert levels.setdefault(s, r) == r
    for w in WORDS:
        for s, r in levels.items():
            row = full_row(s, w)
            totals = Counter()
            for t, n in row.items():
                totals[levels[t]] += n
            assert max(totals) == r and totals[r] == 1
            assert r == 1 or totals[r-1] >= 1
        for t, bound in (((1, 0), 5), ((11, 2), 8)):
            assert max(levels[s] for s in full_row(t, w)) == bound
        assert sum(full_row((0, 0), w[73:]).values()) == 2
    print(f"rank classes {sorted(Counter(levels.values()).items())}")
    levels[1, 0] = 5
    levels[11, 2] = 8
    for w, expected in zip(WORDS, COUNTS):
        endpoints = odd_suffixes(w)
        assert endpoints.keys() <= levels.keys()
        assert all(levels[t] < 15 for t, mask in endpoints.items() if mask & 2)
        assert odd_phase_counts(w, levels) == expected
        assert max(levels[s] for s in full_row((0, 0), w[73:])) == 1
    for r, p in enumerate(PHASES, 1):
        row = full_row((0, 0), Q[p:])
        assert max(levels[s] for s in row) == r
    assert full_row((0, 0), Q[2263:]) == {(87, 2): 2}
    assert gcd(int(Q, 2), (1 << len(Q))-1) == 1
    digits = [int("".join(perm), 2) for perm in permutations(WORDS)]
    assert len(set(digits)) == 6
    b = 1 << 8000
    assert all(gcd(a, b-1) == 1 for a in digits)
    assert gcd(b-1, *(a-digits[0] for a in digits)) == 3
    totals = tuple(map(sum, zip(*COUNTS)))
    assert sum(totals) == 2459 and totals[0] == 3 and totals[-1] == 8
    lo, hi = 0., 1.
    for _ in range(70):
        mid = (lo + hi)/2
        if sum(2.**(-mid*len(w)) for w in WORDS) > 1:
            lo = mid
        else:
            hi = mid
    print(f"counts per triplet {totals}, dimension about {hi:.12f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions to verify the certificates")
    for case in CASES:
        check_case(*case)
    verify()
