"""Exact witnesses beyond rank six for Takagi level sets.

Run from this directory with Python 3.10+ and assertions enabled.
All branches are checked twice, including the full signed graph for
each rational example. Search heuristics are not part of the proof.
"""
from collections import Counter
from irrational_rank_blocks import SIX_WORDS, signed_row, symbolic_row
from periodic_height_rank import PeriodicHeight
from rank_three_6325 import signed_rank


U = SIX_WORDS[0]
P = "01111001101001110011110110101100111110"
P2 = "10100111001110011011001111011100111110"
Q = "00111011000000101101000001110110111110"
R = "110001010110111101001111101111111110"
X = "10011110100000101100111110001000101011"
Y = "100100000000001001101111101111111110"
Z = "01110111011000101011011111111110"
Z2 = "101001110111011000101011011111111110"
V = U + P + Q + R
A = U + P2 + Q + R + X + Y + Z
B = U + P2 + Q + R + X + Y + Z2
UPPER = ((15, 2), (19, 2), (3, 1), (3, 2), (9, 7), (15, 10), (5, 3))
LOWER_FOUR = UPPER[3:]
CASES = (
    # word, rotation, upper slope, rank, signed states, final period multiplier
    (V, 205, 2, 7, 4124, 1),
    (A, 313, 4, 8, 7953, 2),
    (B, 313, 4, 8, 7749, 1),
)


def positive_step(state, word):
    d, k = state
    for a in word:
        assert d > k >= 0
        z = 2*k + int(a)
        d, k = (d+1, z) if z <= d else (d-1, z-d-1)
    return d, k


def check_case(word, p, d, rank, order, mult):
    rotation = word[p:] + word[:p]
    v = PeriodicHeight(rotation)
    assert positive_step((d, (d+1-int(word[p]))//2), rotation) == (
        d, (d+1-int(word[p]))//2)
    height, r, zeros = v.verify(d)
    assert r == rank and set(zeros.values()) == set(range(1, r))
    order2, r2, cycles = signed_rank(height.numerator, height.denominator,
                                    band=512, budget=100_000)
    assert order == order2 and r2 == r
    assert Counter(cycles) == Counter({
        (len(word) * (mult if j == 1 else 1), int(j > 1), j): 2
        for j in range(1, r+1)
    })
    print(f"rank {r}, n={len(word)}, y={height}, graph={order}, "
          f"zeros={zeros}, cycles={cycles}")
    return height


def full_row(state, word):
    row = symbolic_row(state, word)
    assert row == signed_row(state, word)
    return row


def family(words, upper, expected_sinks, check_odd=True):
    assert all(w.startswith("100") and len(w) % 2 == 0 for w in words)
    assert all(not u.startswith(v) for i, u in enumerate(words)
               for j, v in enumerate(words) if i != j)
    main = set(upper)
    sinks = set()
    for w in words:
        for j, s in enumerate(upper):
            row = full_row(s, w)
            assert row[s] == 1 and not row.keys() & set(upper[:j])
            extra = row.keys() - main
            if j+1 < len(upper):
                assert upper[j+1] in row
            else:
                assert extra
            sinks.update(extra)
    todo = list(sinks)
    while todo:
        state = todo.pop()
        for w in words:
            row = full_row(state, w)
            assert sum(row.values()) == 1 and not row.keys() & main
            target = next(iter(row))
            if target not in sinks:
                sinks.add(target)
                todo.append(target)
            assert len(sinks) <= expected_sinks
    assert len(sinks) == expected_sinks
    if check_odd:
        # Every zero slope at an odd phase is strictly below top rank.
        other = {(1, 0)}
        allowed = (main - {upper[0]}) | sinks
        for w in words:
            for s in other:
                assert full_row(s, w).keys() <= allowed
            for p in range(1, len(w), 2):
                assert full_row((0, 0), w[p:]).keys() <= allowed | other
    lo, hi = 0., 1.
    for _ in range(70):
        m = (lo + hi)/2
        if sum(2.**(-m*len(w)) for w in words) > 1:
            lo = m
        else:
            hi = m
    print(f"rank {len(upper)+1}, lengths {[len(w) for w in words]}, "
          f"sinks {len(sinks)}, dimension about {hi:.12f}")


def main():
    assert __debug__ and (len(V), len(A), len(B)) == (272, 378, 382)
    for w in (U, P, P2, Q, R, X, Y, Z, Z2):
        assert all(positive_step(s, w) == s for s in LOWER_FOUR)
    for case in CASES:
        check_case(*case)
    family((A+B, A+A+B), UPPER, 17)


if __name__ == "__main__":
    main()
