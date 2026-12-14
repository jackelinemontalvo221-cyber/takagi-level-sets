"""Rank 13 and simultaneous rank spectra on odd-denominator 4-orbits.

No search is run. Execute with assertions enabled. Integer counts are
verified using two implementations on the elementary cylinders.
"""
from collections import Counter
from fractions import Fraction
from synchronized_rank import check_case, full_row
from synchronized_rank_high import TWELVE, profile, odd_suffixes
from irrational_rank_blocks import symbolic_row


E = TWELVE[1] + "00110011110000101100100110111010101011001011001011110011111011101000101011111110101111101110011110011000111110011001111101100110010110111000001111100011101100000010110100000111011011111011110100100011110001110111001010111110111100100100101100011110111101001111101111011000100000001110110110001111101011011110010000101000110011101110101101111000110100110111111100001010101110101010100101011010101100111110"
F = TWELVE[1] + "011110101111011000101000110100001111100100011110001001011110001110111111111011100011111111001000001101011110101111001000011000101011101110001010101011100100000000001001101111101111111110001000111100001101110110111010001010110111011111001001101110111010001010111010100111001111011011001000101010101101110110111101101010110010101011101011001111101100111101111001101010101110101011011010111100110011110111101011"
G = TWELVE[1] + "00110011110000101100100110111010101011001011001011110011111011101000101011111110101111101110011110011000111110010010000010101010111010011010001111101001000000000010011011111011111111101011011001101110010110010000111111111011011100110101010110111000101010111001001011001101100010110010100011111011011111011000001101001001101110101111111100101011110011011101111111101011001011111011110110101101101000111110"
H = TWELVE[1] + "011110101111011000101000110100001111100100011110001001011110001110111111111011100011111011111001001100111011101011101011111110110110101111011000101011100100000000001001101111101111111110001010111000100111111100111011101011110111010000001010000110111010101101000000010101110010101100001111111011011111000111110010101010111010111110010100111010000011100110111101101110100110100001111000100111111111011011"
I = TWELVE[6] + "1001111010100100111000100110101111101001100011001011110111110100111111100110001011001110110010110010011110101100110011110010001011001101100010101111011100111100001111100010011011111001101010001011011000111101100010101011100100101110100100001010110111110110111001110000111001110111000110001111111010011101001110101011011000111111101100101110001011100010110010101010101101110100110001100010011001101100111110"
# Each macro-word ends at the same upper states, with four possible sinks.
BLOCKS = (E, F+E, G+F+E+E, H+H+G+E+F+F+E)
CASES13 = (
    (E, 1389, 2, 13, 53594, 3),
    (F, 1387, 4, 13, 52867, 2),
    (H, 1387, 4, 13, 54179, 2),
    (I, 1401, 2, 13, 64611, 1),
)
TOP13 = ((5, 3), (15, 10), (9, 7), (3, 2), (3, 1), (19, 2),
         (17, 10), (37, 10), (25, 19), (55, 17), (61, 47), (59, 18))
SINK13 = ((101, 2), (107, 38), (125, 6), (139, 54))
PHASES = (73, 15, 87, 47, 1, 21, 199, 423, 399, 835, 1053, 1047, 1387)


def join_rows(state, parts, cache):
    current = Counter({state: 1})
    for word in parts:
        step = Counter()
        for s, n in current.items():
            if (s, word) not in cache:
                cache[s, word] = full_row(s, word)
            for t, m in cache[s, word].items():
                step[t] += n*m
        current = step
    return current


def check13():
    ranks = {s: 1 for s in SINK13}
    ranks.update({s: i for i, s in enumerate(TOP13, 2)})
    assert len(ranks) == 16
    words = BLOCKS
    assert all(w.startswith("100") and len(w) % 2 == 0 for w in (E, F, G, H))
    assert all(not u.startswith(v) for i, u in enumerate(words)
               for j, v in enumerate(words) if i != j)
    pieces = ((E,), (F, E), (G, F, E, E), (H, H, G, E, F, F, E))
    cache = {}
    extra = set()
    for word in words:
        for s, mark in odd_suffixes(word).items():
            if mark & 2:
                assert s in ranks and ranks[s] < 13
            if s not in ranks:
                extra.add(s)
    assert extra == {(1, 0), (5, 2), (37, 22)}
    for w, parts in zip(words, pieces):
        assert w == "".join(parts)
        for state in ranks.keys() | extra:
            row = join_rows(state, parts, cache)
            assert row == symbolic_row(state, w) and row.keys() <= ranks.keys()
            if state not in ranks:
                continue
            r = ranks[state]
            totals = Counter()
            for t, n in row.items():
                totals[ranks[t]] += n
            assert max(totals) == r and totals[r] == 1
            if r > 1:
                assert totals[r-1] > 0
    lo, hi = 0., 1.
    for _ in range(70):
        m = (lo + hi)/2
        if sum(2.**(-len(w)*m) for w in words) > 1:
            lo = m
        else:
            hi = m
    print(f"rank 13, lengths {tuple(map(len, words))}, dimension about {hi:.12f}")
    return ranks


def orbit_certificate(word, ranks, r):
    # For any infinite admissible continuation after 'word', each of these
    # odd phases has rank given by its index (counting from one).
    n = len(word)
    heights = []
    for j, pos in enumerate(PHASES[:r], 1):
        assert pos % 2 == 1
        row = full_row((0, 0), word[pos:])
        assert row and max(ranks[s] for s in row) == j
        heights.append(Fraction(int(word[pos:]+word[:pos], 2), (1 << n)-1))
    q = heights[0].denominator
    assert q % 2 == 1 and all(h.denominator == q for h in heights)
    assert len(set(heights)) == r
    for h, pos in zip(heights, PHASES[:r]):
        step = ((pos-PHASES[0]) % n)//2
        assert heights[0].numerator*pow(4, step, q) % q == h.numerator
    print(f"{r} ranks on one odd orbit, vertical word length {n}, q = {q}")


def main():
    if not __debug__:
        raise RuntimeError("enable assertions to verify the certificates")
    for case in CASES13:
        check_case(*case)
    ranks13 = check13()
    ranks12 = {s: j for w in TWELVE for j, s in enumerate(profile(w, 12, 990), 1)}
    orbit_certificate(TWELVE[1], ranks12, 12)
    orbit_certificate(E, ranks13, 13)


if __name__ == "__main__":
    main()
