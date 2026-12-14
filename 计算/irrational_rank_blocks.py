"""Uniform horizontal transition counts for vertical Takagi word families.
Both algorithms count the same horizontal cylinders using integer arithmetic.
The endpoint test works simultaneously for every following ordinate with
binary prefix 100, as proved in the accompanying research note.
"""
from collections import Counter
from rational_level_graph import children


DATA = (
    ("rank 3", ((2,1), (6,5), (4,1), (8,5)),
     (("100000000101110111111110011101", ((1,4,2,0), (0,1,0,0), (0,2,0,1), (0,0,1,0))),
      ("1001101001111110011101", ((1,0,0,0), (0,1,0,0), (0,0,1,0), (0,0,0,1))))),
    ("rank 4", ((2,1), (16,15), (6,1), (6,5)),
     (("1000011011100000010111011000011110011110010110110110000100010001010001000111", ((1,8,4,2), (0,1,0,0), (0,2,1,0), (0,4,2,1))),
      ("10000111011111100111000111100111", ((1,0,0,2), (0,1,0,0), (0,0,1,0), (0,0,0,1))))),
)

SIX_STATES = ((3,1), (5,3), (15,10), (9,7), (3,2), (27,13))
SIX_MATRIX = (
    (1,16,8,4,2,0), (0,1,0,0,0,2), (0,2,1,0,0,0),
    (0,4,2,1,0,0), (0,8,4,2,1,0), (0,0,0,0,0,1),
)
SIX_WORDS = (
    "1001000000111000010011001010010111111010011100000010000010001101001111000011110011110000110111000000101110110001100111110011111111001110100101011010101100111110",
    "1001000000111011100110010011001010010111111010011100000010000010001101001111000011110011110000110111000000101110110001100111110011111111001110100101011010101100111110",
)


def symbolic_row(start, word):
    current = Counter({start: 1})
    for digit in word:
        nxt = Counter()
        for (d, k), count in current.items():
            z = 2*k + int(digit)
            # At zero slope the two signed horizontal choices are mirror
            # images. Keep both horizontal prefixes after normalization.
            choices = ((d+1, z), (d-1, z-d-1)) if d else ((1, z), (1, z))
            for h, t in choices:
                if 0 <= t <= h:
                    nxt[h, t] += count
        current = nxt
    return Counter({(d,k): m for (d,k),m in current.items() if d == 0 or k < d})


def signed_row(start, word):
    d, k = start
    den = 16 << len(word)
    # Test a representative interior endpoint 9/16. At the block boundary,
    # viability is constant throughout (1/2,5/8), as the note proves.
    value = k*den + 16*int(word, 2) + 9
    current = Counter({(d, value): 1})
    for _ in word:
        nxt = Counter()
        for state, count in current.items():
            for _, target in children(state, den):
                nxt[target] += count
        current = nxt
    result = Counter()
    for (d, v), count in current.items():
        if d < 0:
            v -= d*den
            d = -d
        whole, rest = divmod(v, den)
        assert rest*16 == 9*den
        result[d, whole] += count
    return result


def verify(label, states, pairs):
    words = [w for w, _ in pairs]
    assert all(w.startswith("100") for w in words)
    assert all(not u.startswith(v) for i, u in enumerate(words)
               for j, v in enumerate(words) if i != j)
    for word, expected in pairs:
        observed = []
        for state in states:
            row = symbolic_row(state, word)
            assert row == signed_row(state, word)
            assert row.keys() <= set(states)
            observed.append(tuple(row[t] for t in states))
        assert tuple(observed) == expected
        print(f"{label}, length {len(word)}, transition matrix {observed}")


def verify_interval_extension(words):
    # All six primary states have odd slope. A return to zero can occur
    # only an odd number of vertical digits after a common block boundary.
    ranks = dict(zip(SIX_STATES, (6, 2, 3, 4, 5, 1)))
    ranks.update({(5, 2): 6, (1, 0): 5})
    observed, repeated_exit_ranks = set(), set()
    for word in words:
        assert symbolic_row((5, 2), word) == {(3, 1): 1}
        assert symbolic_row((1, 0), word) == {(5, 3): 8, (15, 10): 4,
                                               (9, 7): 2, (3, 2): 1}
        for pos in range(1, len(word), 2):
            row = symbolic_row((0, 0), word[pos:])
            assert row == signed_row((0, 0), word[pos:])
            assert row.keys() <= ranks.keys()
            observed.update(row.keys())
            if any((previous + word[:pos]).endswith("000") for previous in words):
                repeated_exit_ranks.update(ranks[state] for state in row)
    assert observed == ranks.keys() and repeated_exit_ranks == {1, 2, 3, 4, 5}
    print("All odd zero phases enter eight verified states; after 000 the maximum rank is 5.")


def main():
    for label, states, pairs in DATA:
        verify(label, states, pairs)
    # Coordinates are zero-based in the original 160-bit word. Applying
    # the edits from right to left preserves the original coordinates.
    edits = ((11, 4, "1101110011"), (74, 0, "1111010011"), (146, 2, "1001010101"))
    variants = []
    for mask in range(8):
        word = SIX_WORDS[0]
        for j in reversed(range(len(edits))):
            pos, removed, inserted = edits[j]
            if mask & (1 << j):
                word = word[:pos] + inserted + word[pos+removed:]
        variants.append(word)
    assert SIX_WORDS[1] == variants[1]
    assert sorted(map(len, variants)) == [160, 166, 168, 170, 174, 176, 178, 184]
    verify("ranks 1 through 6", SIX_STATES, [(w, SIX_MATRIX) for w in variants])
    verify_interval_extension([variants[i] for i in (0, 1, 4, 5)])


if __name__ == "__main__":
    main()
