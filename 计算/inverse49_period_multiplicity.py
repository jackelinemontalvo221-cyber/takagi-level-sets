"""Exact vertical-word certificates for any prescribed even derived-set count.

The program keeps every integer-part endpoint until the end of each word.
All tests are integer computations.  No slope cut-off is used.
"""

from collections import Counter


O = (0, 0)
A = (2, 1)
B = (6, 5)
X = [(4, 1), (10, 1), (12, 7), (10, 7)]
C = "100001100111111101"
E = "00011100"
G = ["111101111111", "101001000111", "001100011111", "0110111101"]
T = "111101"


def move(start, word):
    states = Counter({start: 1})
    for bit in word:
        following = Counter()
        for (d, index), multiplicity in states.items():
            z = 2 * index + int(bit)
            choices = (((d + 1, z), (d - 1, z - d - 1)) if d else
                       ((1, z), (1, z)))
            for e, j in choices:
                if 0 <= j <= e:
                    following[e, j] += multiplicity
        states = following
    return dict(states)


def word(m):
    assert m > 0
    k = (m & -m).bit_length() - 1
    j = (m >> k) // 2
    return "10" * k + "01" + G[-j % 4] + C * j + T


def verify():
    assert move(A, C) == {A: 1, B: 2}
    assert move(B, C) == {B: 1}
    for i, state in enumerate(X):
        assert move(state, C) == {X[(i + 1) % 4]: 1}
    for state, target in zip((A, B), ((6, 4), (6, 2))):
        assert move(state, E) == {target: 1}
        assert move(target, "10") == {target: 1}
        assert move(target, "01") == {(6, target[1] - 1): 1}
    assert move(O, "10") == {O: 2, (2, 2): 2}
    assert move((2, 2), "10") == {}
    assert move((2, 2), "01") == {}
    assert move(O, "01") == {A: 2}
    for i, gate in enumerate(G):
        assert move(A, gate) == {A: 1}
        assert move((6, 3), gate) == {B: 1}
        assert move((6, 1), gate) == {X[i]: 1}
    assert move(A, T) == move(B, T) == {A: 1}
    assert move(X[0], T) == {B: 1}
    for m in range(1, 101):
        w = word(m)
        assert len(w) % 2 == 0
        assert move(O, w) == {A: 2 * m}
        assert move(A, E + w) == {A: 1}
        assert move(B, E + w) == {B: 1}
    print("All short-word rows and 100 composite checks passed.")


if __name__ == "__main__":
    verify()
