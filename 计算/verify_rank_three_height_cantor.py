"""Verify the Takagi height Cantor set with third derivative empty."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache

WORDS = ((28, 14594191), (30, 66587279))
SIX = ((0, 0), (2, 3), (6, 11), (4, 3), (14, 19), (16, 11))
EXPECTED = (
    ((1, 1), (1, 1)),
    ((1, 2, 2, 3, 3, 3, 3), (1, 2, 2, 3, 3, 3, 3)),
    ((2, 3, 3), (2, 3, 3)),
    ((4,), (4,)),
    ((4,), (5,)),
    ((4,), (5,)),
)

def baseline(i, k):
    """2**k T(i/2**k), directly from the defining Takagi sum."""
    total = 0
    for j in range(1, k + 1):
        modulus = 1 << j
        residue = i % modulus
        total += min(residue, modulus - residue)
    return total

def canonical(slope, twice_height):
    if slope < 0:
        return -slope, twice_height - 2 * slope
    return slope, twice_height

@lru_cache(maxsize=None)
def transitions(d, value, length):
    """F_d(t) = (value/2 + w)/2**length, 3/128 <= w <= 4/128."""
    denominator = 128 << length
    leaves = []

    def walk(i, k, marked):
        slope = d + k - 2 * i.bit_count()
        base = baseline(i, k) + d * i
        low = ((64 * value + 3) << k) - denominator * base
        high = ((64 * value + 4) << k) - denominator * base
        if high < denominator * min(0, slope):
            return
        if 3 * (1 << abs(slope)) * (low - denominator * max(0, slope)) > 2 * denominator:
            return
        marked = marked or (k > 0 and slope == 0)
        if k == length:
            target = canonical(slope, value - 2 * base)
            leaves.append((target, marked, i))
            return
        walk(2 * i, k + 1, marked)
        walk(2 * i + 1, k + 1, marked)

    walk(0, 0, False)
    return leaves

def outgoing(state, word):
    d, z = state
    length, c = word
    return transitions(d, (z << length) + c, length)

def verify():
    a, b = (Fraction(c, 2 * ((1 << length) - 1)) for length, c in WORDS)
    assert Fraction(3, 128) < a < b < Fraction(1, 32)
    assert (a + Fraction(WORDS[1][1], 2)) / (1 << WORDS[1][0]) > (
        b + Fraction(WORDS[0][1], 2)) / (1 << WORDS[0][0])
    for index, state in enumerate(SIX):
        for j, word in enumerate(WORDS):
            leaves = outgoing(state, word)
            assert len({i for _, _, i in leaves}) == len(leaves)
            assert sorted(SIX.index(target) for target, _, _ in leaves) == sorted(EXPECTED[index][j])
    for length, c in WORDS:
        assert c % 32 == 15
        partial = length - 4
        shifted = transitions(0, c % (1 << (partial + 1)), partial)
        assert Counter(target for target, _, _ in shifted) == {SIX[2]: 2, SIX[3]: 4}
    seeds = {(0, 0), (0, 1)}
    for length, c in WORDS:
        for partial in range(2, length, 2):
            suffix = c % (1 << (partial + 1))
            seeds.update(target for target, _, _ in transitions(0, suffix, partial))
    edges = {}
    to_visit = list(seeds)
    while to_visit:
        state = to_visit.pop()
        if state in edges:
            continue
        assert len(edges) < 100
        edges[state] = {(target, mark) for word in WORDS for target, mark, _ in outgoing(state, word)}
        to_visit.extend(target for target, _ in edges[state])
    def can_return(start, destination):
        todo = [start]
        visited = set()
        while todo:
            current = todo.pop()
            if current == destination:
                return True
            if current not in visited:
                visited.add(current)
                todo.extend(target for target, _ in edges[current])
        return False
    for state, arcs in edges.items():
        for target, marked in arcs:
            if marked:
                assert not can_return(target, state)
    assert len(edges) == 9
    print('six-state rank certificate passed')
    print('shift certificate:', len(seeds), 'seeds,', len(edges), 'states, no marked directed cycle')
    print('extreme ordinates:', a, b)
    for i, state in enumerate(SIX):
        print(i, state, [dict(Counter(SIX.index(t) for t, _, _ in outgoing(state, w))) for w in WORDS])
if __name__ == '__main__':
    verify()
